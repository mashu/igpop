//! Finding where genes lie, by their sequence, when no gene list gives it.
//!
//! The genes of a file are looked for in the receptor locus their names
//! point to (IGH, IGK, IGL, TRA/TRD, TRB, TRG; all of them for a name
//! that points to none), on both strands. A gene goes where its alleles
//! fit with the fewest differences. What happens next depends on how
//! clear that is:
//!
//! - `placed`: one place is clearly the best, and a match this good is
//!   not expected by chance anywhere in the searched sequence;
//! - `choose`: two or more places fit about as well (a duplicated gene),
//!   and the user picks one;
//! - `ask`: the gene is so short, or matches in so many places, that its
//!   place cannot be told from its sequence; the user gives it;
//! - `not_found`: nothing in the searched loci resembles the gene, or the
//!   closest place differs at more than 5% of its bases (more than
//!   alleles of one gene usually differ), so that the gene is probably
//!   missing from this build; the closest places are still listed.
//!
//! Long sequences are found from the 12-base words they share with the
//! locus; sequences of up to 64 bases (D and J genes, short exons) are
//! compared with every position by a bit-parallel edit distance (Myers),
//! so that no match of a short gene is missed.

use crate::align::{align, revcomp, Op, Scoring};
use crate::catalogue;
use crate::config::Config;
use crate::io::{self, Reference, Strand};
use crate::locus;
use crate::note;
use anyhow::{anyhow, bail, Result};
use std::collections::{BTreeMap, HashMap};

/// More places than this within reach of the best are not listed one by
/// one: the gene is then asked for.
pub const LISTED: usize = 8;
/// A best match that chance would produce this often in the searched
/// sequence does not show where the gene lies.
pub const CHANCE: f64 = 0.05;
const WORD: usize = 12;
const SHORT: usize = 64;

/// A receptor locus on one build. Coordinates are 1-based, inclusive.
#[derive(Clone, Debug)]
pub struct Locus {
    pub name: String,
    pub build: String,
    pub contig: String,
    pub start: u64,
    pub end: u64,
}

/// The built-in loci of a build.
pub fn loci(build: &str) -> Vec<Locus> {
    let build = io::normalise_build(build);
    catalogue::LOCI
        .lines()
        .skip(1)
        .filter_map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            (f.len() >= 5 && f[1] == build).then(|| Locus {
                name: f[0].to_string(),
                build: f[1].to_string(),
                contig: f[2].to_string(),
                start: f[3].parse().unwrap_or(1),
                end: f[4].parse().unwrap_or(1),
            })
        })
        .collect()
}

/// One place a gene could lie.
#[derive(Clone, Debug)]
pub struct Place {
    pub contig: String,
    pub start: u64,
    pub end: u64,
    pub strand: Strand,
    /// Differences (substituted, inserted and deleted bases) of the allele
    /// that fits this place best.
    pub differences: usize,
    /// That allele.
    pub allele: String,
    /// The GENCODE gene at this place, if there is one.
    pub known: Option<String>,
}

impl Place {
    pub fn strand_text(&self) -> &'static str {
        match self.strand {
            Strand::Reverse => "-",
            _ => "+",
        }
    }

    pub fn text(&self) -> String {
        let known = self.known.as_ref().map(|k| format!(", GENCODE {k}")).unwrap_or_default();
        format!(
            "{}:{}-{} ({}), {} {}{known}",
            self.contig,
            self.start,
            self.end,
            self.strand_text(),
            self.differences,
            if self.differences == 1 { "difference" } else { "differences" }
        )
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    Placed,
    Choose,
    Ask,
    NotFound,
}

impl Outcome {
    pub fn as_str(self) -> &'static str {
        match self {
            Outcome::Placed => "placed",
            Outcome::Choose => "choose",
            Outcome::Ask => "ask",
            Outcome::NotFound => "not_found",
        }
    }
}

/// Where one gene was found.
#[derive(Clone, Debug)]
pub struct Found {
    pub gene: String,
    /// Length of the allele the search started from.
    pub length: usize,
    pub alleles: usize,
    pub outcome: Outcome,
    /// The places within reach of the best, best first; at most `LISTED`.
    pub places: Vec<Place>,
    /// Places within reach of the best that are not listed.
    pub more: usize,
    /// How many matches as good as the best chance would give in the
    /// searched sequence.
    pub chance: f64,
    /// The loci that were searched.
    pub searched: Vec<String>,
    /// Why the outcome is what it is, in words.
    pub why: String,
}

fn plural(n: usize, word: &str) -> String {
    format!("{n} {word}{}", if n == 1 { "" } else { "s" })
}

/// How many more differences than the best a place may have and still
/// count as a rival: 2% of the length, at least one.
pub fn reach(length: usize) -> usize {
    ((length as f64 * 0.02).ceil() as usize).max(1)
}

/// How many matches with at most `d` substitutions a random sequence of
/// `m` bases is expected to have among `positions` positions.
pub fn chance(m: usize, d: usize, positions: f64) -> f64 {
    let (ln3, ln4) = (3f64.ln(), 4f64.ln());
    let mut ln_choose = 0.0;
    let mut sum = 0.0;
    for i in 0..=d.min(m) {
        if i > 0 {
            ln_choose += ((m - i + 1) as f64).ln() - (i as f64).ln();
        }
        sum += (ln_choose + i as f64 * ln3 - m as f64 * ln4).exp();
    }
    positions * sum
}

/// Substituted, inserted and deleted bases of an alignment; N matches
/// anything.
fn differences(aln: &crate::align::Alignment, query: &[u8], window: &[u8]) -> usize {
    aln.ops
        .iter()
        .filter(|op| match **op {
            Op::Pair { q, r } => query[q] != window[r] && query[q] != b'N' && window[r] != b'N',
            _ => true,
        })
        .count()
}

/// An allele: its name and sequence.
type Named = (String, Vec<u8>);

/// A searched locus with its sequence.
struct Text {
    name: String,
    contig: String,
    start: u64,
    seq: Vec<u8>,
}

/// A place on a text: offset of its first base, oriented query, and the
/// differences of the query there.
#[derive(Clone, Copy, Debug)]
struct Hit {
    text: usize,
    from: usize,
    to: usize,
    reverse: bool,
    differences: usize,
}

fn code(b: u8) -> Option<u32> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// The 12-base words of a sequence, with their offsets.
fn words(seq: &[u8]) -> Vec<(u32, usize)> {
    let mask = (1u32 << (2 * WORD)) - 1;
    let (mut word, mut valid) = (0u32, 0usize);
    let mut out = Vec::with_capacity(seq.len());
    for (i, &b) in seq.iter().enumerate() {
        match code(b) {
            Some(c) => {
                word = ((word << 2) | c) & mask;
                valid += 1;
            }
            None => valid = 0,
        }
        if valid >= WORD {
            out.push((word, i + 1 - WORD));
        }
    }
    out
}

/// Where a query aligns best in a stretch of a text around `around`.
fn align_near(query: &[u8], text: &[u8], around: isize, pad: usize, scoring: &Scoring) -> Option<(usize, usize, usize)> {
    let from = (around - pad as isize).max(0) as usize;
    let to = ((around + query.len() as isize + pad as isize).max(0) as usize).min(text.len());
    if to <= from || to - from < query.len() / 2 {
        return None;
    }
    let window = &text[from..to];
    let aln = align(query, window, scoring);
    Some((from + aln.ref_start, from + aln.ref_end, differences(&aln, query, window)))
}

/// Candidate places of long queries, found from shared words. `queries`
/// are (query index, oriented sequence, is reverse).
fn seeded(queries: &[(usize, Vec<u8>, bool)], texts: &[Text]) -> HashMap<usize, Vec<(usize, isize, bool)>> {
    let mut index: HashMap<u32, Vec<(u32, u32)>> = HashMap::new();
    for (k, (_, seq, _)) in queries.iter().enumerate() {
        for (word, at) in words(seq) {
            index.entry(word).or_default().push((k as u32, at as u32));
        }
    }
    let mut out: HashMap<usize, Vec<(usize, isize, bool)>> = HashMap::new();
    for (t, text) in texts.iter().enumerate() {
        // Votes per (query, diagonal / 16).
        let mut votes: HashMap<(u32, i64), u32> = HashMap::new();
        for (word, at) in words(&text.seq) {
            if let Some(hits) = index.get(&word) {
                for &(k, offset) in hits {
                    *votes.entry((k, (at as i64 - offset as i64).div_euclid(16))).or_default() += 1;
                }
            }
        }
        // Neighbouring bins of a query make one candidate, at its best bin.
        let mut by_query: BTreeMap<u32, Vec<(i64, u32)>> = BTreeMap::new();
        for ((k, bin), n) in votes {
            if n >= 2 {
                by_query.entry(k).or_default().push((bin, n));
            }
        }
        for (k, mut bins) in by_query {
            bins.sort();
            let mut groups: Vec<(i64, u32, u32)> = Vec::new(); // (best bin, its votes, total votes)
            let mut last = i64::MIN;
            for (bin, n) in bins {
                match groups.last_mut() {
                    Some(g) if bin - last <= 2 => {
                        if n > g.1 {
                            g.0 = bin;
                            g.1 = n;
                        }
                        g.2 += n;
                    }
                    _ => groups.push((bin, n, n)),
                }
                last = bin;
            }
            groups.sort_by_key(|g| std::cmp::Reverse(g.2));
            let (query, _, reverse) = &queries[k as usize];
            for (bin, _, _) in groups.into_iter().take(24) {
                out.entry(*query).or_default().push((t, (bin * 16) as isize, *reverse));
            }
        }
    }
    out
}

/// Every end position in a text where a short query matches with at most
/// `limit` edits (Myers' bit-parallel algorithm, query aligned end to end,
/// text free), as (end offset, edits).
fn scan(query: &[u8], text: &[u8], limit: usize) -> Vec<(usize, usize)> {
    let m = query.len();
    debug_assert!(m > 0 && m <= 64);
    let mut peq = [0u64; 4];
    for (i, &b) in query.iter().enumerate() {
        match code(b) {
            Some(c) => peq[c as usize] |= 1 << i,
            None => (0..4).for_each(|c| peq[c] |= 1 << i),
        }
    }
    let high = 1u64 << (m - 1);
    let mask = if m == 64 { u64::MAX } else { (1u64 << m) - 1 };
    let (mut pv, mut mv, mut score) = (mask, 0u64, m);
    let mut out = Vec::new();
    for (j, &b) in text.iter().enumerate() {
        let eq = code(b).map_or(0, |c| peq[c as usize]);
        let xv = eq | mv;
        let xh = ((eq & pv).wrapping_add(pv) ^ pv) | eq;
        let mut ph = mv | !(xh | pv);
        let mut mh = pv & xh;
        if ph & high != 0 {
            score += 1;
        } else if mh & high != 0 {
            score -= 1;
        }
        ph = (ph << 1) & mask;
        mh = (mh << 1) & mask;
        pv = (mh | !(xv | ph)) & mask;
        mv = ph & xv;
        if score <= limit {
            out.push((j, score));
        }
    }
    out
}

/// Places of a short query: the best end of each run of neighbouring ends.
fn short_places(query: &[u8], reverse: bool, texts: &[Text], limit: usize) -> Vec<Hit> {
    let mut out = Vec::new();
    for (t, text) in texts.iter().enumerate() {
        let ends = scan(query, &text.seq, limit);
        let mut i = 0;
        while i < ends.len() {
            let mut best = ends[i];
            let mut k = i + 1;
            while k < ends.len() && ends[k].0 <= ends[k - 1].0 + query.len() / 2 + 1 {
                if ends[k].1 < best.1 {
                    best = ends[k];
                }
                k += 1;
            }
            let to = best.0 + 1;
            let from = to.saturating_sub(query.len() + best.1);
            out.push(Hit {
                text: t,
                from,
                to,
                reverse,
                differences: best.1,
            });
            i = k;
        }
    }
    out
}

/// GENCODE genes of a build, as (contig, start, end, name).
fn known_genes(build: &str) -> Vec<(String, u64, u64, String)> {
    catalogue::GENCODE_GENES
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("gene\t"))
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 6 || f[1] != build {
                return None;
            }
            Some((f[2].to_string(), f[3].parse().ok()?, f[4].parse().ok()?, f[0].to_string()))
        })
        .collect()
}

fn known_at(known: &[(String, u64, u64, String)], contig: &str, start: u64, end: u64) -> Option<String> {
    let bare = |c: &str| c.trim_start_matches("chr").to_string();
    known
        .iter()
        .filter(|(c, s, e, _)| bare(c) == bare(contig) && *s <= end && start <= *e)
        .max_by_key(|(_, s, e, _)| end.min(*e) - start.max(*s))
        .map(|(_, _, _, name)| name.clone())
}

/// Where the genes of `alleles` lie on `build`. The alleles of a gene are
/// those whose names start with the gene and `*`.
pub fn search(alleles: &[(String, Vec<u8>)], build: &str, reference: &mut Reference) -> Result<Vec<Found>> {
    let build = io::normalise_build(build);
    let all = loci(&build);
    if all.is_empty() {
        bail!("igpop knows no receptor loci on build {build}; give a gene list");
    }
    // Genes in the order of the file, with their distinct sequences.
    let mut genes: Vec<(String, Vec<Named>)> = Vec::new();
    for (name, seq) in alleles {
        let gene = locus::gene_of(name).to_string();
        let mut seq = seq.clone();
        seq.make_ascii_uppercase();
        match genes.iter_mut().find(|(g, _)| *g == gene) {
            Some((_, seqs)) if seqs.iter().any(|(_, s)| *s == seq) => {}
            Some((_, seqs)) => seqs.push((name.clone(), seq)),
            None => genes.push((gene, vec![(name.clone(), seq)])),
        }
    }
    let wanted = |gene: &str| -> Vec<usize> {
        match catalogue::locus_of(gene) {
            Some(name) => all.iter().enumerate().filter(|(_, l)| l.name == name).map(|(i, _)| i).collect(),
            None => (0..all.len()).collect(),
        }
    };
    // Read every locus that some gene needs, once.
    let mut texts: Vec<Text> = Vec::new();
    let mut text_of: HashMap<usize, usize> = HashMap::new();
    for (gene, _) in &genes {
        for i in wanted(gene) {
            if text_of.contains_key(&i) {
                continue;
            }
            let l = &all[i];
            note!(
                "reading the {} locus ({}:{}-{}, {:.1} Mb)",
                l.name,
                l.contig,
                l.start,
                l.end,
                (l.end - l.start + 1) as f64 / 1e6
            );
            let contig = reference.resolve_contig(&l.contig)?;
            let end = l.end.min(reference.contig_length(&contig)?);
            let seq = reference.fetch(&contig, l.start, end)?;
            text_of.insert(i, texts.len());
            texts.push(Text {
                name: l.name.clone(),
                contig,
                start: l.start,
                seq,
            });
        }
    }
    let scoring = Scoring::default();
    let known = known_genes(&build);

    // Candidate places of the first allele of each gene.
    let mut long: Vec<(usize, Vec<u8>, bool)> = Vec::new();
    for (g, (_, seqs)) in genes.iter().enumerate() {
        let first = &seqs[0].1;
        if first.len() > SHORT {
            long.push((g, first.clone(), false));
            long.push((g, revcomp(first), true));
        }
    }
    note!("looking for {} genes by sequence", genes.len());
    let seeds = seeded(&long, &texts);

    let mut out = Vec::with_capacity(genes.len());
    for (g, (gene, seqs)) in genes.iter().enumerate() {
        let first = &seqs[0].1;
        let mine: Vec<usize> = wanted(gene).iter().map(|i| text_of[i]).collect();
        let searched: Vec<String> = mine.iter().map(|&t| texts[t].name.clone()).collect();
        let positions: f64 = mine.iter().map(|&t| 2.0 * texts[t].seq.len() as f64).sum();
        let m = first.len();
        let gene_reach = reach(m);
        let not_found = |why: String| Found {
            gene: gene.clone(),
            length: m,
            alleles: seqs.len(),
            outcome: Outcome::NotFound,
            places: Vec::new(),
            more: 0,
            chance: 0.0,
            searched: searched.clone(),
            why,
        };
        if m < 6 {
            out.push(not_found(format!("its first allele has {m} bases, too few to search for")));
            continue;
        }
        // Places of the first allele, with its differences there.
        let mut hits: Vec<Hit> = Vec::new();
        if m <= SHORT {
            let limit = m / 4;
            let texts_mine: Vec<&Text> = mine.iter().map(|&t| &texts[t]).collect();
            for (seq, reverse) in [(first.clone(), false), (revcomp(first), true)] {
                for (t, text) in texts_mine.iter().enumerate() {
                    let one = std::slice::from_ref(*text);
                    for mut h in short_places(&seq, reverse, one, limit) {
                        h.text = mine[t];
                        hits.push(h);
                    }
                }
            }
        } else {
            for &(t, diagonal, reverse) in seeds.get(&g).map(Vec::as_slice).unwrap_or(&[]) {
                if !mine.contains(&t) {
                    continue;
                }
                let query = if reverse { revcomp(first) } else { first.clone() };
                if let Some((from, to, d)) = align_near(&query, &texts[t].seq, diagonal, 48, &scoring) {
                    if d * 4 <= m {
                        hits.push(Hit {
                            text: t,
                            from,
                            to,
                            reverse,
                            differences: d,
                        });
                    }
                }
            }
        }
        // The same place found twice (neighbouring diagonals) counts once,
        // with its fewest differences.
        hits.sort_by_key(|h| (h.text, h.reverse, h.from));
        let mut kept: Vec<Hit> = Vec::new();
        for h in hits {
            match kept.last_mut() {
                Some(k) if k.text == h.text && k.reverse == h.reverse && h.from.abs_diff(k.from) < m / 2 => {
                    if h.differences < k.differences {
                        *k = h;
                    }
                }
                _ => kept.push(h),
            }
        }
        let mut hits = kept;
        if hits.is_empty() {
            out.push(not_found(format!(
                "nothing in {} resembles it (at most a quarter of its bases may differ)",
                searched.join(", ")
            )));
            continue;
        }
        let first_best = hits.iter().map(|h| h.differences).min().unwrap_or(0);
        // Every allele of the gene at the places within reach of the first
        // one's best; the gene takes, at each place, its closest allele.
        hits.retain(|h| h.differences <= first_best + 2 * gene_reach + 2);
        hits.sort_by_key(|h| h.differences);
        let mut places: Vec<Place> = Vec::new();
        let too_many = hits.len() > 4 * LISTED;
        for h in hits.iter().take(4 * LISTED) {
            let text = &texts[h.text];
            let (mut best_d, mut best_name, mut span) = (h.differences, seqs[0].0.clone(), (h.from, h.to));
            if !too_many {
                for (name, seq) in seqs.iter().skip(1) {
                    let query = if h.reverse { revcomp(seq) } else { seq.clone() };
                    if let Some((from, to, d)) = align_near(&query, &text.seq, h.from as isize, 24 + seq.len().abs_diff(m), &scoring) {
                        if d < best_d {
                            (best_d, best_name, span) = (d, name.clone(), (from, to));
                        }
                    }
                }
            }
            let start = text.start + span.0 as u64;
            let end = text.start + span.1 as u64 - 1;
            places.push(Place {
                contig: text.contig.clone(),
                start,
                end,
                strand: if h.reverse { Strand::Reverse } else { Strand::Forward },
                differences: best_d,
                allele: best_name,
                known: known_at(&known, &text.contig, start, end),
            });
        }
        places.sort_by_key(|p| (p.differences, p.contig.clone(), p.start));
        let best = places[0].differences;
        let near: Vec<Place> = places.iter().filter(|p| p.differences <= best + gene_reach).cloned().collect();
        let near_count = if too_many {
            hits.iter().filter(|h| h.differences <= best + gene_reach).count()
        } else {
            near.len()
        };
        let expected = chance(m, best, positions);
        let gencode_has = near
            .iter()
            .any(|p| p.known.as_deref().is_some_and(|k| locus::gene_key(k) == locus::gene_key(gene)));
        let (outcome, why) = if best > 2 && best * 20 > m {
            (
                Outcome::NotFound,
                format!(
                    "the closest place differs at {best} of {m} bases ({:.0}%); alleles of one gene rarely differ that much from the reference, so the gene is probably not on this build",
                    100.0 * best as f64 / m as f64
                ),
            )
        } else if expected >= CHANCE {
            (
                Outcome::Ask,
                format!(
                    "with {m} bases, a match with {best} {} is expected {expected:.2} times by chance in the {} searched; its place cannot be told from its sequence",
                    if best == 1 { "difference" } else { "differences" },
                    if mine.len() == 1 { "locus" } else { "loci" }
                ),
            )
        } else if near_count > LISTED {
            (
                Outcome::Ask,
                format!(
                    "{near_count} places fit about as well as the best (within {})",
                    plural(gene_reach, "difference")
                ),
            )
        } else if near_count == 1 {
            (Outcome::Placed, "one place fits clearly best".to_string())
        } else if near.iter().all(|p| p.differences == best) {
            (Outcome::Choose, format!("{near_count} places fit equally well"))
        } else {
            (
                Outcome::Choose,
                format!(
                    "{near_count} places fit about equally well (within {})",
                    plural(gene_reach, "difference")
                ),
            )
        };
        let mut listed = near;
        // A place GENCODE gives this gene's name goes first among equals.
        listed.sort_by_key(|p| {
            (
                p.differences,
                !p.known.as_deref().is_some_and(|k| locus::gene_key(k) == locus::gene_key(gene)),
            )
        });
        let more = near_count.saturating_sub(LISTED);
        listed.truncate(LISTED);
        let why = if gencode_has && outcome != Outcome::Placed {
            format!("{why}; GENCODE names one of them {gene}")
        } else {
            why
        };
        out.push(Found {
            gene: gene.clone(),
            length: m,
            alleles: seqs.len(),
            outcome,
            places: listed,
            more,
            chance: expected,
            searched,
            why,
        });
    }
    let count = |o: Outcome| out.iter().filter(|f| f.outcome == o).count();
    note!(
        "found by sequence: {} placed, {} to choose from several places, {} to be given by you, {} not found",
        count(Outcome::Placed),
        count(Outcome::Choose),
        count(Outcome::Ask),
        count(Outcome::NotFound)
    );
    Ok(out)
}

/// The result of a search, with what a run and the user need from it.
pub struct Located {
    pub build: String,
    pub found: Vec<Found>,
}

impl Located {
    /// A gene list of the genes that were placed, for the run.
    pub fn gene_list(&self) -> String {
        let mut out = String::from("gene\tbuild\tcontig\tstart\tend\tstrand\n");
        for f in self.found.iter().filter(|f| f.outcome == Outcome::Placed) {
            let p = &f.places[0];
            out.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}\n",
                f.gene,
                self.build,
                p.contig,
                p.start,
                p.end,
                p.strand_text()
            ));
        }
        out
    }

    /// The same list for the user to complete: the genes that were not
    /// placed follow as comment lines, one per place that fits, ready to
    /// be uncommented.
    pub fn editable(&self) -> String {
        let mut out = String::from(
            "# Gene positions found by sequence. Genes that could not be placed follow as\n\
             # comments: remove the '#' from the place you choose (or write the place),\n\
             # then give this file to igpop with --coords.\n",
        );
        out.push_str(&self.gene_list());
        for f in self.found.iter().filter(|f| f.outcome != Outcome::Placed) {
            out.push_str(&format!("# {} ({}): {}\n", f.gene, f.outcome.as_str(), f.why));
            for p in &f.places {
                let known = p.known.as_ref().map(|k| format!("\t# GENCODE: {k}")).unwrap_or_default();
                out.push_str(&format!(
                    "#{}\t{}\t{}\t{}\t{}\t{}\t# {} {}{known}\n",
                    f.gene,
                    self.build,
                    p.contig,
                    p.start,
                    p.end,
                    p.strand_text(),
                    p.differences,
                    if p.differences == 1 { "difference" } else { "differences" }
                ));
            }
            if f.more > 0 {
                out.push_str(&format!("#   ... and {} more places\n", f.more));
            }
        }
        out
    }

    /// One row per gene: what the search found.
    pub fn table(&self) -> String {
        let mut out = String::from(
            "gene\talleles\tlength\toutcome\tsearched\tbest_differences\tplaces_within_reach\texpected_by_chance\tplaces\twhy\n",
        );
        for f in &self.found {
            let best = f.places.first().map_or(".".to_string(), |p| p.differences.to_string());
            let places: Vec<String> = f.places.iter().map(Place::text).collect();
            out.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3e}\t{}\t{}\n",
                f.gene,
                f.alleles,
                f.length,
                f.outcome.as_str(),
                f.searched.join(","),
                best,
                f.places.len() + f.more,
                f.chance,
                if places.is_empty() { ".".to_string() } else { places.join("; ") },
                f.why
            ));
        }
        out
    }
}

/// Find the genes of a run's alleles on the build of the run.
pub fn locate(config: &Config) -> Result<Located> {
    let build = io::normalise_build(&config.build);
    let reference = match &config.reference {
        Some(spec) => spec.clone(),
        None => catalogue::build(&build)
            .map(|b| b.reference.to_string())
            .ok_or_else(|| anyhow!("no default reference for build '{build}'; give one"))?,
    };
    let alleles = io::parse_fasta(&config.alleles.content);
    if alleles.is_empty() {
        bail!("{} holds no FASTA records", config.alleles.name);
    }
    let found = search(&alleles, &build, &mut Reference::open(&reference)?)?;
    Ok(Located { build, found })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_bit_parallel_scan_finds_matches_with_their_edits() {
        let text = b"TTTTACGTACGTTTTTTTACGAACGTTTT";
        let ends = scan(b"ACGTACGT", text, 1);
        assert!(ends.contains(&(11, 0)), "{ends:?}");
        assert!(ends.iter().any(|&(e, d)| e == 25 && d == 1), "{ends:?}");
        assert!(ends.iter().all(|&(_, d)| d <= 1));
    }

    #[test]
    fn chance_grows_with_differences_and_falls_with_length() {
        let p = 2.6e6;
        assert!(chance(11, 0, p) > 0.5 && chance(11, 0, p) < 0.7);
        assert!(chance(17, 0, p) < 1e-3);
        assert!(chance(11, 1, p) > chance(11, 0, p));
        assert!(chance(300, 10, p) < 1e-100);
    }

    #[test]
    fn reach_is_two_percent_and_at_least_one() {
        assert_eq!(reach(10), 1);
        assert_eq!(reach(296), 6);
    }

    fn texts_of(seq: &[u8]) -> Vec<Text> {
        vec![Text {
            name: "test".into(),
            contig: "chrT".into(),
            start: 1001,
            seq: seq.to_vec(),
        }]
    }

    fn random(n: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x % 4) as usize]
            })
            .collect()
    }

    #[test]
    fn a_long_sequence_is_found_from_shared_words_on_either_strand() {
        let mut text = random(20_000, 7);
        let gene = random(300, 99);
        text[5000..5300].copy_from_slice(&revcomp(&gene));
        let mut variant = gene.clone();
        variant[150] = if variant[150] == b'A' { b'C' } else { b'A' };
        let texts = texts_of(&text);
        let seeds = seeded(&[(0, variant.clone(), false), (0, revcomp(&variant), true)], &texts);
        let found: Vec<(usize, usize, usize)> = seeds[&0]
            .iter()
            .filter_map(|&(t, d, reverse)| {
                let q = if reverse { revcomp(&variant) } else { variant.clone() };
                align_near(&q, &texts[t].seq, d, 48, &Scoring::default())
            })
            .collect();
        assert!(found.contains(&(5000, 5300, 1)), "{found:?}");
    }

    #[test]
    fn a_short_sequence_is_found_at_every_place() {
        let mut text = random(5_000, 3);
        let d = b"GTATTACTATGGTTCGGGGAG";
        text[1000..1000 + d.len()].copy_from_slice(d);
        text[3000..3000 + d.len()].copy_from_slice(&revcomp(d));
        let texts = texts_of(&text);
        let mut hits = short_places(d, false, &texts, 2);
        hits.extend(short_places(&revcomp(d), true, &texts, 2));
        let exact: Vec<(usize, bool)> = hits.iter().filter(|h| h.differences == 0).map(|h| (h.from, h.reverse)).collect();
        assert_eq!(exact, vec![(1000, false), (3000, true)]);
    }
}
