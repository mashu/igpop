//! Step 1: place every allele on the locus of its gene and call its
//! differences from the reference.

use crate::align::{align, revcomp, score_only, Alignment, Op, Scoring};
use crate::fetch::merge_regions;
use crate::io::{Coord, Reference, Strand};
use crate::variant::{Key, Kind, Lookup};
use crate::{par, render, variant};
use anyhow::{bail, Context, Result};
use std::collections::{HashMap, HashSet};

/// A gene interval plus flanks, with its reference sequence.
pub struct Window {
    pub coord: Coord,
    /// 1-based reference position of the first window base.
    pub start: u64,
    pub seq: Vec<u8>,
}

impl Window {
    pub fn end(&self) -> u64 {
        self.start + self.seq.len() as u64 - 1
    }

    fn same_locus(&self, other: &Window) -> bool {
        self.coord.contig == other.coord.contig && self.coord.start == other.coord.start && self.coord.end == other.coord.end
    }

    /// The gene itself, without the flanks, read in its own direction.
    fn gene_sequence(&self) -> Vec<u8> {
        let gene = &self.seq[(self.coord.start - self.start) as usize..=(self.coord.end - self.start) as usize];
        match self.coord.strand {
            Strand::Reverse => revcomp(gene),
            _ => gene.to_vec(),
        }
    }

    /// The query in every orientation this locus allows, as (is_reverse, sequence).
    fn orientations(&self, seq: &[u8]) -> Vec<(bool, Vec<u8>)> {
        match self.coord.strand {
            Strand::Forward => vec![(false, seq.to_vec())],
            Strand::Reverse => vec![(true, revcomp(seq))],
            Strand::Auto => vec![(false, seq.to_vec()), (true, revcomp(seq))],
        }
    }
}

/// Reference windows for all loci. Neighbouring loci share one read, so a
/// gene-dense locus costs a single range request.
pub fn load_windows(coords: Vec<Coord>, reference: &mut Reference, flank: u64) -> Result<Vec<Window>> {
    let mut spans: Vec<(Coord, u64, u64)> = Vec::with_capacity(coords.len());
    for mut coord in coords {
        if spans.iter().any(|s| s.0.gene == coord.gene) {
            bail!("gene {} has more than one row for build {}", coord.gene, coord.build);
        }
        coord.contig = reference.resolve_contig(&coord.contig)?;
        let len = reference.contig_length(&coord.contig)?;
        let start = coord.start.saturating_sub(flank).max(1);
        let end = (coord.end + flank).min(len);
        spans.push((coord, start, end));
    }
    spans.sort_by(|a, b| (&a.0.contig, a.1).cmp(&(&b.0.contig, b.1)));
    let blocks = merge_regions(spans.iter().map(|s| (s.0.contig.clone(), s.1, s.2)).collect(), 250_000);
    let mut windows: Vec<Window> = Vec::with_capacity(spans.len());
    for (contig, block_start, block_end) in &blocks {
        let block = reference
            .fetch(contig, *block_start, *block_end)
            .with_context(|| format!("fetching {contig}:{block_start}-{block_end}"))?;
        for (coord, start, end) in spans
            .iter()
            .filter(|s| &s.0.contig == contig && s.1 >= *block_start && s.2 <= *block_end)
        {
            let seq = block[(start - block_start) as usize..=(end - block_start) as usize].to_vec();
            windows.push(Window {
                coord: coord.clone(),
                start: *start,
                seq,
            });
        }
    }
    Ok(windows)
}

/// `allele<TAB>gene` lines; `#` lines are skipped.
pub fn parse_aliases(text: &str, label: &str) -> Result<HashMap<String, String>> {
    let mut aliases = HashMap::new();
    for line in text.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')) {
        match line.split_once('\t') {
            Some((allele, gene)) => aliases.insert(allele.trim().to_string(), gene.trim().to_string()),
            None => bail!("{label}: expected allele<TAB>gene, found '{line}'"),
        };
    }
    Ok(aliases)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    /// Aligned to the locus of its gene.
    Ok,
    /// Another locus fits at least as well.
    AmbiguousLocus,
    /// Too different from its locus; no variants are called.
    LowIdentity,
    /// Its gene has no coordinates on this build.
    NoCoordinates,
}

impl Status {
    pub const ALL: [Status; 4] = [Status::Ok, Status::AmbiguousLocus, Status::LowIdentity, Status::NoCoordinates];

    pub fn as_str(self) -> &'static str {
        match self {
            Status::Ok => "ok",
            Status::AmbiguousLocus => "ambiguous_locus",
            Status::LowIdentity => "low_identity",
            Status::NoCoordinates => "no_coordinates",
        }
    }
}

/// One base of an allele that is judged: a difference from the reference,
/// or (kind `Ref`) the reference base at a position where another allele
/// of the same gene differs.
pub struct Called {
    pub key: Key,
    pub kind: Kind,
    /// 1-based position in the allele as supplied.
    pub allele_pos: usize,
    /// The same base counted along the forward strand of the genome: for
    /// a gene on the reverse strand, from the other end of the allele.
    pub strand_pos: usize,
    /// The gene lies on the reverse strand.
    pub reverse: bool,
}

/// Where and how well an allele aligned.
pub struct Placement {
    /// Index of its window.
    pub window: usize,
    pub contig: String,
    /// First and last reference position covered by the allele.
    pub span: (u64, u64),
    pub reverse: bool,
    pub identity: f64,
    pub score: i32,
    /// Best competing locus and the allele's score there.
    pub rival: Option<(String, i32)>,
    /// Other genes annotated at exactly the same interval.
    pub shared: Vec<String>,
    /// Gene bases the allele does not reach at its 5' and 3' ends.
    pub missing: (u64, u64),
    /// Number of bases of the allele.
    pub length: usize,
    /// For every reference position of `span`: where in the aligned query
    /// the allele has exactly the reference base, `None` where it differs,
    /// lacks the base or has an N.
    pub agrees: Vec<Option<usize>>,
    /// Display row over the window, and inserted bases as `pos+SEQ`.
    pub row: Vec<u8>,
    pub insertions: Vec<String>,
}

pub struct Placed {
    pub allele: String,
    pub gene: String,
    pub status: Status,
    /// `None` when the gene has no coordinates.
    pub placement: Option<Placement>,
    pub variants: Vec<Called>,
    /// The reference bases the allele carries where another allele of its
    /// gene differs by one base (filled by `across_alleles`).
    pub reference: Vec<Called>,
}

impl Placed {
    pub fn contig(&self) -> &str {
        self.placement.as_ref().map_or(".", |p| p.contig.as_str())
    }

    pub fn shared(&self) -> String {
        match &self.placement {
            Some(p) if !p.shared.is_empty() => p.shared.join(","),
            _ => ".".to_string(),
        }
    }

    /// The variant as (contig, key), the form evidence is looked up by.
    pub fn lookup(&self, called: &Called) -> Lookup {
        (self.contig().to_string(), called.key.clone())
    }
}

/// A gene name for comparing: without `/` and in capitals, so that
/// TRAV14/DV4 (IMGT) is TRAV14DV4 (HGNC) and IGHV1/OR15-1 is IGHV1OR15-1.
pub fn gene_key(gene: &str) -> String {
    gene.replace('/', "").to_ascii_uppercase()
}

pub fn gene_of(allele: &str) -> &str {
    allele.split('*').next().unwrap_or(allele)
}

/// The gene an allele belongs to. The alias table is asked first: for the
/// allele's own name, and otherwise for the longest name in the table that
/// the allele's name extends (`IGHV4-4*02_S1234` extends `IGHV4-4*02`,
/// and `IGHV4-4*05` extends `IGHV4-4`, so a table can map a whole gene).
/// Without a match the gene is the part of the name before `*`.
pub fn gene_for<'a>(allele: &'a str, aliases: &'a HashMap<String, String>) -> &'a str {
    if let Some(gene) = aliases.get(allele) {
        return gene;
    }
    aliases
        .iter()
        .filter(|(name, _)| {
            allele
                .strip_prefix(name.as_str())
                .is_some_and(|rest| rest.starts_with(['*', '_', '.']))
        })
        .max_by_key(|(name, _)| name.len())
        .map_or_else(|| gene_of(allele), |(_, gene)| gene.as_str())
}

/// The locus a sequence fits best, with its score there; of equal scores
/// the first locus wins.
pub fn best_locus<'a>(seq: &[u8], windows: &'a [Window], scoring: &Scoring) -> Option<(&'a str, i32)> {
    let mut best: Option<(&str, i32)> = None;
    for w in windows {
        let score = score_at(seq, w, scoring);
        if best.is_none_or(|(_, top)| score > top) {
            best = Some((w.coord.gene.as_str(), score));
        }
    }
    best
}

/// Inserted bases as `pos+SEQ`, where pos is the reference base before them.
fn insertions(aln: &Alignment, query: &[u8], window_start: u64) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    let mut before = aln.ref_start as u64 + window_start - 1;
    let mut open = false;
    for op in &aln.ops {
        match *op {
            Op::Pair { r, .. } | Op::Del { r } => {
                before = window_start + r as u64;
                open = false;
            }
            Op::Ins { q } => {
                if !open {
                    out.push(format!("{before}+"));
                    open = true;
                }
                out.last_mut().unwrap().push(query[q] as char);
            }
        }
    }
    out
}

pub struct PlaceOptions {
    pub min_identity: f64,
    pub paralog_check: bool,
    pub scoring: Scoring,
}

/// Best score of a sequence at one window, over the orientations it allows.
fn score_at(seq: &[u8], window: &Window, scoring: &Scoring) -> i32 {
    window
        .orientations(seq)
        .iter()
        .map(|(_, q)| score_only(q, &window.seq, scoring))
        .max()
        .expect("at least one orientation")
}

/// An allele already compared with every locus, used to spare a similar
/// allele most of that work.
struct Guide<'a> {
    seq: &'a [u8],
    /// Its score at every window; `None` at its own locus.
    scores: &'a [Option<i32>],
}

/// How much higher `seq` can score than `guide`, at any window: every
/// substituted base changes the best score by at most one match-mismatch
/// difference, every inserted or deleted base by at most a match plus a
/// new gap.
fn slack(seq: &[u8], guide: &[u8], s: &Scoring) -> i32 {
    let a = align(seq, guide, s);
    let substituted = a
        .ops
        .iter()
        .filter(|op| matches!(op, Op::Pair { q, r } if seq[*q] != guide[*r]))
        .count();
    let gapped = a.ops.iter().filter(|op| !matches!(op, Op::Pair { .. })).count() + guide.len() - (a.ref_end - a.ref_start);
    let (high, low) = (s.matched.max(s.mismatch).max(0), s.matched.min(s.mismatch).min(0));
    (high - low) * substituted as i32 + (high - s.gap_open - s.gap_extend) * gapped as i32
}

/// The best competing locus of an allele: its score at every window that
/// is not its own locus; of equal scores, the first window wins. With a
/// guide, windows are tried from the most promising down, and the search
/// stops when no remaining window can reach the best score found: the
/// result is the same as trying them all. Returns the winner and, without
/// a guide, all scores.
fn rival(
    seq: &[u8],
    own: &Window,
    windows: &[Window],
    scoring: &Scoring,
    guide: Option<&Guide>,
) -> (Option<(usize, i32)>, Vec<Option<i32>>) {
    let better = |best: Option<(usize, i32)>, i: usize, score: i32| match best {
        Some((at, top)) if score < top || (score == top && at < i) => Some((at, top)),
        _ => Some((i, score)),
    };
    let mut best = None;
    match guide {
        None => {
            let scores: Vec<Option<i32>> = windows
                .iter()
                .map(|w| (!w.same_locus(own)).then(|| score_at(seq, w, scoring)))
                .collect();
            for (i, score) in scores.iter().enumerate() {
                if let Some(score) = score {
                    best = better(best, i, *score);
                }
            }
            (best, scores)
        }
        Some(guide) => {
            let slack = slack(seq, guide.seq, scoring);
            let mut order: Vec<(i32, usize)> = guide
                .scores
                .iter()
                .enumerate()
                .filter_map(|(i, s)| s.map(|s| (s + slack, i)))
                .collect();
            order.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
            for (bound, i) in order {
                if best.is_some_and(|(_, top)| bound < top) {
                    break;
                }
                best = better(best, i, score_at(seq, &windows[i], scoring));
            }
            (best, Vec::new())
        }
    }
}

/// Place every allele. The first allele of each gene is compared with all
/// loci; the others use it as their guide.
pub fn place_all(
    alleles: &[(String, Vec<u8>)],
    windows: &[Window],
    aliases: &HashMap<String, String>,
    options: &PlaceOptions,
) -> Result<Vec<Placed>> {
    let window_of = |name: &str| {
        let gene = gene_for(name, aliases);
        windows.iter().position(|w| w.coord.gene == gene)
    };
    let mut first: HashMap<usize, usize> = HashMap::new();
    let (mut leaders, mut followers) = (Vec::new(), Vec::new());
    for (i, (name, _)) in alleles.iter().enumerate() {
        match window_of(name) {
            Some(w) if first.contains_key(&w) => followers.push((i, first[&w])),
            Some(w) => {
                first.insert(w, leaders.len());
                leaders.push(i);
            }
            None => leaders.push(i),
        }
    }
    let led: Vec<(Placed, Vec<Option<i32>>)> = par::map(&leaders, None, |i| {
        place(&alleles[*i].0, &alleles[*i].1, windows, aliases, options, None)
    })
    .into_iter()
    .collect::<Result<_>>()?;
    let followed: Vec<Placed> = par::map(&followers, None, |(i, leader)| {
        let guide = Guide {
            seq: &alleles[leaders[*leader]].1,
            scores: &led[*leader].1,
        };
        place(&alleles[*i].0, &alleles[*i].1, windows, aliases, options, Some(&guide)).map(|(placed, _)| placed)
    })
    .into_iter()
    .collect::<Result<_>>()?;
    let mut placed: Vec<Placed> = led.into_iter().map(|(placed, _)| placed).chain(followed).collect();
    across_alleles(&mut placed, windows);
    Ok(placed)
}

/// Align one allele to the window of its gene (in the orientation that
/// scores best), compare with every other locus, and call its variants.
/// Also returns its score at every window when no guide was given.
fn place(
    name: &str,
    seq: &[u8],
    windows: &[Window],
    aliases: &HashMap<String, String>,
    options: &PlaceOptions,
    guide: Option<&Guide>,
) -> Result<(Placed, Vec<Option<i32>>)> {
    let gene = gene_for(name, aliases);
    let Some(index) = windows.iter().position(|w| w.coord.gene == gene) else {
        let placed = Placed {
            allele: name.into(),
            gene: gene.into(),
            status: Status::NoCoordinates,
            placement: None,
            variants: vec![],
            reference: vec![],
        };
        return Ok((placed, Vec::new()));
    };
    let own = &windows[index];
    let (reverse, query, aln): (bool, Vec<u8>, Alignment) = own
        .orientations(seq)
        .into_iter()
        .map(|(rev, q)| {
            let a = align(&q, &own.seq, &options.scoring);
            (rev, q, a)
        })
        .max_by_key(|(_, _, a)| a.score)
        .expect("at least one orientation");

    // Genes annotated at exactly the same interval are one locus, not rivals.
    let shared: Vec<String> = windows
        .iter()
        .filter(|w| w.coord.gene != gene && w.same_locus(own))
        .map(|w| w.coord.gene.clone())
        .collect();

    let (rival, scores) = match options.paralog_check {
        true => rival(seq, own, windows, &options.scoring, guide),
        false => (None, Vec::new()),
    };
    let rival = rival.map(|(i, score)| (windows[i].coord.gene.clone(), score));

    let status = if aln.identity() < options.min_identity {
        Status::LowIdentity
    } else if rival.as_ref().is_some_and(|(_, s)| *s >= aln.score) {
        Status::AmbiguousLocus
    } else {
        Status::Ok
    };
    let c = &own.coord;
    // Gene bases beyond either end of the allele, in gene orientation.
    let span = (own.start + aln.ref_start as u64, own.start + aln.ref_end as u64 - 1);
    let (low, high) = (span.0.saturating_sub(c.start), c.end.saturating_sub(span.1));
    let missing = if reverse { (high, low) } else { (low, high) };

    let allele_pos = |index: usize| if reverse { query.len() - index } else { index + 1 };
    let mut agrees = vec![None; aln.ref_end - aln.ref_start];
    for op in &aln.ops {
        if let Op::Pair { q, r } = *op {
            if query[q] == own.seq[r] && query[q] != b'N' {
                agrees[r - aln.ref_start] = Some(q);
            }
        }
    }
    let mut variants = Vec::new();
    if status != Status::LowIdentity {
        for v in variant::call(&aln, &query, &own.seq).with_context(|| format!("allele {name}"))? {
            variants.push(Called {
                kind: v.kind(),
                allele_pos: allele_pos(v.query_index),
                strand_pos: v.query_index + 1,
                reverse,
                key: (own.start + v.offset as u64, v.reference, v.alternate),
            });
        }
    }
    let placed = Placed {
        allele: name.into(),
        gene: gene.into(),
        status,
        placement: Some(Placement {
            window: index,
            contig: c.contig.clone(),
            span,
            reverse,
            identity: aln.identity(),
            score: aln.score,
            rival,
            shared,
            missing,
            length: query.len(),
            agrees,
            row: render::row(&aln, &query, &own.seq),
            insertions: insertions(&aln, &query, own.start),
        }),
        variants,
        reference: vec![],
    };
    Ok((placed, scores))
}

/// An allele on a second gene: the gene another placement would give it.
pub struct Elsewhere {
    /// The allele placed on the other gene, judged by its own differences.
    pub placed: Placed,
    /// The reference of its own gene, the allele, and the reference of the
    /// other gene, base under base along the allele as it was given; `-`
    /// where one of the three lacks a base.
    pub linked: [String; 3],
    /// Where the first base of the first row lies in its own gene, and
    /// that of the third row in the other gene, read in the direction of
    /// the gene: 0 for the first base of the gene, negative before it.
    pub offsets: (i64, i64),
}

/// Two genes whose alleles are compared, with their references base
/// under base.
pub struct GenePair {
    pub genes: (String, String),
    /// The first gene from its first base to its last, read in its own
    /// direction, and under it the second gene; `-` where one of them
    /// lacks a base.
    pub rows: [String; 2],
    /// How many bases of the second gene lie before the first base of its
    /// row; negative if the row begins before the gene.
    pub offset: i64,
}

/// What `elsewhere` finds: the alleles on their second gene, and the
/// pairs of genes they belong to.
pub struct Compared {
    pub alleles: Vec<Elsewhere>,
    pub pairs: Vec<GenePair>,
}

/// The gene an allele is compared with besides its own: the rival that
/// fits it at least as well; for an allele placed away from the gene of
/// its name, that gene. `None` for an allele whose gene is not in question.
fn questioned<'a>(p: &'a Placed, windows: &[Window]) -> Option<&'a str> {
    let at = p.placement.as_ref()?;
    if p.status == Status::LowIdentity {
        return None;
    }
    let named = gene_of(&p.allele);
    match &at.rival {
        Some((gene, score)) if *score >= at.score => Some(gene.as_str()),
        _ if named != p.gene && windows.iter().any(|w| w.coord.gene == named && !w.same_locus(&windows[at.window])) => Some(named),
        _ => None,
    }
}

/// The gene an allele without a place fits best: for one too different
/// from the gene of its name, the gene that fits it better; for one whose
/// gene is not in the list, the gene of the list that fits it best.
/// `None` for a placed allele, and where no other gene was compared.
fn refuge<'a>(p: &'a Placed, seq: &[u8], windows: &'a [Window], scoring: &Scoring) -> Option<&'a str> {
    match &p.placement {
        None => best_locus(seq, windows, scoring).map(|(gene, _)| gene),
        Some(at) if p.status == Status::LowIdentity => at
            .rival
            .as_ref()
            .filter(|(_, score)| *score > at.score)
            .map(|(gene, _)| gene.as_str()),
        Some(_) => None,
    }
}

/// Every allele of two genes that some allele cannot tell apart, placed
/// on the other of the two as well: the alleles in question, and their
/// companions on both genes, so that the two genes can be compared as
/// wholes. A gene in question with several others is paired with the one
/// most of its alleles point to. An allele without a place (too different
/// from its gene, or of a gene the list does not have) is placed on the
/// gene it fits best; it brings no companions.
pub fn elsewhere(alleles: &[(String, Vec<u8>)], placed: &[Placed], windows: &[Window], options: &PlaceOptions) -> Result<Compared> {
    let sequences: HashMap<&str, &[u8]> = alleles.iter().map(|(name, seq)| (name.as_str(), seq.as_slice())).collect();
    // How many alleles of a gene are in question with each other gene.
    let mut pairs: HashMap<(&str, &str), usize> = HashMap::new();
    for p in placed {
        if let Some(other) = questioned(p, windows) {
            *pairs.entry((p.gene.as_str(), other)).or_default() += 1;
        }
    }
    let partner = |gene: &str| -> Option<&str> {
        pairs
            .iter()
            .filter_map(|((a, b), n)| {
                if *a == gene {
                    Some((*b, *n))
                } else if *b == gene {
                    Some((*a, *n))
                } else {
                    None
                }
            })
            .max_by(|x, y| x.1.cmp(&y.1).then(y.0.cmp(x.0)))
            .map(|(other, _)| other)
    };
    let alone = PlaceOptions {
        paralog_check: false,
        ..*options
    };
    let mut wanted: Vec<(&Placed, &str)> = placed
        .iter()
        .filter(|p| p.placement.is_some() && p.status != Status::LowIdentity)
        .filter_map(|p| questioned(p, windows).or_else(|| partner(&p.gene)).map(|gene| (p, gene)))
        .collect();
    let paired = wanted.len();
    wanted.extend(
        placed
            .iter()
            .filter_map(|p| refuge(p, sequences[p.allele.as_str()], windows, &options.scoring).map(|gene| (p, gene))),
    );
    let window_of = |gene: &str| windows.iter().find(|w| w.coord.gene == gene).expect("a gene with a window");
    // The two references of every pair, laid under each other once: the
    // alleles of both genes are then read in the same columns.
    let mut genes: Vec<(&str, &str)> = wanted[..paired]
        .iter()
        .map(|(p, gene)| (p.gene.as_str().min(gene), p.gene.as_str().max(gene)))
        .collect();
    genes.sort_unstable();
    genes.dedup();
    let pairs = genes
        .into_iter()
        .map(|(first, second)| {
            let seq = window_of(first).gene_sequence();
            let itself = Along {
                paired: seq.iter().map(|base| Some(*base)).collect(),
                lacking: vec![Vec::new(); seq.len() + 1],
                offset: 0,
            };
            let other = along(&seq, window_of(second), &options.scoring);
            let [above, _, below] = link(&seq, &itself, &other);
            GenePair {
                genes: (first.to_string(), second.to_string()),
                rows: [above, below],
                offset: other.offset,
            }
        })
        .collect();
    let alleles = par::map(&wanted, None, |(p, gene)| {
        let seq = sequences[p.allele.as_str()];
        let there = HashMap::from([(p.allele.clone(), gene.to_string())]);
        let (other, _) = place(&p.allele, seq, windows, &there, &alone, None)?;
        // An allele of a gene the list does not have has no reference of
        // its own to stand under.
        let first = match &p.placement {
            Some(_) => along(seq, window_of(&p.gene), &options.scoring),
            None => Along {
                paired: vec![None; seq.len()],
                lacking: vec![Vec::new(); seq.len() + 1],
                offset: 0,
            },
        };
        let second = along(seq, window_of(gene), &options.scoring);
        Ok(Elsewhere {
            placed: other,
            offsets: (first.offset, second.offset),
            linked: link(seq, &first, &second),
        })
    })
    .into_iter()
    .collect::<Result<Vec<Elsewhere>>>()?;
    // An allele without a place that is too different from every gene
    // has no other gene to be shown on.
    let homeless: HashSet<&str> = wanted[paired..].iter().map(|(p, _)| p.allele.as_str()).collect();
    let alleles = alleles
        .into_iter()
        .filter(|e| e.placed.status != Status::LowIdentity || !homeless.contains(e.placed.allele.as_str()))
        .collect();
    Ok(Compared { alleles, pairs })
}

/// A reference laid along an allele as it was given.
struct Along {
    /// For each base of the allele, the reference base paired with it;
    /// `None` where the reference has none.
    paired: Vec<Option<u8>>,
    /// Reference bases the allele lacks, before each of its bases (the
    /// last entry: after its last base).
    lacking: Vec<Vec<u8>>,
    /// Where the allele begins in the gene, read in the direction of the
    /// gene: the number of gene bases before the first reference base it
    /// is laid along.
    offset: i64,
}

fn along(seq: &[u8], window: &Window, scoring: &Scoring) -> Along {
    let (reverse, query, aln) = window
        .orientations(seq)
        .into_iter()
        .map(|(reverse, query)| {
            let aln = align(&query, &window.seq, scoring);
            (reverse, query, aln)
        })
        .max_by_key(|(_, _, aln)| aln.score)
        .expect("at least one orientation");
    let n = query.len();
    let base = |r: usize| if reverse { revcomp(&window.seq[r..=r])[0] } else { window.seq[r] };
    let (first, last) = (window.start + aln.ref_start as u64, window.start + aln.ref_end as u64 - 1);
    let mut out = Along {
        paired: vec![None; n],
        lacking: vec![Vec::new(); n + 1],
        offset: if reverse {
            window.coord.end as i64 - last as i64
        } else {
            first as i64 - window.coord.start as i64
        },
    };
    // The next base of the query, in the order it was aligned.
    let mut next = 0;
    for op in &aln.ops {
        match *op {
            Op::Pair { q, r } => {
                out.paired[if reverse { n - 1 - q } else { q }] = Some(base(r));
                next = q + 1;
            }
            Op::Ins { q } => next = q + 1,
            Op::Del { r } if reverse => out.lacking[n - next].insert(0, base(r)),
            Op::Del { r } => out.lacking[next].push(base(r)),
        }
    }
    out
}

/// Three rows of equal length: the first reference, the allele, the
/// second reference.
fn link(seq: &[u8], first: &Along, second: &Along) -> [String; 3] {
    let mut rows = [String::new(), String::new(), String::new()];
    for at in 0..=seq.len() {
        let width = first.lacking[at].len().max(second.lacking[at].len());
        for (row, lacking) in [(0, &first.lacking[at]), (2, &second.lacking[at])] {
            rows[row].extend(lacking.iter().map(|b| *b as char));
            rows[row].extend(std::iter::repeat_n('-', width - lacking.len()));
        }
        rows[1].extend(std::iter::repeat_n('-', width));
        if at < seq.len() {
            rows[0].push(first.paired[at].map_or('-', char::from));
            rows[1].push(seq[at] as char);
            rows[2].push(second.paired[at].map_or('-', char::from));
        }
    }
    rows
}

/// The alleles that fit another gene better than the one they are placed
/// on, with that gene. An allele without a place (too different from its
/// own gene, or of a gene the list does not have) counts only if it is
/// not too different from the gene it fits best as well.
pub fn better_elsewhere(
    alleles: &[(String, Vec<u8>)],
    placed: &[Placed],
    windows: &[Window],
    options: &PlaceOptions,
) -> Result<Vec<(String, String)>> {
    let sequences: HashMap<&str, &[u8]> = alleles.iter().map(|(name, seq)| (name.as_str(), seq.as_slice())).collect();
    let alone = PlaceOptions {
        paralog_check: false,
        ..*options
    };
    let mut better = Vec::new();
    for p in placed {
        let seq = sequences[p.allele.as_str()];
        let gene = match &p.placement {
            Some(at) if p.status != Status::LowIdentity => at
                .rival
                .as_ref()
                .filter(|(_, score)| *score > at.score)
                .map(|(gene, _)| gene.as_str()),
            _ => refuge(p, seq, windows, &options.scoring).filter(|gene| {
                let there = HashMap::from([(p.allele.clone(), gene.to_string())]);
                place(&p.allele, seq, windows, &there, &alone, None).is_ok_and(|(other, _)| other.status == Status::Ok)
            }),
        };
        if let Some(gene) = gene {
            better.push((p.allele.clone(), gene.to_string()));
        }
    }
    Ok(better)
}

/// Judge every allele at every position where an allele of its gene
/// differs from the reference by one base: an allele that has the
/// reference base there gets that base as a `Ref` entry. A base copied
/// from the reference is evidence only if the reference base itself is
/// found in people, and that is checked like any difference.
pub fn across_alleles(placed: &mut [Placed], windows: &[Window]) {
    let mut sites: HashMap<&str, Vec<u64>> = HashMap::new();
    for p in placed.iter() {
        let positions = p.variants.iter().filter(|c| c.kind == Kind::Snv).map(|c| c.key.0);
        sites.entry(p.gene.as_str()).or_default().extend(positions);
    }
    for positions in sites.values_mut() {
        positions.sort_unstable();
        positions.dedup();
    }
    let checks: Vec<Vec<Called>> = placed
        .iter()
        .map(|p| {
            let Some(at) = p.placement.as_ref().filter(|_| p.status != Status::LowIdentity) else {
                return Vec::new();
            };
            let window = &windows[at.window];
            sites[p.gene.as_str()]
                .iter()
                .filter(|pos| (at.span.0..=at.span.1).contains(pos))
                .filter_map(|pos| {
                    let index = at.agrees[(pos - at.span.0) as usize]?;
                    Some(Called {
                        key: variant::reference_base(*pos, window.seq[(pos - window.start) as usize]),
                        kind: Kind::Ref,
                        allele_pos: if at.reverse { at.length - index } else { index + 1 },
                        strand_pos: index + 1,
                        reverse: at.reverse,
                    })
                })
                .collect()
        })
        .collect();
    for (p, reference) in placed.iter_mut().zip(checks) {
        p.reference = reference;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Three alleles of one gene: the reference sequence, one with a
    /// changed base, and a short one that does not reach that base.
    fn placed_on(strand: Strand) -> Vec<Placed> {
        let reference = b"TTGACCAGTCTAGGCATCCGATTACGGAATCCGTAGCTTGACCATGGTACCA";
        let window = Window {
            coord: Coord {
                gene: "G1".to_string(),
                build: "B".to_string(),
                contig: "c".to_string(),
                start: 1005,
                end: 1044,
                strand,
            },
            start: 1000,
            seq: reference.to_vec(),
        };
        let own = |seq: &[u8]| if strand == Strand::Reverse { revcomp(seq) } else { seq.to_vec() };
        let full = &reference[5..45];
        let mut changed = full.to_vec();
        changed[10] = if changed[10] == b'A' { b'C' } else { b'A' };
        let alleles = vec![
            ("G1*01".to_string(), own(full)),
            ("G1*02".to_string(), own(&changed)),
            ("G1*03".to_string(), own(&full[20..])),
        ];
        let options = PlaceOptions {
            min_identity: 0.9,
            paralog_check: false,
            scoring: Scoring::default(),
        };
        let mut placed = place_all(&alleles, &[window], &HashMap::new(), &options).unwrap();
        placed.sort_by(|a, b| a.allele.cmp(&b.allele));
        placed
    }

    fn gene(name: &str, strand: Strand, start: u64, seq: &[u8]) -> Window {
        Window {
            coord: Coord {
                gene: name.to_string(),
                build: "B".to_string(),
                contig: "c".to_string(),
                start: start + 5,
                end: start + seq.len() as u64 - 6,
                strand,
            },
            start,
            seq: seq.to_vec(),
        }
    }

    #[test]
    fn an_allele_between_two_genes_is_shown_on_both() {
        // Two copies of a gene that differ at one base; the second one
        // lies on the other strand and has one base more.
        let first = b"TTGACCAGTCTAGGCATCCGATTACGGAATCCGTAGCTTGACCATGGTACCA";
        let mut second = first.to_vec();
        second[20] = b'G';
        second.insert(30, b'T');
        let windows = [
            gene("G1", Strand::Forward, 1000, first),
            gene("G2", Strand::Reverse, 5000, &revcomp(&second)),
        ];
        // The allele is the second copy with one base missing, named
        // after the first: it fits the second gene better.
        let mut seq = second[5..46].to_vec();
        seq.remove(10);
        let alleles = vec![("G1*01".to_string(), first[5..45].to_vec()), ("G1*02".to_string(), seq.clone())];
        let options = PlaceOptions {
            min_identity: 0.9,
            paralog_check: true,
            scoring: Scoring::default(),
        };
        let placed = place_all(&alleles, &windows, &HashMap::new(), &options).unwrap();
        assert_eq!(
            better_elsewhere(&alleles, &placed, &windows, &options).unwrap(),
            [("G1*02".to_string(), "G2".to_string())]
        );
        let compared = elsewhere(&alleles, &placed, &windows, &options).unwrap();
        // The two genes under each other: one changed base, and one base
        // only the second gene has.
        let [pair] = &compared.pairs[..] else { panic!("one pair of genes") };
        assert_eq!((pair.genes.0.as_str(), pair.genes.1.as_str(), pair.offset), ("G1", "G2", 0));
        assert_eq!(pair.rows[0].replace('-', ""), String::from_utf8(first[5..47].to_vec()).unwrap());
        assert_eq!(pair.rows[1].replace('-', ""), String::from_utf8(second[5..48].to_vec()).unwrap());
        assert_eq!(pair.rows[0].bytes().zip(pair.rows[1].bytes()).filter(|(x, y)| x != y).count(), 2);
        // Its companion on the gene is compared with the other gene too.
        let other = compared.alleles;
        assert_eq!(other.len(), 2);
        let other = other.iter().find(|e| e.placed.allele == "G1*02").unwrap();
        let [own, allele, rival] = &other.linked;
        assert_eq!((other.placed.gene.as_str(), other.offsets), ("G2", (0, 0)));
        assert_eq!(allele.replace('-', ""), String::from_utf8(seq).unwrap());
        assert_eq!((own.len(), rival.len()), (allele.len(), allele.len()));
        // Against its own gene: the changed base, the base only the second
        // gene has, and the base the allele lacks. Against the other gene:
        // only the base it lacks, read in the direction of the allele.
        let columns = |a: &str, b: &str| a.bytes().zip(b.bytes()).filter(|(x, y)| x != y).count();
        assert_eq!((columns(own, allele), columns(rival, allele)), (3, 1));
        assert_eq!(rival.replace('-', ""), String::from_utf8(second[5..46].to_vec()).unwrap());
    }

    #[test]
    fn an_allele_without_a_place_is_shown_on_the_gene_it_fits() {
        // Two unrelated genes.
        let first = b"TTGACCAGTCTAGGCATCCGATTACGGAATCCGTAGCTTGACCATGGTACCA";
        let second = b"GCGTTAACCGGATATTCGCGCAATGCATTTGGCCAAGTCGTCAAGGGTTTAC";
        let windows = [
            gene("G1", Strand::Forward, 1000, first),
            gene("G2", Strand::Reverse, 5000, &revcomp(second)),
        ];
        let alleles = vec![
            ("G1*01".to_string(), first[5..45].to_vec()),
            // Named after the first gene, with the sequence of the second.
            ("G1*02".to_string(), second[5..45].to_vec()),
            // Of a gene the list does not have.
            ("G9*01".to_string(), second[3..47].to_vec()),
            // Like no gene at all.
            ("G9*02".to_string(), b"ACACACACACACACACACACACACACACACACACACACAC".to_vec()),
        ];
        let options = PlaceOptions {
            min_identity: 0.9,
            paralog_check: true,
            scoring: Scoring::default(),
        };
        let mut placed = place_all(&alleles, &windows, &HashMap::new(), &options).unwrap();
        placed.sort_by(|a, b| a.allele.cmp(&b.allele));
        let status: Vec<Status> = placed.iter().map(|p| p.status).collect();
        assert_eq!(
            status,
            [Status::Ok, Status::LowIdentity, Status::NoCoordinates, Status::NoCoordinates]
        );
        let fits_second = [("G1*02".to_string(), "G2".to_string()), ("G9*01".to_string(), "G2".to_string())];
        assert_eq!(better_elsewhere(&alleles, &placed, &windows, &options).unwrap(), fits_second);
        let compared = elsewhere(&alleles, &placed, &windows, &options).unwrap();
        // They bring no pair of genes and no companions.
        assert!(compared.pairs.is_empty());
        let shown: Vec<(&str, &str, Status)> = compared
            .alleles
            .iter()
            .map(|e| (e.placed.allele.as_str(), e.placed.gene.as_str(), e.placed.status))
            .collect();
        assert_eq!(shown, [("G1*02", "G2", Status::Ok), ("G9*01", "G2", Status::Ok)]);
        // Without a gene of its own, the allele stands under one reference.
        let [own, allele, other] = &compared.alleles[1].linked;
        assert!(own.bytes().all(|b| b == b'-'));
        assert_eq!(allele, other);
    }

    #[test]
    fn every_allele_is_judged_where_another_differs() {
        for strand in [Strand::Forward, Strand::Reverse] {
            let placed = placed_on(strand);
            // The changed base is the 11th of the gene on the genome strand.
            let (site, base) = (1015u64, b"TTGACCAGTCTAGGCATCCG"[15]);
            assert_eq!(placed[1].variants.len(), 1);
            assert_eq!(placed[1].variants[0].key.0, site);
            assert!(placed[1].reference.is_empty(), "its own difference is not also a reference base");
            let check = &placed[0].reference;
            assert_eq!(check.len(), 1, "the reference-identical allele is judged at that position");
            assert_eq!(check[0].key, variant::reference_base(site, base));
            assert_eq!(check[0].kind, Kind::Ref);
            assert_eq!(
                check[0].allele_pos, placed[1].variants[0].allele_pos,
                "same base, same place in the allele"
            );
            assert!(
                placed[2].reference.is_empty(),
                "an allele that does not reach the position is not judged there"
            );
        }
    }

    #[test]
    fn aliases_reach_candidates_and_whole_genes() {
        let aliases: HashMap<String, String> = [("IGHV4-4*02", "IGHV4-4B"), ("IGHV9-9", "IGHV3-30")]
            .iter()
            .map(|(a, g)| (a.to_string(), g.to_string()))
            .collect();
        assert_eq!(gene_for("IGHV4-4*02", &aliases), "IGHV4-4B");
        assert_eq!(gene_for("IGHV4-4*02_S1234", &aliases), "IGHV4-4B");
        assert_eq!(gene_for("IGHV4-4*05", &aliases), "IGHV4-4");
        assert_eq!(gene_for("IGHV9-9*01_S1", &aliases), "IGHV3-30");
        assert_eq!(gene_for("IGHV9-9-1*01", &aliases), "IGHV9-9-1");
    }
}
