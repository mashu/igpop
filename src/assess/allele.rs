//! One allele: the verdicts of its bases and its haplotype check combined
//! into one verdict, with the reason in words. Its bases are its own
//! differences from the reference and the reference bases it has where
//! another allele of its gene differs.

use super::{assess_variant, AlleleHaplotype, Filter, HaplotypeSupport, Judge, VariantResult, Verdict};
use crate::hap;
use crate::locus::{Placed, Status};
use crate::stats;

/// Why an allele's variants calibrate the score.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Yardstick {
    /// Named as trusted and cleanly placed.
    Named,
    /// Two or more differences whose combination is established as a
    /// haplotype: real variation found by the data, rare alleles included.
    Haplotype,
    No,
}

impl Yardstick {
    pub fn as_str(self) -> &'static str {
        match self {
            Yardstick::Named => "named",
            Yardstick::Haplotype => "haplotype",
            Yardstick::No => ".",
        }
    }
}

/// Everything concluded about one allele.
/// Filter of an allele whose variants pass but whose sequence the phased
/// panel does not have.
pub const SEQUENCE_NOT_IN_PANEL: &str = "sequence_not_in_panel";

pub struct AlleleResult<'a> {
    pub placed: &'a Placed,
    /// The genome build the allele was placed and judged on.
    pub build: &'a str,
    /// Named as trusted (by `--trusted` or the candidate marker).
    pub trusted: bool,
    /// Whether, and why, its variants calibrate the score.
    pub yardstick: Yardstick,
    pub variants: Vec<VariantResult>,
    /// What was concluded about the reference bases it has where another
    /// allele of its gene differs, in the order of `placed.reference`.
    pub reference: Vec<VariantResult>,
    /// The verdict from the frequencies of its bases alone.
    pub by_frequency: Verdict,
    /// The verdict: `by_frequency`, raised to `supported` if the allele's
    /// exact sequence is established as a haplotype and only one of its
    /// bases lacks population support.
    pub verdict: Verdict,
    pub reason: String,
    pub notes: Vec<String>,
    pub haplotype: Option<hap::Assessment>,
    /// Share of arbitrary changes found on at least as many chromosomes
    /// as this allele's exact sequence.
    pub haplotype_coincidence: Option<f64>,
    /// Set if the haplotype check supports the allele.
    pub haplotype_support: Option<HaplotypeSupport>,
}

impl AlleleResult<'_> {
    /// Its variants calibrate the score.
    pub fn calibrates(&self) -> bool {
        self.yardstick != Yardstick::No
    }

    /// Which evidence makes the allele `supported`.
    pub fn supported_by(&self) -> &'static str {
        if self.verdict != Verdict::Supported {
            return ".";
        }
        match (self.by_frequency == Verdict::Supported, self.haplotype_support.is_some()) {
            (true, true) => "frequency+haplotype",
            (true, false) => "frequency",
            (false, true) => "haplotype",
            (false, false) => ".",
        }
    }

    pub fn ids(&self, wanted: impl Fn(&VariantResult) -> bool) -> Vec<String> {
        self.variants.iter().filter(|v| wanted(v)).map(|v| v.id.clone()).collect()
    }

    /// Every base the allele is judged by: its differences, then the
    /// reference bases at the other variable positions of its gene.
    pub fn judged(&self) -> impl Iterator<Item = &VariantResult> {
        self.variants.iter().chain(&self.reference)
    }

    /// The bases that can be held against the allele: its differences,
    /// and the reference bases that were looked for and lack support. A
    /// reference base without population data is not held against it.
    fn held(&self) -> impl Iterator<Item = &VariantResult> {
        let weak = |v: &&VariantResult| matches!(v.verdict, Verdict::Inconclusive | Verdict::NeedsConfirmation);
        self.variants.iter().chain(self.reference.iter().filter(weak))
    }

    /// The reference bases that are not supported.
    pub fn reference_unsupported(&self) -> Vec<String> {
        self.held().skip(self.variants.len()).map(|v| v.id.clone()).collect()
    }

    /// The lowest-scoring base: an allele is only as well supported as
    /// its weakest base.
    pub fn weakest(&self) -> Option<(f64, &str)> {
        let mut weakest: Option<(f64, &str)> = None;
        for v in self.judged() {
            if let Some(x) = v.score {
                if weakest.is_none_or(|(w, _)| x < w) {
                    weakest = Some((x, &v.id));
                }
            }
        }
        weakest
    }

    /// Why the allele did not pass: the filters of its variants with counts.
    pub fn filters(&self) -> String {
        if matches!(self.placed.status, Status::NoCoordinates | Status::LowIdentity) {
            return self.placed.status.as_str().to_string();
        }
        let parts: Vec<String> = Filter::ALL
            .iter()
            .filter_map(|f| {
                let k = self.held().filter(|v| v.filters.contains(f)).count();
                (k > 0).then(|| format!("{}:{k}", f.as_str()))
            })
            .collect();
        if self.contradicted() {
            return SEQUENCE_NOT_IN_PANEL.to_string();
        }
        if parts.is_empty() {
            ".".to_string()
        } else {
            parts.join(",")
        }
    }

    /// Supported by the frequencies of its variants, yet the phased panel,
    /// which has every one of them, has the exact sequence on no chromosome.
    pub fn contradicted(&self) -> bool {
        self.by_frequency == Verdict::Supported && self.verdict == Verdict::Inconclusive
    }

    pub fn hap_status(&self) -> &'static str {
        self.haplotype.as_ref().map_or("not_checked", |h| h.status(self.variants.len()))
    }
}

/// The bases with this verdict, by their ids.
fn with(of: &[VariantResult], verdict: Verdict) -> Vec<&str> {
    of.iter().filter(|v| v.verdict == verdict).map(|v| v.id.as_str()).collect()
}

/// The reference bases of an allele none of which lacks support, in
/// words; `None` if it is judged at no reference base. `other` is
/// "other " for an allele with differences of its own.
fn reference_words(reference: &[VariantResult], other: &str) -> Option<String> {
    let total = reference.len();
    let supported = with(reference, Verdict::Supported).len();
    match total - supported {
        _ if total == 0 => None,
        0 => Some(format!(
            "the reference base at the {total} {other}variable position(s) of the gene has population support"
        )),
        unknown => Some(format!(
            "the reference base at {supported} of {total} {other}variable position(s) of the gene has population support, {unknown} without population data"
        )),
    }
}

/// `other_build`: a build on which the allele's gene does have coordinates.
pub fn assess_allele<'a>(
    judge: &Judge,
    placed: &'a Placed,
    build: &'a str,
    trusted: bool,
    yardstick: Yardstick,
    haplotype: AlleleHaplotype,
    other_build: Option<&str>,
) -> AlleleResult<'a> {
    let variants: Vec<VariantResult> = placed.variants.iter().map(|c| assess_variant(judge, placed, c)).collect();
    let reference: Vec<VariantResult> = placed.reference.iter().map(|c| assess_variant(judge, placed, c)).collect();
    let total = variants.len();
    // The bases with a verdict, in words: the allele's own differences,
    // and the reference bases at the other variable positions of its gene.
    let weakest = |verdict: Verdict, what: &str| {
        let (own, copied) = (with(&variants, verdict), with(&reference, verdict));
        let mut parts = Vec::new();
        if !own.is_empty() {
            parts.push(format!("{} of {total} variant(s) {what}: {}", own.len(), own.join(";")));
        }
        if !copied.is_empty() {
            parts.push(format!(
                "the reference base at {} of {} {}variable position(s) of the gene {what}: {}",
                copied.len(),
                reference.len(),
                if total == 0 { "" } else { "other " },
                copied.join(";")
            ));
        }
        (verdict, parts.join("; "))
    };
    let any = |verdict: Verdict, of: &[VariantResult]| of.iter().any(|v| v.verdict == verdict);
    // A reference base without population data is not held against an
    // allele: only a base that was looked for can lack support.
    let lacks = |verdict: Verdict| any(verdict, &variants) || any(verdict, &reference);
    // By frequency, the verdict of an allele is that of its weakest base.
    let (by_frequency, frequency_reason) = match placed.status {
        Status::NoCoordinates => (
            Verdict::NotPlaced,
            match other_build {
                Some(other) => format!("its gene has coordinates on {other} only: run again with --build {other}"),
                None => "its gene is missing from the coordinates table".to_string(),
            },
        ),
        Status::LowIdentity => (
            Verdict::NotPlaced,
            "too different from the locus of its gene (below --min-identity)".to_string(),
        ),
        _ if lacks(Verdict::NeedsConfirmation) => weakest(Verdict::NeedsConfirmation, "without population support"),
        _ if lacks(Verdict::Inconclusive) => weakest(Verdict::Inconclusive, "with weak population support"),
        _ if total == 0 => (
            Verdict::MatchesReference,
            match reference_words(&reference, "") {
                Some(words) => format!("no difference from the reference genome; {words}"),
                None => "no difference from the reference genome".to_string(),
            },
        ),
        _ if any(Verdict::NotAssessed, &variants) => weakest(Verdict::NotAssessed, "without population data"),
        _ => (
            Verdict::Supported,
            match reference_words(&reference, "other ") {
                Some(words) => format!("all variants ({total}) have population support; {words}"),
                None => format!("all variants ({total}) have population support"),
            },
        ),
    };
    // An allele whose exact sequence is established as a haplotype is
    // supported although one of its bases is too rare to pass by frequency:
    // on the phased chromosomes that base lies together with the allele's
    // other differences, all of which pass. The phase vouches for one base
    // only; with two or more lacking support, the frequencies decide.
    let undecided = matches!(
        by_frequency,
        Verdict::Inconclusive | Verdict::NeedsConfirmation | Verdict::NotAssessed
    );
    let lacking = variants.iter().filter(|v| v.verdict != Verdict::Supported).count()
        + reference
            .iter()
            .filter(|v| matches!(v.verdict, Verdict::Inconclusive | Verdict::NeedsConfirmation))
            .count();
    // The reverse also holds: frequencies show that each variant exists, not
    // that they occur together. A complete lookup that finds the sequence on
    // no phased chromosome leaves the combination unsupported.
    let absent = haplotype
        .assessment
        .as_ref()
        .and_then(|a| a.exact.as_ref())
        .map(|exact| stats::total(exact))
        .filter(|exact| exact.ac == 0);
    let (verdict, reason) = match (&haplotype.support, absent) {
        (_, Some(exact)) if by_frequency == Verdict::Supported => (
            Verdict::Inconclusive,
            format!(
                "every variant has population support, but none of the {} phased chromosomes has this exact sequence",
                exact.an
            ),
        ),
        (Some(h), _) if undecided && lacking == 1 => (
            Verdict::Supported,
            format!(
                "exact sequence on {} chromosomes of {} people in the phased panel, with every other base supported; by frequency alone: {frequency_reason}",
                h.chromosomes, h.donors
            ),
        ),
        (Some(h), _) if undecided => (
            by_frequency,
            format!(
                "{frequency_reason}; its exact sequence is on {} chromosomes of {} people in the phased panel, but {lacking} of its bases lack population support, and the phase vouches for one at most",
                h.chromosomes, h.donors
            ),
        ),
        _ => (by_frequency, frequency_reason),
    };

    let mut notes: Vec<String> = Vec::new();
    if placed.status == Status::AmbiguousLocus {
        notes.push("fits another locus at least as well (see alignments.tsv)".to_string());
    }
    if let Some(p) = &placed.placement {
        if !p.shared.is_empty() {
            notes.push(format!("locus shared with {}", p.shared.join(",")));
        }
        if p.missing.0 + p.missing.1 > 0 {
            notes.push(format!(
                "shorter than the gene: {} base(s) missing at 5', {} at 3'",
                p.missing.0, p.missing.1
            ));
        }
    }
    let flagged = variants.iter().filter(|v| !v.site_qc.is_empty()).count();
    if flagged > 0 {
        notes.push(format!(
            "{flagged} difference(s) at positions where the genotypes of a dataset are less reliable (column site_quality says why)"
        ));
    }
    AlleleResult {
        placed,
        build,
        trusted,
        yardstick,
        variants,
        reference,
        by_frequency,
        verdict,
        reason,
        notes,
        haplotype: haplotype.assessment,
        haplotype_coincidence: haplotype.coincidence,
        haplotype_support: haplotype.support,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assess::haplotype::HaplotypeSupport;
    use crate::assess::{ScoreModel, ScoreSource};
    use crate::config::Limits;
    use crate::evidence::tests::evidence;
    use crate::locus::{Called, Placement};
    use crate::variant::{reference_base, Key, Kind};

    /// An allele with `variants` and the reference base at `reference`,
    /// judged against population data with `records` (chromosomes of
    /// 1,000 carrying each change), without a score curve.
    fn assess_with(records: &[(Key, u32)], variants: &[Key], reference: &[Key], haplotype: AlleleHaplotype) -> (Verdict, String) {
        let ev = evidence(records);
        let model = ScoreModel {
            calibration: None,
            source: ScoreSource::None,
            description: String::new(),
            points: Vec::new(),
        };
        let limits = Limits {
            common: 0.01,
            supported: 2.0,
            confirm: 0.1,
            coincidence: 0.05,
        };
        let called = |key: &Key, kind: Kind| Called {
            key: key.clone(),
            kind,
            allele_pos: (key.0 - 93) as usize,
            strand_pos: (key.0 - 93) as usize,
            reverse: false,
        };
        let placed = Placed {
            allele: "G1*01".to_string(),
            gene: "G1".to_string(),
            status: Status::Ok,
            placement: Some(Placement {
                window: 0,
                contig: "c".to_string(),
                span: (94, 160),
                reverse: false,
                identity: 1.0,
                score: 54,
                rival: None,
                shared: Vec::new(),
                missing: (0, 0),
                length: 67,
                agrees: Vec::new(),
                row: Vec::new(),
                insertions: Vec::new(),
            }),
            variants: variants.iter().map(|k| called(k, Kind::Snv)).collect(),
            reference: reference.iter().map(|k| called(k, Kind::Ref)).collect(),
        };
        let judge = Judge {
            ev: &ev,
            model: &model,
            limits: &limits,
        };
        let result = assess_allele(&judge, &placed, "B", true, Yardstick::No, haplotype, None);
        (result.verdict, result.reason)
    }

    fn no_haplotype() -> AlleleHaplotype {
        AlleleHaplotype {
            assessment: None,
            coincidence: None,
            support: None,
        }
    }

    /// The exact sequence on five chromosomes of five people.
    fn found_in_five_people() -> AlleleHaplotype {
        AlleleHaplotype {
            assessment: None,
            coincidence: Some(0.01),
            support: Some(HaplotypeSupport {
                chromosomes: 5,
                donors: 5,
                coincidence: 0.01,
            }),
        }
    }

    /// An allele identical to the reference, judged at one position where
    /// another allele of its gene differs.
    fn verdict_with(copies_of_variant: u32) -> (Verdict, String) {
        let change: Key = (100, b"A".to_vec(), b"G".to_vec());
        assess_with(&[(change, copies_of_variant)], &[], &[reference_base(100, b'A')], no_haplotype())
    }

    #[test]
    fn the_phase_vouches_for_one_weak_base_at_most() {
        let change = |pos: u64| -> Key { (pos, b"A".to_vec(), b"G".to_vec()) };
        // A frequent difference and a rare one, found together: supported.
        let (verdict, reason) = assess_with(
            &[(change(100), 300), (change(110), 1)],
            &[change(100), change(110)],
            &[],
            found_in_five_people(),
        );
        assert!(verdict == Verdict::Supported, "{} {reason}", verdict.as_str());
        assert!(reason.starts_with("exact sequence on 5 chromosomes of 5 people"), "{reason}");
        // Two rare differences: the frequencies decide.
        let (verdict, reason) = assess_with(
            &[(change(100), 300), (change(110), 1), (change(120), 1)],
            &[change(100), change(110), change(120)],
            &[],
            found_in_five_people(),
        );
        assert!(verdict == Verdict::Inconclusive, "{} {reason}", verdict.as_str());
        assert!(reason.ends_with("the phase vouches for one at most"), "{reason}");
    }

    #[test]
    fn a_reference_base_nobody_has_is_held_against_the_allele() {
        // The reference base is frequent: the allele matches the reference.
        let (verdict, reason) = verdict_with(300);
        assert!(verdict == Verdict::MatchesReference, "{} {reason}", verdict.as_str());
        assert!(
            reason.ends_with("the reference base at the 1 variable position(s) of the gene has population support"),
            "{reason}"
        );
        // Every chromosome has the variant: the reference base was looked
        // for and never seen.
        let (verdict, reason) = verdict_with(1000);
        assert!(verdict == Verdict::NeedsConfirmation, "{} {reason}", verdict.as_str());
        assert!(reason.contains("the reference base at 1 of 1 variable position"), "{reason}");
    }
}
