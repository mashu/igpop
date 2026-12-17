//! The haplotype check of every allele, and how often an arbitrary change
//! would pass it.

use crate::evidence::{self, Evidence};
use crate::hap;
use crate::locus::{Placed, Status, Window};
use crate::stats;

/// With one difference, "its exact sequence is on these chromosomes" says
/// no more than the frequency of that difference in the same genomes: the
/// phase can only vouch for differences that occur together.
pub const MIN_DIFFERENCES: usize = 2;

/// The people the chromosomes must come from: two chromosomes of one person
/// can be one artefact called twice.
pub const MIN_PEOPLE: u32 = 2;

/// The haplotype check supports an allele.
#[derive(Clone, Copy)]
pub struct HaplotypeSupport {
    /// Founder chromosomes with exactly the allele's sequence.
    pub chromosomes: u32,
    /// The people carrying them.
    pub donors: u32,
    /// Share of arbitrary single-base changes of real chromosomes found on
    /// at least that many chromosomes.
    pub coincidence: f64,
}

/// The haplotype check of one allele.
#[derive(Clone)]
pub struct AlleleHaplotype {
    pub assessment: Option<hap::Assessment>,
    pub coincidence: Option<f64>,
    pub support: Option<HaplotypeSupport>,
}

/// The haplotype check of every allele, and its calibration.
pub struct HaplotypeCheck {
    /// Per allele, in the order of `placed`.
    pub alleles: Vec<Option<hap::Assessment>>,
    /// `None` without a phased panel.
    pub coincidence: Option<hap::Coincidence>,
}

impl HaplotypeCheck {
    pub fn new(ev: &Evidence, windows: &[Window], placed: &[Placed]) -> Self {
        let Some(panel) = &ev.panel else {
            return HaplotypeCheck {
                alleles: placed.iter().map(|_| None).collect(),
                coincidence: None,
            };
        };
        let alleles = placed
            .iter()
            .map(|p| match &p.placement {
                // The panel is read for whole chromosomes only: elsewhere
                // it has no record, which is not a chromosome without variants.
                Some(at) if p.status != Status::LowIdentity && evidence::whole_chromosome(&at.contig) => {
                    let keys: Vec<_> = p.variants.iter().map(|c| &c.key).collect();
                    Some(panel.assess(&at.contig, at.span, &keys))
                }
                _ => None,
            })
            .collect();
        // Calibrated on the loci of the run, each counted once.
        let mut loci: Vec<(&str, u64, u64)> = placed
            .iter()
            .filter_map(|p| p.placement.as_ref())
            .map(|at| &windows[at.window].coord)
            .map(|c| (c.contig.as_str(), c.start, c.end))
            .collect();
        loci.sort();
        loci.dedup();
        let mut coincidence = hap::Coincidence::default();
        for (contig, start, end) in loci {
            coincidence.add_locus(panel, contig, (start, end));
        }
        HaplotypeCheck {
            alleles,
            coincidence: Some(coincidence),
        }
    }

    /// The check of the allele at `index`. Its haplotype supports it if it
    /// has at least two differences, so that the phase says something the
    /// frequencies of its single differences do not; its exact sequence is
    /// on at least two founder chromosomes of at least two people (one
    /// chromosome can be a genotyping error, and one person, a cell line
    /// whose immunoglobulin loci are rearranged); and fewer than `limit` of
    /// arbitrary changes are found that often.
    pub fn of(&self, index: usize, n_variants: usize, limit: f64) -> AlleleHaplotype {
        self.judge(self.alleles[index].clone(), n_variants, limit)
    }

    /// The same check for an allele that is not one of the run: a
    /// placement on a second gene, judged against the chance of this run.
    pub fn elsewhere(&self, ev: &Evidence, p: &Placed, limit: f64) -> AlleleHaplotype {
        let assessment = match (&ev.panel, &p.placement) {
            (Some(panel), Some(at)) if p.status != Status::LowIdentity && evidence::whole_chromosome(&at.contig) => {
                let keys: Vec<_> = p.variants.iter().map(|c| &c.key).collect();
                Some(panel.assess(&at.contig, at.span, &keys))
            }
            _ => None,
        };
        self.judge(assessment, p.variants.len(), limit)
    }

    fn judge(&self, assessment: Option<hap::Assessment>, n_variants: usize, limit: f64) -> AlleleHaplotype {
        let exact = assessment.as_ref().and_then(|a| a.exact.as_ref()).map(|e| stats::total(e).ac);
        let coincidence = match (exact, &self.coincidence) {
            (Some(chromosomes), Some(c)) if n_variants > 0 => Some(c.rate(chromosomes)),
            _ => None,
        };
        let support = match (exact, coincidence, &assessment) {
            (Some(chromosomes), Some(rate), Some(a))
                if n_variants >= MIN_DIFFERENCES && chromosomes >= 2 && a.exact_donors.unwrap_or(0) >= MIN_PEOPLE && rate <= limit =>
            {
                Some(HaplotypeSupport {
                    chromosomes,
                    donors: a.exact_donors.unwrap_or(0),
                    coincidence: rate,
                })
            }
            _ => None,
        };
        AlleleHaplotype {
            assessment,
            coincidence,
            support,
        }
    }

    /// The smallest number of chromosomes that counts as support.
    pub fn required(&self, limit: f64) -> Option<u32> {
        let coincidence = self.coincidence.as_ref()?;
        (2..=100_000).find(|c| coincidence.rate(*c) <= limit)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::PopCount;

    /// The exact sequence on `chromosomes` chromosomes of `people` people.
    fn found_on(chromosomes: u32, people: u32) -> hap::Assessment {
        let mut exact = [PopCount::default(); 5];
        exact[0] = PopCount::new(chromosomes, 1000);
        hap::Assessment {
            untested: Vec::new(),
            carrying: exact,
            exact: Some(exact),
            exact_donors: Some(people),
        }
    }

    #[test]
    fn the_phase_counts_for_differences_found_together_in_two_people() {
        // Of 1,000 arbitrary changes, 30 are found on one chromosome and 10
        // on two or more.
        let check = HaplotypeCheck {
            alleles: Vec::new(),
            coincidence: Some(hap::Coincidence::from_counts(&[(1, 30), (2, 10)], 1000)),
        };
        let supports = |chromosomes, people, differences| {
            check
                .judge(Some(found_on(chromosomes, people)), differences, 0.05)
                .support
                .is_some()
        };
        assert!(supports(5, 5, 2));
        // One difference: the same fact as its frequency in these genomes.
        assert!(!supports(5, 5, 1));
        // Two chromosomes of one person.
        assert!(!supports(2, 1, 2));
        // One chromosome.
        assert!(!supports(1, 1, 2));
    }
}
