//! What a run is asked to do: its inputs as text, its limits, and which
//! data it may read.

use crate::io;
use anyhow::{bail, Result};
use std::collections::{HashMap, HashSet};
use std::path::PathBuf;

/// The limits a verdict depends on.
#[derive(Clone)]
pub struct Limits {
    /// Frequency a `common` variant must demonstrably reach.
    pub common: f64,
    /// Score from which a variant is `supported`.
    pub supported: f64,
    /// Score up to which a variant is `needs_confirmation`.
    pub confirm: f64,
    /// A haplotype supports an allele if fewer than this share of
    /// arbitrary changes are found as often.
    pub coincidence: f64,
}

/// Where one data source is read from.
#[derive(Clone, Default)]
pub enum Choice {
    /// The default for the build, if there is one.
    #[default]
    Default,
    /// This path or URL.
    Custom(String),
    /// Not used.
    Off,
}

impl Choice {
    /// `main`: for the build the run was asked for. A file given by the
    /// user belongs to that build; any other build uses its default.
    pub(crate) fn resolve(&self, default: Option<&str>, main: bool) -> Option<String> {
        match self {
            Choice::Custom(spec) if main => Some(spec.clone()),
            Choice::Default | Choice::Custom(_) => default.map(str::to_string),
            Choice::Off => None,
        }
    }
}

/// A named text: the content of an input file and what to call it in
/// messages.
#[derive(Clone)]
pub struct Text {
    pub name: String,
    pub content: String,
}

/// Everything a run needs. `Config::new` gives the defaults.
pub struct Config {
    /// Allele FASTA.
    pub alleles: Text,
    /// Coordinates table; `None` = the shipped human IGH table.
    pub coords: Option<Text>,
    /// Genome build, in any spelling `io::normalise_build` accepts.
    pub build: String,
    /// Judge a gene that has coordinates only on another build with the
    /// data of that build.
    pub other_builds: bool,
    /// `allele<TAB>gene` table; `None` = the shipped one, if the shipped
    /// coordinates are used.
    pub aliases: Option<Text>,
    /// Place an allele whose gene is not in the coordinates table on the
    /// locus its sequence fits best, instead of leaving it unplaced. The
    /// alias table asks the same for single alleles or genes with the
    /// gene `?` (`BY_SEQUENCE`).
    pub place_unknown: bool,
    /// Trusted allele names, one per line; `None` = by `candidate_marker`.
    pub trusted: Option<String>,
    /// Alleles whose name contains this are candidates, the others trusted.
    pub candidate_marker: String,
    /// A `score_model.tsv` of an earlier run.
    pub calibration: Option<Text>,
    pub limits: Limits,
    /// Reference FASTA; `None` = the default for the build.
    pub reference: Option<String>,
    pub kgp: Choice,
    pub gnomad: Choice,
    pub dbsnp: Choice,
    /// Read the further datasets of the build (ALFA, GenomeAsia, ToMMo,
    /// WBBC).
    pub more_datasets: bool,
    pub phased: Choice,
    pub pedigree: Option<String>,
    /// dbSNP datasets left out by name.
    pub dbsnp_exclude: Vec<String>,
    /// Where downloaded regions are kept; `None` = no cache.
    pub cache_dir: Option<PathBuf>,
    /// Reference bases added on each side of a locus.
    pub flank: u64,
    pub min_identity: f64,
    pub paralog_check: bool,
    /// Write `score_points.tsv`: every change the score was calibrated on.
    pub score_points: bool,
    /// Place an allele that fits another gene better than the gene of its
    /// name on that gene.
    pub remap: bool,
    /// Allele names, one per line, that go into the final table whatever
    /// their verdict, and names that stay out of it whatever their verdict.
    pub include: Option<Text>,
    pub exclude: Option<Text>,
    /// Output prefix, used in the report to name the other files.
    pub prefix: String,
}

impl Config {
    pub fn new(alleles: Text) -> Self {
        Config {
            alleles,
            coords: None,
            build: "38".to_string(),
            other_builds: true,
            aliases: None,
            place_unknown: false,
            trusted: None,
            candidate_marker: "_S".to_string(),
            calibration: None,
            limits: Limits {
                common: 0.01,
                supported: 2.0,
                confirm: 0.1,
                coincidence: 0.05,
            },
            reference: None,
            kgp: Choice::Default,
            gnomad: Choice::Default,
            dbsnp: Choice::Default,
            more_datasets: true,
            phased: Choice::Default,
            pedigree: None,
            dbsnp_exclude: vec!["SGDP_PRJ".to_string()],
            cache_dir: None,
            flank: 100,
            min_identity: 0.9,
            paralog_check: true,
            score_points: false,
            remap: false,
            include: None,
            exclude: None,
            prefix: "igpop".to_string(),
        }
    }

    pub(crate) fn check(&self) -> Result<()> {
        if self.limits.confirm >= self.limits.supported {
            bail!("the confirm score must be below the supported score");
        }
        self.by_hand().map(|_| ())
    }

    /// What the user decided by name about the final table: `true` for an
    /// allele of `include`, `false` for one of `exclude`.
    pub(crate) fn by_hand(&self) -> Result<HashMap<&str, bool>> {
        let mut decided = HashMap::new();
        if self.include.is_none() && self.exclude.is_none() {
            return Ok(decided);
        }
        let known: HashSet<&str> = io::fasta_records(&self.alleles.content).into_iter().map(|(name, _)| name).collect();
        for (list, included) in [(&self.include, true), (&self.exclude, false)] {
            let Some(list) = list else { continue };
            for name in io::names(&list.content) {
                if !known.contains(name) {
                    bail!("{}: no allele named '{name}' in {}", list.name, self.alleles.name);
                }
                if decided.insert(name, included) == Some(!included) {
                    bail!("'{name}' is listed both to be included and to be left out");
                }
            }
        }
        Ok(decided)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn text(name: &str, content: &str) -> Text {
        Text {
            name: name.to_string(),
            content: content.to_string(),
        }
    }

    #[test]
    fn the_final_table_is_decided_by_name() {
        let mut config = Config::new(text("a.fasta", ">A*01 first\nACGT\n>A*02\nAC\nGT\n"));
        assert!(config.by_hand().unwrap().is_empty());
        config.include = Some(text("keep.txt", "# kept by hand\nA*02\n\n"));
        config.exclude = Some(text("drop.txt", "A*01\n"));
        let decided = config.by_hand().unwrap();
        assert_eq!((decided["A*02"], decided["A*01"]), (true, false));
        assert_eq!(io::fasta_records(&config.alleles.content)[1], ("A*02", ">A*02\nAC\nGT\n"));
    }

    #[test]
    fn a_name_must_be_an_allele_and_decided_once() {
        let mut config = Config::new(text("a.fasta", ">A*01\nACGT\n"));
        config.include = Some(text("keep.txt", "A*03\n"));
        assert!(config.check().unwrap_err().to_string().contains("no allele named 'A*03'"));
        config.include = Some(text("keep.txt", "A*01\n"));
        config.exclude = Some(text("drop.txt", "A*01\n"));
        assert!(config.check().unwrap_err().to_string().contains("both"));
    }
}
