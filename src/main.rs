//! The command-line program: options and files in, files out. Everything
//! else is in the library (`lib.rs`).

use anyhow::{Context, Result};
use clap::{Parser, Subcommand};
use igpop::{Choice, Config, Text};
use std::path::{Path, PathBuf};

const ABOUT: &str = "\
Do population data support your germline alleles?

igpop places each allele on the gene it is named after, finds where it
differs from the reference genome, and looks up every such base in
1000 Genomes, gnomAD, dbSNP and four further datasets. Each allele gets a
verdict (supported, inconclusive or needs_confirmation) with the reason
and the numbers behind it.";

const START: &str = "\
Start with:
  igpop variants --alleles my_alleles.fasta -o results/my_run

Then read results/my_run.report.md. `igpop variants --help` explains every option.";

const EXAMPLES: &str = "\
Examples:
  Human IGH alleles, everything by default (data are read from the internet,
  about 150 MB the first time; later runs use the cache):
      igpop variants --alleles ighv.fasta -o results/ighv

  Ask for stronger evidence before an allele counts as supported:
      igpop variants --alleles ighv.fasta --supported-score 10 -o strict

  Say yourself which alleles are trusted, and decide two alleles by name:
      igpop variants --alleles ighv.fasta --trusted database.txt \\
          --include keep.txt --exclude drop.txt -o curated

  Another locus: the built-in list is chosen by the gene names (here TRB);
  or give your own list, or let igpop find the genes by sequence:
      igpop variants --alleles trbv.fasta -o trbv
      igpop variants --alleles trbv.fasta --coords trb.tsv -o trbv
      igpop variants --alleles trbv.fasta --coords search -o trbv

  The built-in list of a locus, to look at or to edit:
      igpop genes TRB > trb.tsv

  A small set (D or J genes) scored with the curve of a larger run:
      igpop variants --alleles ighj.fasta --calibration results/ighv.score_model.tsv -o ighj

What is written (<prefix> is the value of --out):
  <prefix>.report.md       read this first: the result in words
  <prefix>.final.tsv       the final table: alleles that passed
  <prefix>.final.fasta     their sequences
  <prefix>.alleles.tsv     every allele with its verdict and reason
  <prefix>.variants.tsv    every difference with its support and score
  <prefix>.positions.tsv   every base an allele was judged by
  and the population counts, alignments and score curve behind them.

Documentation: https://mashu.github.io/igpop/   Web app: https://mashu.github.io/igpop/app/";

#[derive(Parser)]
#[command(version, about = ABOUT, after_help = START, arg_required_else_help = true)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Judge the alleles of a FASTA file against population data.
    #[command(arg_required_else_help = true, after_help = EXAMPLES, after_long_help = EXAMPLES)]
    Variants(Box<Args>),
    /// Print the built-in gene list of one or more loci.
    ///
    /// IGH is the curated human table igpop has always used; IGK, IGL,
    /// TRA/TRD (TRA or TRD), TRB and TRG come from GENCODE (release 50 on
    /// GRCh38, 19 on GRCh37). Both builds are printed.
    #[command(arg_required_else_help = true)]
    Genes {
        /// IGH, IGK, IGL, TRA, TRD, TRB or TRG; `all` for every locus.
        #[arg(value_name = "LOCUS", required = true)]
        loci: Vec<String>,
    },
}

/// What `--coords` names: a file, a built-in locus list, or a search.
enum Coords {
    File(PathBuf),
    Preset(Vec<&'static str>),
    Search,
}

/// A locus as the user may write it.
fn locus_named(name: &str) -> Option<&'static str> {
    match name.to_ascii_uppercase().as_str() {
        "TRA" | "TRD" | "TRA/TRD" | "TRAD" => Some("TRA/TRD"),
        other => igpop::catalogue::LOCUS_NAMES.iter().copied().find(|l| *l == other),
    }
}

fn coords_of(given: &str) -> Result<Coords> {
    if Path::new(given).exists() {
        return Ok(Coords::File(PathBuf::from(given)));
    }
    if given.eq_ignore_ascii_case("search") {
        return Ok(Coords::Search);
    }
    let names: Vec<&str> = given.split([',', '+']).map(str::trim).filter(|n| !n.is_empty()).collect();
    let loci: Option<Vec<&'static str>> = names.iter().map(|n| locus_named(n)).collect();
    match loci {
        Some(loci) if !loci.is_empty() => Ok(Coords::Preset(loci)),
        _ => anyhow::bail!(
            "--coords {given}: there is no such file, and it is not a built-in list (IGH, IGK, IGL, TRA, TRD, TRB, TRG) or `search`"
        ),
    }
}

const INPUT: &str = "Input";
const OUTPUT: &str = "Output";
const TRUSTED: &str = "Trusted alleles and candidates";
const LIMITS: &str = "Limits of the verdict";
const FINAL: &str = "Final table";
const DATA: &str = "Population data (by default read from the internet)";
const HAPLOTYPES: &str = "Haplotype check";
const PLACEMENT: &str = "Placing alleles on their genes";
const CACHE: &str = "Cache";

/// A share between 0 and 1.
fn share(text: &str) -> Result<f64, String> {
    match text.parse::<f64>() {
        Ok(value) if value > 0.0 && value < 1.0 => Ok(value),
        _ => Err("give a number between 0 and 1, such as 0.01 for 1%".to_string()),
    }
}

/// A score: any number above 0.
fn score(text: &str) -> Result<f64, String> {
    match text.parse::<f64>() {
        Ok(value) if value > 0.0 && value.is_finite() => Ok(value),
        _ => Err("give a number above 0; a score of 1 means the data point neither way".to_string()),
    }
}

#[derive(Parser)]
struct Args {
    /// Your alleles, as a FASTA file. Required.
    ///
    /// Each sequence must be named after its gene: the gene is the text
    /// before `*`, as in IGHV1-69*01 or IGHV1-69*01_S1234.
    #[arg(long, value_name = "FASTA", help_heading = INPUT)]
    alleles: PathBuf,
    /// Positions of the genes: a file, a built-in list, or `search`.
    ///
    /// A file is a tab-separated table with the columns gene, build, contig,
    /// start, end, strand. A built-in list is named by its locus: IGH (the
    /// curated human table), IGK, IGL, TRA, TRD, TRB or TRG (GENCODE), or
    /// several joined by commas. `search` finds every gene by its sequence
    /// in the receptor locus its name points to, and writes what it found
    /// to <PREFIX>.gene_search.tsv and <PREFIX>.found_genes.tsv; genes it
    /// cannot place by itself are listed there for you to choose. Default:
    /// the built-in lists of the loci your gene names point to.
    #[arg(long, value_name = "TSV|LOCUS|search", help_heading = INPUT)]
    coords: Option<String>,
    /// Reference genome: 38 (GRCh38, hg38) or 37 (GRCh37, hg19).
    ///
    /// Genes that this genome lacks are judged on the other one, with its
    /// own data, unless --single-build is given.
    #[arg(long, value_name = "BUILD", default_value = "38", help_heading = INPUT)]
    build: String,
    /// Alleles that belong to a gene other than the one in their name.
    ///
    /// A tab-separated table: allele (or gene), then the gene to place it
    /// on, e.g. `IGHV4-4*01<TAB>IGHV4-4B`. Lines starting with `#` are
    /// skipped. Default with the built-in positions: the built-in table.
    #[arg(long, value_name = "TSV", help_heading = INPUT)]
    gene_aliases: Option<PathBuf>,

    /// Where to write: every file is named <PREFIX>.<something>.
    ///
    /// May contain a folder, as in `results/ighv`; the folder is made if
    /// it does not exist.
    #[arg(long, short, value_name = "PREFIX", default_value = "igpop", help_heading = OUTPUT)]
    out: String,
    /// Also write <PREFIX>.score_points.tsv, the points behind the score curve.
    ///
    /// Every single-base change the score of this run was calibrated on,
    /// with its kind, weight and support, so that the fit can be repeated
    /// and examined.
    #[arg(long, help_heading = OUTPUT)]
    score_points: bool,

    /// Alleles with this text in their name are candidates; all others are trusted.
    ///
    /// Trusted alleles show what real variation looks like and calibrate
    /// the score; candidates are the alleles in question. Both are judged.
    #[arg(long, value_name = "TEXT", default_value = "_S", help_heading = TRUSTED)]
    candidate_marker: String,
    /// Names of the trusted alleles, one per line. Replaces --candidate-marker.
    #[arg(long, value_name = "FILE", help_heading = TRUSTED)]
    trusted: Option<PathBuf>,
    /// Score curve of an earlier run (its <PREFIX>.score_model.tsv).
    ///
    /// Default: the curve is fitted to this run. A run with fewer than 30
    /// trusted single-base variants (D and J genes, small sets) uses the
    /// built-in human IGHV curve.
    #[arg(long, value_name = "TSV", help_heading = TRUSTED)]
    calibration: Option<PathBuf>,

    /// A base is `supported` from this score.
    ///
    /// The score says how many times more typical the population support
    /// of a base is of real variants than of arbitrary changes. 2 asks
    /// that the data point clearly one way; 10 asks for strong evidence.
    #[arg(long, value_name = "SCORE", default_value_t = 2.0, value_parser = score, help_heading = LIMITS)]
    supported_score: f64,
    /// A base `needs_confirmation` at or below this score.
    ///
    /// Between the two limits a base is `inconclusive`. An allele takes
    /// the verdict of its weakest base.
    #[arg(long, value_name = "SCORE", default_value_t = 0.1, value_parser = score, help_heading = LIMITS)]
    confirm_score: f64,
    /// A base is `common`, and supported whatever its score, from this frequency.
    ///
    /// The frequency must be demonstrated in at least one population,
    /// after correction for the number of populations looked at.
    #[arg(long, value_name = "SHARE", default_value_t = 0.01, value_parser = share, help_heading = LIMITS)]
    common: f64,
    /// How rarely chance may match an allele found on phased chromosomes.
    ///
    /// An allele with two or more differences, one of its bases too rare to
    /// pass by frequency and all others passing, is `supported` if its exact
    /// sequence is on phased chromosomes of at least two people and fewer
    /// than this share of arbitrary single-base changes of real chromosomes
    /// are found as often. With one difference the phase never decides.
    #[arg(long, value_name = "SHARE", default_value_t = 0.05, value_parser = share, help_heading = LIMITS)]
    coincidence: f64,

    /// Names of alleles to put into the final table whatever their verdict.
    ///
    /// One name per line. Without this, the final table holds the alleles
    /// that are `supported` or identical to the reference.
    #[arg(long, value_name = "FILE", help_heading = FINAL)]
    include: Option<PathBuf>,
    /// Names of alleles to leave out of the final table whatever their verdict.
    #[arg(long, value_name = "FILE", help_heading = FINAL)]
    exclude: Option<PathBuf>,

    /// Read no population data: place the alleles and list their differences only.
    #[arg(long, help_heading = DATA)]
    no_frequencies: bool,
    /// Do not read gnomAD.
    #[arg(long, help_heading = DATA)]
    no_gnomad: bool,
    /// Do not read dbSNP (no rsIDs, no relayed studies).
    #[arg(long, help_heading = DATA)]
    no_dbsnp: bool,
    /// Studies relayed by dbSNP to leave out, separated by commas.
    ///
    /// SGDP_PRJ often rests on one or two genomes per site. A study that
    /// repeats a dataset read directly (1000 Genomes, gnomAD genomes) is
    /// left out automatically.
    #[arg(long, value_name = "NAMES", default_value = "SGDP_PRJ", help_heading = DATA)]
    dbsnp_exclude: String,
    /// Your own copy of the reference genome (FASTA with .fai; .gzi if bgzipped).
    ///
    /// A path or URL. Default: the 1000 Genomes reference for --build.
    #[arg(long, value_name = "PATH|URL", help_heading = DATA)]
    reference: Option<String>,
    /// Your own copy of the 1000 Genomes high-coverage sites (VCF, bgzip + .tbi).
    ///
    /// A path or URL; `{contig}` is replaced by the name of the contig.
    #[arg(long, value_name = "PATH|URL", help_heading = DATA)]
    vcf: Option<String>,
    /// Your own copy of the gnomAD genomes sites (VCF, bgzip + .tbi).
    ///
    /// A path or URL; `{contig}` is replaced by the name of the contig.
    /// Default for GRCh38: gnomAD v4.1 genomes.
    #[arg(long, value_name = "PATH|URL", help_heading = DATA)]
    gnomad: Option<String>,
    /// Your own copy of dbSNP (VCF, bgzip + .tbi).
    ///
    /// Default: the latest release for --build.
    #[arg(long, value_name = "PATH|URL", help_heading = DATA)]
    dbsnp: Option<String>,
    /// For evaluation only: leave out ALFA, GenomeAsia, ToMMo and WBBC.
    #[arg(long, hide = true)]
    no_more_datasets: bool,

    /// Skip the haplotype check.
    ///
    /// The check asks whether the whole sequence of an allele is found on
    /// phased chromosomes of the 1000 Genomes Project.
    #[arg(long, help_heading = HAPLOTYPES)]
    no_haplotypes: bool,
    /// Your own copy of the phased 1000 Genomes panel (VCF with genotypes, bgzip + .tbi).
    ///
    /// A path or URL; `{contig}` is replaced by the name of the contig.
    #[arg(long, value_name = "PATH|URL", help_heading = HAPLOTYPES)]
    phased_vcf: Option<String>,
    /// Sample table of the phased panel. Default: that of the 1000 Genomes Project.
    ///
    /// Columns: family, sample, father, mother, sex, population,
    /// superpopulation.
    #[arg(long, value_name = "PATH|URL", help_heading = HAPLOTYPES)]
    pedigree: Option<String>,

    /// An allele less identical to its gene than this gets no differences called.
    #[arg(long, value_name = "SHARE", default_value_t = 0.9, value_parser = share, help_heading = PLACEMENT)]
    min_identity: f64,
    /// Place an allele whose gene has no position: where its gene clearly
    /// lies in its locus, found by sequence; else on the gene of the list
    /// its sequence fits best, unless nothing comes within 5% of it.
    #[arg(long, help_heading = PLACEMENT)]
    place_unknown: bool,
    /// Place an allele that fits another gene better on that gene.
    ///
    /// Every allele is compared with every gene. Without this option an
    /// allele that fits another gene better than the gene of its name is
    /// only marked (`ambiguous_locus`) and compared on both genes in
    /// <PREFIX>.other_genes.tsv; with it, the allele is judged on the gene
    /// it fits better, together with the alleles of that gene. An allele
    /// that could not be placed at all (too different from the gene of its
    /// name, or of a gene the list does not have) is placed on the gene it
    /// fits best, if it is not too different from that gene as well.
    #[arg(long, help_heading = PLACEMENT)]
    remap: bool,
    /// Do not judge genes that --build lacks on the other genome.
    #[arg(long, help_heading = PLACEMENT)]
    single_build: bool,
    /// Do not compare each allele with every other gene.
    ///
    /// The comparison marks alleles that fit another gene at least as
    /// well as their own (`ambiguous_locus`).
    #[arg(long, help_heading = PLACEMENT)]
    no_paralog_check: bool,
    /// Reference bases read on each side of a gene.
    #[arg(long, value_name = "BASES", default_value_t = 100, help_heading = PLACEMENT)]
    flank: u64,

    /// Folder where downloaded regions are kept for later runs.
    #[arg(long, value_name = "FOLDER", default_value = ".igpop_cache", help_heading = CACHE)]
    cache_dir: PathBuf,
    /// Neither read nor write the cache.
    #[arg(long, help_heading = CACHE)]
    no_cache: bool,
}

fn read(path: &Path) -> Result<Text> {
    Ok(Text {
        name: path.display().to_string(),
        content: std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?,
    })
}

impl Args {
    fn config(&self) -> Result<Config> {
        let optional = |path: &Option<PathBuf>| path.as_deref().map(read).transpose();
        let choice = |given: &Option<String>, off: bool| match given {
            _ if off || self.no_frequencies => Choice::Off,
            Some(spec) => Choice::Custom(spec.clone()),
            None => Choice::Default,
        };
        let mut config = Config::new(read(&self.alleles)?);
        config.coords = match self.coords.as_deref().map(coords_of).transpose()? {
            Some(Coords::File(path)) => Some(read(&path)?),
            Some(Coords::Preset(loci)) => Some(Text {
                name: format!("built-in list {}", loci.join(", ")),
                content: loci
                    .iter()
                    .map(|l| igpop::catalogue::preset(l))
                    .collect::<Vec<_>>()
                    .join("")
                    .replace("\ngene\tbuild\tcontig\tstart\tend\tstrand\n", "\n"),
            }),
            Some(Coords::Search) | None => None,
        };
        config.build = self.build.clone();
        config.other_builds = !self.single_build;
        config.place_unknown = self.place_unknown;
        config.aliases = optional(&self.gene_aliases)?;
        config.trusted = optional(&self.trusted)?.map(|t| t.content);
        config.candidate_marker = self.candidate_marker.clone();
        config.calibration = optional(&self.calibration)?;
        config.limits.common = self.common;
        config.limits.supported = self.supported_score;
        config.limits.confirm = self.confirm_score;
        config.limits.coincidence = self.coincidence;
        config.include = optional(&self.include)?;
        config.exclude = optional(&self.exclude)?;
        config.reference = self.reference.clone();
        config.kgp = choice(&self.vcf, false);
        config.gnomad = choice(&self.gnomad, self.no_gnomad);
        config.dbsnp = choice(&self.dbsnp, self.no_dbsnp);
        config.more_datasets = !self.no_more_datasets && !self.no_frequencies;
        config.phased = choice(&self.phased_vcf, self.no_haplotypes);
        config.pedigree = self.pedigree.clone();
        config.dbsnp_exclude = self
            .dbsnp_exclude
            .split(',')
            .map(|x| x.trim().to_string())
            .filter(|x| !x.is_empty())
            .collect();
        config.cache_dir = (!self.no_cache).then(|| self.cache_dir.clone());
        config.flank = self.flank;
        config.min_identity = self.min_identity;
        config.paralog_check = !self.no_paralog_check;
        config.score_points = self.score_points;
        config.remap = self.remap;
        config.prefix = self.out.clone();
        Ok(config)
    }
}

fn main() -> Result<()> {
    let args = match Cli::parse().command {
        Command::Variants(args) => args,
        Command::Genes { loci } => {
            let mut wanted: Vec<&'static str> = Vec::new();
            for name in &loci {
                if name.eq_ignore_ascii_case("all") {
                    wanted.extend(igpop::catalogue::LOCUS_NAMES);
                } else {
                    wanted.push(
                        locus_named(name).with_context(|| format!("{name}: not a locus (IGH, IGK, IGL, TRA, TRD, TRB, TRG or all)"))?,
                    );
                }
            }
            wanted.dedup();
            for (k, locus) in wanted.iter().enumerate() {
                let list = igpop::catalogue::preset(locus);
                print!(
                    "{}",
                    if k == 0 {
                        list.as_str()
                    } else {
                        list.split_once('\n').map_or("", |(_, rows)| rows)
                    }
                );
            }
            return Ok(());
        }
    };
    if let Some(folder) = Path::new(&args.out).parent().filter(|folder| !folder.as_os_str().is_empty()) {
        std::fs::create_dir_all(folder).with_context(|| format!("making the folder {}", folder.display()))?;
    }
    let mut config = args.config()?;
    if matches!(args.coords.as_deref().map(coords_of).transpose()?, Some(Coords::Search)) {
        let located = igpop::search::locate(&config)?;
        for (name, content) in [("gene_search.tsv", located.table()), ("found_genes.tsv", located.editable())] {
            let path = format!("{}.{name}", args.out);
            std::fs::write(&path, content).with_context(|| format!("writing {path}"))?;
        }
        let open = located.found.iter().filter(|f| f.outcome != igpop::search::Outcome::Placed).count();
        if open > 0 {
            eprintln!(
                "{open} of {} genes could not be placed by sequence alone; they are judged only once you choose \
                 their places in {}.found_genes.tsv and run again with --coords {}.found_genes.tsv",
                located.found.len(),
                args.out,
                args.out
            );
        }
        if open == located.found.len() {
            anyhow::bail!("no gene could be placed by sequence alone; see {}.gene_search.tsv", args.out);
        }
        config.coords = Some(Text {
            name: format!("{}.found_genes.tsv (genes found by sequence)", args.out),
            content: located.gene_list(),
        });
    }
    let output = igpop::run(&config)?;
    for (name, content) in &output.files {
        let path = format!("{}.{name}", args.out);
        std::fs::write(&path, content).with_context(|| format!("writing {path}"))?;
    }
    for line in &output.summary {
        eprintln!("{line}");
    }
    for warning in &output.warnings {
        eprintln!("warning: {}", warning.replace('`', ""));
    }
    eprintln!("read {}.report.md first", args.out);
    Ok(())
}
