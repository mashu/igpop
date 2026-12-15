# igpop

[![CI](https://github.com/mashu/igpop/actions/workflows/ci.yml/badge.svg)](https://github.com/mashu/igpop/actions/workflows/ci.yml)
[![Docs](https://img.shields.io/badge/docs-mashu.github.io%2Figpop-blue)](https://mashu.github.io/igpop/)
[![Web app](https://img.shields.io/badge/web%20app-run%20in%20the%20browser-0b6e69)](https://mashu.github.io/igpop/app/)
[![Release](https://img.shields.io/github/v/release/mashu/igpop?include_prereleases&sort=semver)](https://github.com/mashu/igpop/releases)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

Are the nucleotide differences that define a germline allele seen in human
populations, and how often?

igpop aligns each allele (human IGH, IGK, IGL, TRA/TRD, TRB and TRG out of
the box, from built-in gene lists or found by sequence; any locus with your
own coordinates) to the locus of its gene, calls its differences from the
reference genome, and judges each against 1000 Genomes 30x, gnomAD, the
datasets relayed by dbSNP, and further populations (ALFA, GenomeAsia,
Japanese ToMMo, Chinese WBBC). The alleles of a gene are judged together:
every allele is judged at every position where one of them differs, by the
reference base where it does not differ itself. Every allele gets a verdict in words, the reasons
when it does not pass, and a check whether its whole combination of variants
occurs on one chromosome in phased genomes. Only the regions needed are
downloaded.

## Quick start (human IGH)

No installation: the web app (badge above) runs the analysis in the browser.
For large sets and scripted runs, install the program:

1. Install Rust with [rustup](https://rustup.rs/) (Linux and macOS; on
   Windows run the installer from that page):

   ```bash
   curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
   ```

2. Install igpop (open a new terminal first, so that `cargo` is found):

   ```bash
   cargo install --git https://github.com/mashu/igpop
   ```

3. Run it on your alleles:

   ```bash
   igpop variants --alleles alleles.fasta -o run
   ```

4. Open `run.report.md`.

Nothing else is needed for IGH: gene coordinates (GRCh38) are built in and
population data are read over the internet.

### Allele names

FASTA headers must follow the usual `GENE*ALLELE` convention, for example
`IGHV1-69*01`, `IGHD3-10*01`, `IGHJ4*02`. The text before `*` is the gene and
decides where the sequence is aligned. Names containing `_S` (as in
`IGHV1-69*01_S1234`) are treated as novel candidates to be judged; all others
are treated as trusted alleles that calibrate the score.
