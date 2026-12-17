# Usage and options

```bash
igpop variants --alleles alleles.fasta -o results/ighv
```

With no further options igpop uses the shipped human IGH coordinates and
gene aliases, genome build GRCh38, and the default remote datasets. See
[Quick start](quickstart.md).

Run `igpop variants` without anything else, or with `-h`, for the
options in one screen; `--help` explains each of them in full and ends
with examples.

A run writes these files, described in [Output files](outputs.md). The
folder of the prefix is made if it does not exist.

```
results/ighv.report.md               read this first: results and checks in words
results/ighv.final.tsv               the final table: alleles that passed
results/ighv.final.fasta             their sequences
results/ighv.alleles.tsv             every allele: verdict, why it failed, haplotype check
results/ighv.variants.tsv            one row per difference of an allele, all evidence
results/ighv.positions.tsv           every base an allele was judged by
results/ighv.alignments.txt          alignments to read by eye, one block per gene
results/ighv.alignments.tsv          where each allele was placed
results/ighv.other_genes.tsv         alleles that fit another gene, or could not be placed, on the gene they fit
results/ighv.other_genes.txt         the same alleles under the references of both genes (only if there are any)
results/ighv.score_model.tsv         the curve behind the score
results/ighv.score_levels.tsv        the two groups counted per level of support
results/ighv.haplotype_calibration.tsv  what a found haplotype is worth
results/ighv.populations.tsv         the evidence: copies and chromosomes per variant and group of people
results/ighv.site_quality.tsv        what each dataset says about the site of a variant
results/ighv.datasets.tsv            the groups of people consulted, and which were used
```

## Options

The headings are those of `igpop variants --help`.

### Input

| Option | Default | Meaning |
|---|---|---|
| `--alleles` | required | Your alleles, as a FASTA file. Each sequence is named after its gene: the gene is the text before `*`. |
| `--coords` | the built-in lists of the loci your gene names point to | Positions of the genes: a file, a built-in list by its locus (`IGH`, `IGK`, `IGL`, `TRA`, `TRD`, `TRB`, `TRG`; several with commas), or `search` to find the genes by sequence. See [Input files](inputs.md). |
| `--build` | `38` | Reference genome: `38`/`GRCh38`/`hg38` or `37`/`GRCh37`/`hg19`. Genes are placed on it if it has them. |
| `--gene-aliases` | built-in table (with the built-in positions) | `allele<TAB>gene` table for alleles that belong to a gene other than the one in their name. |

### Output

| Option | Default | Meaning |
|---|---|---|
| `-o`, `--out` | `igpop` | Prefix of every file written; may contain a folder. |
| `--score-points` | off | Also write `score_points.tsv`: every point the score curve was fitted to, with its weight. |

### Trusted alleles and candidates

| Option | Default | Meaning |
|---|---|---|
| `--candidate-marker` | `_S` | Alleles with this text in their name are candidates, all others are trusted. |
| `--trusted` | none | File of trusted allele names, one per line; replaces the marker rule. |
| `--calibration` | automatic | Use the `score_model.tsv` of an earlier run. See [Automatic calibration](calibration.md). |

### Limits of the verdict

| Option | Default | Meaning |
|---|---|---|
| `--supported-score` | `2` | A base with at least this score is `supported`. |
| `--confirm-score` | `0.1` | A base with at most this score is `needs_confirmation`. |
| `--common` | `0.01` | Frequency a base must demonstrably reach in some population to be `common`, and supported whatever its score. |
| `--coincidence` | `0.05` | An allele with two or more differences and one base too rare to pass is `supported` if its exact sequence is on chromosomes of two or more people and fewer than this share of arbitrary changes are found as often. |

### Final table

`final.tsv` and `final.fasta` hold the alleles that are `supported` or
identical to the reference. Two lists of names, one per line, decide
single alleles by hand, as the ticks of the web app do.

| Option | Default | Meaning |
|---|---|---|
| `--include` | none | Alleles to put into the final table whatever their verdict. |
| `--exclude` | none | Alleles to leave out of it whatever their verdict. |

### Population data

| Option | Default | Meaning |
|---|---|---|
| `--no-frequencies` | off | Read no population data at all: alignments and differences only. |
| `--no-gnomad` | off | Do not read gnomAD. |
| `--no-dbsnp` | off | Do not read dbSNP: no rsIDs, no COMMON flag, no relayed frequencies. |
| `--dbsnp-exclude` | `SGDP_PRJ` | Studies relayed by dbSNP, separated by commas, to leave out of the evidence. |
| `--reference` | 1000 Genomes FASTA for the build | Path or URL of a FASTA with `.fai` (and `.gzi` if bgzipped). |
| `--vcf` | 1000 Genomes 30x annotated calls (GRCh38) | Site-level VCF with the `*_unrel` INFO fields; `{contig}` is replaced by the contig name. |
| `--gnomad` | gnomAD v4.1 genomes (GRCh38) | gnomAD sites VCF; `{contig}` as above. |
| `--dbsnp` | latest dbSNP for the build | dbSNP VCF: rsIDs, COMMON flag and relayed frequencies. |

### Haplotype check

| Option | Default | Meaning |
|---|---|---|
| `--no-haplotypes` | off | Skip the [haplotype check](haplotypes.md). |
| `--phased-vcf` | 1000 Genomes 30x phased panel (GRCh38) | Phased VCF with genotypes; `{contig}` as above. |
| `--pedigree` | 1000 Genomes sample table | Family, sample, father, mother, sex, population, superpopulation. |

### Placing alleles on their genes

| Option | Default | Meaning |
|---|---|---|
| `--min-identity` | `0.9` | An allele less identical to its gene than this is reported but gets no differences called. |
| `--place-unknown` | off | Place an allele whose gene has no position: where its gene clearly lies in its locus (found by sequence), or else on the gene of the list its sequence fits best, unless nothing in the locus comes within 5% of it. With a note; without this option such an allele is `not_placed`. |
| `--remap` | off | Place an allele that fits another gene better than the gene of its name on that gene, and judge it there with the alleles of that gene. This includes an allele that is too different from the gene of its name, or whose gene is not in the list, if it fits another gene well enough (`--min-identity`). Without the option such alleles are only marked and shown on the gene they fit in `other_genes.tsv`. |
| `--single-build` | off | Do not judge genes that are missing from `--build` on another build; they are `not_placed`. |
| `--no-paralog-check` | off | Do not compare each allele with every other gene (faster). |
| `--flank` | `100` | Reference bases read on each side of a gene. |

### Cache

| Option | Default | Meaning |
|---|---|---|
| `--cache-dir` | `.igpop_cache` | Folder where downloaded regions are kept. |
| `--no-cache` | off | Neither read nor write the cache. |

## Downloads and the cache

The log ends with the amount downloaded, for example
`downloaded 63.53 MB in 163 requests`. Fetched VCF regions are stored in
`--cache-dir`, so a second run with the same loci downloads only the
reference window. Delete the directory to force a fresh download, for
example after a dataset release changes.

Set `IGPOP_TRACE=1` to print every request, its size and duration, and any
retry. Requests that fail with HTTP 429, 5xx or a dropped connection are
retried up to five times with exponential backoff, and at most three
connections are open at once.

## More than one build

A gene that has coordinates only on another build is judged on that build,
in the same run (see
[Datasets](datasets.md#genes-that-the-reference-genome-lacks)). Files
given with `--reference`, `--vcf`, `--gnomad`, `--dbsnp` and `--phased-vcf`
belong to `--build`; the other build uses its defaults. `--no-gnomad`,
`--no-dbsnp` and `--no-haplotypes` apply to both. `--single-build` keeps
the run to `--build`.

## `igpop genes`

Prints the built-in gene list of one or more loci, both builds, as a gene
list you can edit and give back with `--coords`:

```bash
igpop genes TRB > trb.tsv
igpop genes IGK IGL > light_chains.tsv
igpop genes all > every_locus.tsv
```

IGH is the curated human table; IGK, IGL, TRA/TRD (`TRA` or `TRD`), TRB and
TRG come from GENCODE ([Input files](inputs.md)).
