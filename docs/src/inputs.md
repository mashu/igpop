# Input files

## Alleles (`--alleles`)

A FASTA file. The record name up to the first whitespace is the allele name,
and the text before `*` is the gene: `IGHV1-69*01` belongs to gene
`IGHV1-69`. Sequences may be on either strand, may be partial, and may
contain IMGT gap dots (removed) and `N` (never reported as a variant).

## Coordinates (`--coords`)

Where each gene lies. There are three ways to say it:

- **The built-in lists** (the default). igpop takes the list of every
  locus your gene names point to, by their first three letters: IGH, IGK,
  IGL, TRA and TRD (one locus, TRA/TRD), TRB, TRG. For IGH this is the
  curated table `data/coordinates.tsv` with the aliases in
  `data/gene_aliases.tsv`, as always; for the other loci it is GENCODE
  (below). A list can also be named: `--coords TRB`, or several,
  `--coords IGK,IGL`. `igpop genes TRB` prints it, to look at or to edit.
- **Your own table**, the format below: `--coords my_genes.tsv`.
- **A search by sequence**: `--coords search`. Each gene is looked for in
  the locus its name points to (see below).

A gene name written with or without `/` is the same gene: the IMGT names
`TRAV14/DV4` and `IGHV1/OR15-1` match the HGNC names `TRAV14DV4` and
`IGHV1OR15-1`, in a list or in your file.

### The table

A tab-separated table that says where each gene lies, six columns; lines
starting with `#` and a header line starting with `gene` are ignored.
Further columns are ignored too.

| Column | Meaning |
|---|---|
| gene | Gene name, matching the allele names. |
| build | `GRCh38`, `GRCh37` (or `38`, `hg38`, `37`, `hg19`). |
| contig | Chromosome, with or without `chr`. |
| start, end | 1-based inclusive coordinates of the gene. |
| strand | `+`, `-`, or `.` to let igpop choose: both orientations are aligned and the better-scoring one is used. |

A table may hold rows for several builds. A run uses the rows of `--build`,
and for a gene without such a row the row of another build.

Several genes may share exactly the same interval (for example `IGHV3-23`
and `IGHV3-23D`). igpop treats them as one locus and says so in the
`shares_locus_with` column.

### Files shipped in `data/`

| File | Content |
|---|---|
| `coordinates.tsv` | Human IGH loci: 123 on GRCh38 (110 lifted from the IgSNPer GRCh37 coordinates, 12 native, IGHV4-38-2 on an unplaced scaffold) and 5 rows on GRCh37, used for the genes GRCh38 lacks. |
| `lift_report.tsv` | Evidence for every lift (see below). |
| `gene_aliases.tsv` | IGHV4-4 allele-to-locus assignments from IgSNPer. |
| `genes_gencode.tsv` | Every IG and TR gene of GENCODE on the chromosomes of GRCh38 (release 50) and GRCh37 (release 19): the six columns of a gene list, then `locus`, `kind` (V, D, J, C) and `orphon` (`yes` for a copy outside its locus). The built-in lists of IGK, IGL, TRA/TRD, TRB and TRG are its rows without orphons; an orphon is added when your file names it. |
| `loci.tsv` | The span of each receptor locus on each build, from its first to its last GENCODE gene with 20 kb on each side: where the search looks. |
| `chromosomes.tsv` | Length and centromere of each chromosome, for the picture of the genome in the web app. |
| `genes_added.tsv` | Genes GENCODE leaves out, in the same columns and one more saying where each position comes from: TRGV5P, TRGV6 and TRGV7, on both builds, each checked by sequence. They are part of the built-in TRG list. |
| `make_presets.py` | Makes `genes_gencode.tsv`, `loci.tsv` and `chromosomes.tsv` from the GENCODE tables at UCSC; the sources are named at its top. |

In the GENCODE lists a V gene is the exon that holds its V region (the
leader exon is left out); its first bases are the end of the leader, which
does no harm, because an allele is aligned end to end while the reference
may overhang on both sides. A constant gene has one row per exon, named
`TRBC1_ex1`, `TRBC1_ex2` and so on. GENCODE leaves out a few genes: the
pseudogenes TRGV5P, TRGV6 and TRGV7 are added from `genes_added.tsv`;
others, such as part of the TRB locus on GRCh37 (TRBD1, the TRBJ1 genes,
TRBC1 and some V genes), are not in the lists. The search finds such
genes, and you can add them to your own list.

### Finding genes by sequence

With `--coords search`, every gene is looked for in the receptor locus its
name points to (in all six loci for a name that points to none), on both
strands; the locus is read from the reference once. Long sequences are
found from the 12-base words they share with the locus, sequences of up to
64 bases (D and J genes, short exons) by comparing them with every
position, so no match of a short gene is missed. At each place the gene
takes the allele that fits it best, and the differences of that allele
(substituted, inserted and deleted bases) are the differences of the place.
Then, gene by gene:

| Outcome | When | What happens |
|---|---|---|
| `placed` | One place fits clearly best: no other place is within 2% of the gene's length (at least one difference) of it. | The gene goes there. |
| `choose` | Two to eight places are within that reach of the best: a duplicated gene such as IGHV1-69 and IGHV1-69D, or two copies that differ at a few bases. | You choose. |
| `ask` | A match as good as the best one is expected at least 0.05 times by chance in the searched sequence (short D genes), or more than eight places are within reach. | You give the place. |
| `not_found` | Nothing within a quarter of the gene's bases, or the closest place differs at more than 5% of them, more than alleles of one gene usually do: the gene is probably missing from this build. | You may give a place; the closest ones are listed. |

How many chance matches to expect is worked out for a random sequence: the
number of positions searched (both strands) times the chance that a
random stretch of the gene's length has at most the best match's number of
substitutions. For an 11-base D gene in the IGH locus about 0.6 exact
matches are expected, so its place cannot be told from its sequence; for a
17-base one about 0.0002.

The search writes two files: `<prefix>.gene_search.tsv`, one row per
gene with its outcome, the places within reach (with the GENCODE gene at
each, where there is one) and the reason; and `<prefix>.found_genes.tsv`,
a gene list of the placed genes, followed by the other genes and their
places as comment lines. Remove the `#` from the place you choose (or
write one) and run again with `--coords <prefix>.found_genes.tsv`. The
genes the search placed are judged in the same run; the others are
`not_placed` until you choose.

`lift_report.tsv` records how each GRCh37 locus was placed on GRCh38: the
gene with 1 kb of flank on each side was searched in the GRCh38 IGH region
by edit distance. A locus was moved only if the placement was unique and
the gene itself was at least 95% identical. Columns: `gene`, `source`
build, `GRCh37` and `GRCh38` intervals, number of `placements`,
`flank_identity`, `gene_edit_distance`, `gene_identity`, `decision`.

## Gene aliases (`--gene-aliases`)

`allele<TAB>gene`, one per line. Use it when alleles of one named gene
belong to different loci, as with `IGHV4-4*01` (locus `IGHV4-4B`) and
`IGHV4-4*07` (locus `IGHV4-4A`).

A line also covers every name that extends it with `*`, `_` or `.`:
`IGHV4-4*02` covers the candidate `IGHV4-4*02_S1234`, and a line with a
gene name (`IGHVX-1<TAB>IGHV1-18`) covers all alleles of that gene. The
longest matching line wins. An allele that no line covers belongs to the
gene named before its `*`; if that gene is not in the coordinates table
the allele is `not_placed`, unless `--place-unknown` is given. Then igpop
first looks for the gene in the locus its name points to (as `--coords
search` does, below): where the gene clearly lies, the allele is placed
there under the name of its gene. Only an allele whose gene cannot be
placed that way (several places fit, or the gene is too short to tell) goes
to the gene of the table its sequence fits best; and if no place in the
locus comes within 5% of the gene, the allele stays `not_placed`, since
the closest gene of the table is then another gene. The notes say which of
these happened. A line with the gene `?` asks the same for the names it
covers.
