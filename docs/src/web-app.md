# The web app

<https://mashu.github.io/igpop/app/> runs igpop in the browser. Drop a FASTA
of human IGH alleles on the page; nothing has to be installed.

## What it does

The same program as the command line, compiled to WebAssembly. It runs
inside your browser tab:

- **Your sequences stay on your computer.** Nothing is uploaded. The page
  only downloads public data: the regions of the reference genome, of 1000
  Genomes and of dbSNP that cover your genes.
- **The same result files.** The *Files* tab offers exactly the tables and
  the report the command line writes ([Output files](outputs.md)).

## How results are shown

| Part of the page | Shows |
|---|---|
| Tiles | Number of alleles per verdict. Click one to filter the list. |
| Alleles, gene by gene | One table per gene. A row is an allele: the tick for the final table, its name, verdict and weakest score, then the base it has at every variable position of the gene, each in the colour of its verdict, then the main reason it did not pass or how it passed. Search and filters above. |
| An opened allele | Select a row to open it under its bases. Every difference from the reference with its verdict, score and a frequency line: one mark per population, placed by the share of chromosomes that carry the base, from one in a million to all, with the 1% line. The `?` beside a column title explains the column. A difference at a position where the 1000 Genomes genotypes are less dependable carries the label "less reliable position"; pointing at it says which check failed. Below: the haplotype check as bars per superpopulation, and the alignment of the gene. In the alignment, pointing at a column highlights it and shows the position, the reference base, the base of the allele and, for a difference, its rsID, verdict and frequency. With the keyboard, the arrow keys jump between the differences of the allele. |
| Score and checks | The score curve with the fit behind it, point by point; the haplotype calibration; and how the trusted alleles fared. |
| Final table | Above the genes: how many alleles are in the final table, buttons that include or exclude the alleles shown, and its downloads. Every row has a tick. |
| Report | The run in the order to read it: what came out, which alleles to look at, and whether the result can be relied on. |
| Figures | Figures for a paper, drawn on white at a journal's width, saved as SVG or PNG with the numbers behind them. |
| Files | Your final table, and every file of the run. |

The page can also display results of the command-line program: drop the
`.alleles.tsv` and `.variants.tsv` files (and any of the others) on it.

## The final table

The final table holds the alleles you keep. An allele is in it when it is
`supported` or `matches_reference`, and out of it otherwise, until you
decide differently:

- **The tick before the name of an allele** puts it into the final table
  or takes it out. An allele that is left out is shown struck through.
- **Include / Exclude the alleles shown** do the same for every allele in
  the list as it stands. Filter the list first: by a verdict tile, by a
  bar of the chart of unsupported differences, by gene, by search or by
  the filters. With nothing filtered the buttons act on all alleles.
- **Back to the verdicts** forgets what was decided by hand.

What you decide by hand stays when you move the limit; everything else
follows the verdicts. The line above the list says how many alleles are in
the table, how many of those shown, and how many were decided by hand.
Under **More filters**, "Final table" lists only the included or only the
left-out alleles.

Three files can be downloaded from that line and from the Files tab:

| File | Holds |
|---|---|
| `<name>.alleles.included.tsv` | The included alleles, with every column of `alleles.tsv`. |
| `<name>.alleles.excluded.tsv` | The alleles that were left out, same columns. |
| `<name>.alleles.included.fasta` | The sequences of the included alleles, as they were given. Offered when the analysis was run on this page, not for result files dropped on it. |

`final.tsv` is still the table of the program: the alleles that pass by
their verdict alone.

## Analyses are kept in the browser

Every result on display is kept in the browser's private storage for this
site, on your computer: the tables of the run, the sequences it was given,
the limit, and the final table as you left it. Nothing is uploaded.

- **Your analyses** on the start page lists them, the one used last first,
  each with its verdicts as a bar. Opening one shows it as it was left,
  without running anything.
- **New analysis**, on a result, goes back to the start page. The result
  stays kept.
- **Delete** removes an analysis for good. The button asks once more
  before it does.

An analysis takes a few megabytes. Private windows keep nothing, and
clearing the site data of the browser removes the analyses with it. If the
browser has no such storage, the page works as before and keeps nothing.

## The Report tab

The Report tab is read from top to bottom:

1. **What came out.** One bar for the candidates and one for the trusted
   alleles, in the colours of the verdicts. A part of a bar leads to those
   alleles in the list.
2. **Alleles to look at.** The alleles that did not pass, by verdict, the
   candidates first. A name opens that allele with its evidence.
3. **Can the result be relied on?** One card per question: were the
   alleles placed on their genes, are all genes on the main build, were
   the population data read, where the scores come from, do the trusted
   alleles pass, were whole sequences found on single chromosomes. A card
   with "!" is worth a look, one with a tick is as it should be, and one
   with "i" is for information.
4. **The report as text.** The report of the program, to download or to
   read on the page. It is described in
   [The run report and its checks](report.md).

## Figures for print

The Figures tab draws the results as figures for a paper or a poster. Each
figure is drawn for print, whatever the colours of the page: on white, at
a journal's width in millimetres, with type in points and its legend
inside it. Its colours stay apart for readers with the common kinds of
colour blindness, and every colour is named in the legend.

| Figure | Shows |
|---|---|
| Verdicts by gene | One bar per gene, split by verdict, with the number of alleles at its end. Genes in chromosome order or by name, in one or more columns. |
| Differences per allele | The alleles by their number of differences from the reference genome: a bar per number, split by verdict, and under it the same columns gene by gene, with the number of alleles in each cell. Every difference, or single-base differences only; the last column can pool the long tail. |
| Unsupported differences per allele | The print version of the chart on the Alleles tab: alleles with at least one difference, by how many of their differences are not supported by themselves (0 to 4, and 5 or more), each bar split by the verdict of the alleles; under it the same columns gene by gene. |
| Alleles to look at | One row per allele that did not pass (or with any unsupported base), gene by gene or the worst first, all or the 20 or 40 worst: its weakest score with the limits of the verdict, a square for each difference coloured by its verdict (a framed square for a reference base that is not supported; a struck-through circle when every difference is supported but the exact sequence lies on no phased chromosome, which makes the allele inconclusive), whether its whole sequence lies on phased chromosomes, and the bases that are not supported, each with its change, rsID, what the population data show and its score. |
| Differences per gene, by category | The differences of each gene counted by verdict, or by what the population data show (shown to reach 1%, frequent, rare everywhere, seen once, never seen, no data): a column of bars for each category, each from its own baseline, so that a category reads from gene to gene. Each difference once, or once for every allele that has it. |
| Evidence and novelty | Each allele as a point: its number of differences from the reference genome across, its weakest score upright, the two limits of the verdict as dashed lines. A ring marks an allele supported by haplotype only. |
| Differences across the locus | Each difference once, at its place on the chromosome, by score; the genes as a track below. |
| Alleles and positions | The alleles of one gene against its variable positions: the allele's base where it differs, coloured by verdict, a dot for the reference base. Above: the regions of a V gene and the highest frequency any population shows for a difference there. Left: the tree of the alleles. Right: the weakest score of each allele. |
| Differences along the gene | Each difference of one gene at its base, on a stem from a score of 1, with the CDRs shaded; or the differences of all genes, each at its base counted in its own gene. |
| Differences in populations | The differences of one gene against every group of people of each dataset, or against the ancestries with their most frequent group, coloured by frequency on a log scale. |
| Alleles on phased chromosomes | The alleles whose whole sequence lies on phased chromosomes, with how often each continental group carries it. |
| The fit behind the score | The logistic regression the score comes from: every real variant and every possible change by support, the fitted curve and its 95% range, as a share or as the score. |

Beside the figure, choose the alleles (all, the candidates, the trusted
alleles, or those in the final table), the gene where the figure needs
one, the width (89, 120 or 183 mm), the size of the type, the title and a
panel letter. The figures follow the verdict limit and the final table as
they are set on the Alleles tab.

Under the figure:

- **Save as SVG**: every line and letter stays editable in Inkscape,
  Illustrator or Affinity, which also turn it into PDF or EPS.
- **PNG, 300 dpi** and **PNG, 600 dpi**: for journals that ask for
  pixels. The resolution is written into the file.
- **Numbers (TSV)**: the numbers behind the figure, to draw it again
  elsewhere.
- **A caption to start from**: what the figure shows, the number of
  alleles, the limits of the verdict and the datasets, to copy and edit.

## Colours of the page

The switch at the top right sets the page light, dark, or as the computer
is set (*Auto*). The choice is kept in the browser. Figures for print are
white in every case.

## While it runs

The page shows four steps. During the second, "Fetching population data",
each source has its own line: how many of its regions are ready, how many
were downloaded now and how many were already in this browser from an
earlier run. A source that is new to the browser (gnomAD after an update,
or the data of genes not analysed before) downloads in full while the
others are taken from the browser. "Steps so far" lists what has been
done.

## Data kept in the browser

Downloaded pieces of the population files are kept in the browser, so a
later run on the same genes needs little or no downloading. They belong
to the site, not to a version of the app: an update does not remove them.
The start page says how much is kept and offers to delete it.

Several tabs can use the kept data at once. One tab adds to them; a
second tab reads them, sees what the first one adds, and keeps its own
downloads only until it is closed (the page says so). Data are downloaded
again when the genes are different (neighbouring genes are fetched as one
region, so another set of genes gives other regions), when the kept data
are older than 180 days or larger than 1.5 GB, or when the browser's site
data are cleared.

## Differences from the command line

- **gnomAD comes from its copy at Amazon.** Browsers may only read from
  servers that permit it. gnomAD's server at Google does not, but the
  project's copy at Amazon holds the same files and does, so the web app
  reads it there and gives the same evidence as the command line. gnomAD
  is the largest download (about 60 MB for a full V set); it can be
  switched off under Options, in which case its overall frequencies still
  arrive through dbSNP but the ancestry groups do not, and a few alleles
  get a stricter verdict.
- **Slower the first time.** One processor core, and downloads limited
  to three at a time per data server (the servers refuse bursts). The
  downloads are most of the waiting. Later runs on the same genes use the
  stored data. D and J sets
  take well under a minute; a full V set downloads roughly 100 MB and takes
  several minutes.
- **Fewer options.** Genome build, candidate marker, haplotype check on or
  off. Own coordinates, trusted lists and the other options need the
  command line (`igpop variants --help` lists them under headings).
- **The final table.** The page decides it with ticks; the command line
  takes the same decisions as lists of names (`--include`, `--exclude`)
  and writes `final.tsv` and `final.fasta`.

## Downloaded data is kept in the browser

The pieces of the public data files that a run downloads are stored in the
browser (its private file storage for this site), so the next run on the
same genes downloads almost nothing, also after closing the browser. Only
public data is stored, never your sequences or results.

- The start page shows how much is stored, with a link to delete it.
- At each run the page asks every data file's server once whether the
  file has changed (its date). Pieces of a changed file are not reused,
  so a new dbSNP release is picked up by itself.
- The store starts afresh when it passes 1.5 GB or six months.
- A browser may still remove stored data when the disk runs short; the
  page asks it not to. Private windows keep nothing.
- With the page open in two tabs, only the first uses the store.

## Requirements

A current Chrome, Edge, Firefox or Safari, and a connection that reaches
`ftp.1000genomes.ebi.ac.uk` and `ftp.ncbi.nih.gov`.

## While it runs

The page shows four steps: placing the alleles on their genes, fetching
the population data (with a bar that counts the regions), reading
frequencies and haplotypes, and judging the alleles. "Show every step"
lists each file as it is read.

## Gene names are checked before the run

An allele is matched to a gene by the part of its name before `*`, and the
gene must be in the gene list, which says where each gene lies on the
reference genome. After you choose a file, and before anything is
downloaded, a short page says what the run will do (a line of four steps above it shows where you are: file, check, analysis, results): how many alleles and
gene names the file has, whether every name is matched to a gene, and one
bar that divides the alleles by the data that will judge them. The button
to start the run is right below. Details are in three tabs: **Data to be
read**, **Gene names** and **Gene list**. If a name is not matched, the
page says so in red and opens Gene names for you.

**Gene names** shows how the names of the file connect to the genes of the
list, one line per connection:

| Arrow | Meaning |
|---|---|
| solid, "same name" | The gene list has a gene of this name. These lines are folded away. |
| solid, "built-in rule" | The list knows these alleles under another gene name. What the databases call IGHV4-4 is two genes in the list: `IGHV4-4*01`, `*02`, `*03` and candidates named after them belong to `IGHV4-4B`, and `*07`, `*08`, `*09` to `IGHV4-4A`. |
| solid, "your match" | You said which gene these alleles belong to. |
| dashed, "by sequence" | The gene is looked for in its locus and the alleles go where it clearly lies; failing that, to the gene of the list their sequence fits best, unless that is too different (more than 5%). The results say which. |
| broken, "not matched" | No gene of the list has this name. Without a choice the alleles are reported as `not_placed`. |
| broken, "left out" | You took these alleles out of the analysis. |

Above the lines, counters say how many alleles are in each state, and the
run button repeats how many are still not matched.

Both sides can be changed. On the side of the file, the menu of a line
sets what to do with its alleles, and "edit names" opens the alleles one
by one: correct a name (your file is not changed; the corrected name is
used for this run) or decide for a single allele. On the side of the list,
the tab **Gene list** says where the genes lie (below).

## Where the genes lie

The tab **Gene list** starts with a switch between three ways to place the
genes; under it, the one chosen says what it holds and what you can do
with it. Every list can be saved as a tab-separated file, to keep, edit,
and load again under **Your own list** (or give to the command line with
`--coords`).

- **Built-in list**: the list of every locus your gene names point to,
  chosen by their first three letters (human IGH: the curated table; IGK,
  IGL, TRA/TRD, TRB, TRG: GENCODE). "Save this list" saves it; the list of
  any other locus can be saved too, with both builds.
- **Find by sequence**: each gene is looked for in its locus, in this
  browser; the locus is downloaded once (a few megabytes). A gene whose
  place is clear is placed. For the others a table lists the places that
  fit, with their differences and the GENCODE gene at each, and you
  choose one, or type another place (`chr7:142349151-142349664` and a
  strand). "Take the place GENCODE gives each name" chooses, for every gene
  still open, the place GENCODE names after it, where there is one; check
  these choices, since the reference can differ from the people your
  alleles come from. Until you choose, the alleles of an open gene are
  reported as not placed; the tab says how many genes wait. When and why a
  gene is left to you is explained in [Input files](inputs.md). "Save the
  found list" saves the genes with a place, and the genes still without
  one as comment lines with their places, the form the command line
  writes, so that the search need not be repeated.
- **Your own list**: load a tab-separated file, or change the list in use:
  remove a gene or add one (gene, build, contig, first and last base,
  strand). A change makes the list your own.

Below them a picture shows the chromosomes of the reference, to scale,
with the receptor loci as bands; a band in colour holds genes of your
file. A button per locus says how many genes of your file it holds; choose
one (or click its band) to see the locus underneath, to scale, with one
row per kind of gene (V, D, J, constant). Every gene of your file is a
mark at its place, coloured by where the place came from (the list, the
search, or your choice), with the places still to choose as open boxes;
the last row holds the other genes GENCODE knows there. Point at a mark
for its name and position.

The list itself, at the bottom, can be looked through, saved and edited.
Your own list and your matches are kept in this browser; a list found by
sequence belongs to its file and is dropped when you open another one.

## Where the evidence comes from

The tab **Data to be read** lists, before the run, the datasets of each
genome build: whether a dataset gives frequencies or whole sequences, and
how many people it holds, as a bar on one scale. A question mark beside
each name says who is in it. Genes that lie outside the chromosomes and
get no population data, and genes judged with the older data of GRCh37,
are named under the bar at the top of the page.

After the run, the tab **Data used** shows what each dataset had to say:
how many of the distinct differences of the run it has seen, for how many
it showed a frequency of 1% or more, how many alleles the phased panel
could look up completely and how many it found. The studies that dbSNP
passes on are listed underneath, with their estimated sizes.

## One table per gene

The alleles of a gene are judged together: wherever one of them differs
from the reference genome by a single base, every allele of the gene is
judged at that position ([Method](method.md#every-allele-is-judged-at-every-variable-position-of-its-gene)).
The page shows exactly that, once: each gene is a table, each row an
allele, read in the direction of the gene, and each column a variable
position, headed by its rsID. The heading of the gene counts what was
judged, for example "60 alleles judged at 15 variable positions: 900
bases, 897 supported, 2 inconclusive, 1 needs confirmation".

A row reads from left to right: the tick that puts the allele into the
final table, its name, its verdict and weakest score, its bases, and then
either how it is supported (by frequency, by haplotype, on how many
chromosomes) or the main reason it is not, with "+1" when there are more.

- **A filled letter** is a difference from the reference. **A pale
  letter** is the reference base, judged there because another allele of
  the gene differs.
- **The colour** is the verdict of that base, and a base that is not
  supported also carries a mark: `?` inconclusive, `!` needs confirmation,
  `–` no population data. An allele takes the verdict of its weakest base,
  so the base that decides is the one to look for in its row.
- **An empty place** is a position the allele does not reach. **A dash**
  is a base changed by an insertion or deletion of the allele, which is
  listed when the allele is opened.
- **Pointing at a base** shows which datasets carry it, on how many of the
  chromosomes they examined, with its lowest plausible frequency and its
  score. The lines of the datasets give what was observed, under the
  heading "observed". The lowest plausible frequency is computed: it is
  the lowest frequency that the counts of one population still allow, and
  it lies below the observed share of that population, far below when the
  copies are few. The population is marked with ▸, and the note under the
  number repeats its counts. The frequency is not held against a limit itself: the verdict
  follows the score. The line under the two numbers says which score a
  base needs to be supported, which lowest plausible frequency that takes
  in this analysis, and what the base has. No number is
  ever rounded to 100% or 0%: a value just below 100% is written out, as
  99.998%, and where all or none of the chromosomes examined carry the
  base, the line of counts says "all" or "none".
  For a reference base it also names the alleles that differ there.
- **Pointing at an rsID** above the table shows the variant as a whole:
  which alleles of the gene carry it, the datasets that have seen it, and
  its counts in the continental groups of the 1000 Genomes Project. With
  the keyboard, the up arrow from the first allele reaches it.
  The box goes when the pointer leaves the table or the page is scrolled,
  and it has a button to close it, for screens that are touched. With the
  keyboard, the arrow keys move from base to base, Enter opens the allele
  and Escape closes the box.
- **A gene with many positions** scrolls sideways; the names stay in
  place.
- **A row left out of the final table** has its name struck through.

**What narrows the alleles on display is always said.** The tiles, the
bars of the chart, the search, the gene and the further filters all hide
alleles, and a name elsewhere on the page shows an allele among those of
its gene. Whenever fewer than all alleles are shown, the bar above the
genes, which stays in view, says how many and by what: "Showing 7 of 578
alleles: Gene: IGHV4-38-2 ×". A filter goes with a click on it, and "Show
all alleles" removes them all.

**The results use the width of the screen**, so that a gene with many
positions fits without scrolling where the screen allows.

**A gene without population data** says so above its alleles. The
reference genome holds a few genes on pieces that are not placed on a
chromosome (IGHV4-38-2 on GRCh38). Their sequence is known, so alleles
are compared with it and differences are found, but the population
datasets report nothing there: every allele that differs is "not
assessed", and the haplotype check is not made.

The tables follow the limit set above them, like every other verdict on
the page. Filters hide rows, never columns: the positions are those of
all alleles of the gene. Ordered by score, the alleles of all genes form
one table without bases, since different genes share no positions.

## An opened allele

Selecting a row, by its name or anywhere on it, opens the allele under
its bases; selecting it again closes it. Several can be open at once, and
they stay open when the limit is moved. An opened allele has four parts,
each with a heading and the question it answers.

1. **Verdict.** The verdict and the reason for it in one sentence, the
   rule that gave it with the numbers of the weakest base, and one
   sentence about the reference bases the allele is judged by.
2. **Differences from the reference genome.** Is each difference, taken
   by itself, carried by people? One row per difference.
3. **Haplotype check.** Does the whole sequence, with all its differences
   together, exist on single chromosomes of real people? The bars say
   what they count in their title. When every difference is in the phased
   panel they count chromosomes with exactly this sequence. When only some
   are, they count chromosomes that carry those differences, which is not
   the frequency of the allele, and the panel says so.
4. **Alignment.** Where the differences lie in the sequence, with its
   regions, and what the other alleles of the gene have there.

## The evidence behind one difference

Pointing at a difference in the table (its description or its frequency
line) shows a short summary: how many chromosomes carry it in each dataset
that has seen it, the three populations where it is most frequent, the
datasets that looked for it and did not see it, the lowest plausible
frequency and the score, with the population it comes from marked in the
same way. The full evidence opens with "show".

In an opened allele, "show" in the Details column of a difference (or a click
on it in the alignment) shows:

- **Where**: its position in your sequence and on the genome, and the two
  bases.
- **Who carries it**: every population that looked at the position, with
  the number of chromosomes that carry the base out of those examined: the
  five continental groups of 1000 Genomes, the ancestry groups of gnomAD, the populations of ALFA, GenomeAsia, ToMMo (Japan) and WBBC (China), and the studies dbSNP passes on. A dataset
  that looked for the base and did not see it is one line with the number
  of chromosomes it examined. The colour of a bar is the continental
  group of its population (European, African, East Asian, Middle Eastern,
  South Asian, American; grey for mixed or other), the same in every source. For dbSNP studies the counts are worked
  out from the estimated study size and marked "about".
- **Why this verdict and score**: which population gives the lowest
  plausible frequency (the support), the score that support has on the curve of the
  run and how well that score is known, how many of all possible changes
  are supported at least as well, and whether a test showed a frequency of
  1% or more.
- **What it was compared with**: the fit that the score comes from, as
  one plot over the axis of support. Every real variant of the run is a
  blue point at 100% (a 1 for the fit; point at it for its rsID and
  gene) and every possible change a red point at 0% (a 0), each at its
  support; around those two lines the points are only spread out up and
  down. The curve of the logistic regression runs from the red points to
  the blue points: for each support, the share of points that are real
  variants, with a band for its uncertainty. Because there are far more
  possible changes than real variants, the share is shown as it would be
  if the two groups were equally large; counted as they are, it would
  stay near 0% everywhere.

  The score is this same curve written as odds, the share divided by the
  rest: 50% is a score of 1, 91% a score of 10 and 9% a score of 0.1.
  The switch **Upright axis** above the plot changes only what that axis
  shows: the share from 0% to 100%, where the curve is an S, or the
  score on a log scale, where the same curve is nearly straight. The
  points do not move when you switch: they lie at the two ends in both
  views, since all real is 100% as a share and odds without end as a
  score, and none is 0% and 0. Dashed
  lines mark the two limits of the verdict (2 and 0.1 unless you move
  the first) in both views.

  The curve does not pass through single points, since a point is
  either the one or the other: it is high where blue points are many for
  the red points around them, and low where red points lie without blue
  ones.

  The plot names its axes and has its legend above it, and the
  difference is marked on the curve. Because the curve has no steps, a
  difference just below a limit is visibly close to one just above it.
  The same picture, without a marked difference, is under **Score and
  checks**. See [The score](score.md).

## The score first, the limit as a setting

The list of alleles shows search, gene and order; the remaining filters
(trusted or candidate, haplotype, placement, final table) are under **More
filters**, and the limit described below under **Verdict settings**. Both
fold away and say in their title what is set.

**Unsupported differences per allele** is always on display, beside the
filters. It shows the whole file from another
side: how many alleles have no difference that fails by itself, how many
have one, two, three and so on, coloured by the verdict of the allele.
An allele that is inconclusive because of a single weak difference is a
different case from one with four, and here the two are apart. The bars
are switches: select one or more to list only those alleles, for example
the ones with the most unsupported differences, and use the buttons of the
final table to include or exclude them together. The counts follow the
limit under Verdict settings.

Every allele shows its weakest score as a number with a dot on a
continuous colour scale (from the colour of "needs confirmation" at 0.01
through grey at 1 to the colour of "supported" at 100), and **Order** sorts
the list by it. An allele is only as well supported by frequency as its
weakest base: a difference, or a reference base it has where another allele
of its gene differs.

A yes/no verdict needs a cut, and no cut is given by the data. The field
"Count a difference as supported from a score of ..." sets it, in steps of
0.1 from 0 to 100; the slider under it covers 0 to 20. The analysis runs
with 2. Under the slider the app says what the chosen limit means:

- the support at which the score reaches it (0.41% for 2 in the IGHV
  example, 2.7% for 10),
- the share of all possible single-base changes that score this high,
  which is how often an arbitrary change would pass,
- how many alleles are supported, and how many more or fewer than at 2,
- how such a score is usually read: 1 to 3 weak, 3 to 10 positive, 10 or
  more strong evidence. At 1 or below a difference passes although its
  support is no more typical of real variants than of arbitrary changes,
  and at 0 everything with a score passes.

Moving the slider does not run the analysis again: scores, classes and
haplotype checks stay as measured, and only their reading changes, exactly
as `--supported-score` would change it on the command line. The verdict
labels, the counts at the top and the tables under **Files**
(`final.tsv`, `alleles.tsv`, `variants.tsv`) follow the limit; the written
report describes the run at 2. The limit for "needs confirmation" (0.1)
is not moved.

The site files give counts for continental groups and ancestry groups, not
for the single populations within them.

## The alignment of a gene

"Alignment of this gene" in an opened allele shows every allele of the
gene under the reference, 5' to 3'.

- **Positions** are counted from the first base of the gene; the few bases
  shown before and after it are not numbered.
- **Differences that are not supported are marked**, in every allele of
  the gene: underlined when the difference is inconclusive or has no
  population data, framed when it needs confirmation. A supported
  difference is a plain coloured letter. The marks follow the limit set
  under Verdict settings.
- **Regions.** For heavy-chain V genes a line shows FR1, CDR1, FR2, CDR2,
  FR3 and the start of CDR3, and the popup of a column names its region.
  Pointing at a region highlights its columns in all alleles; a click
  keeps the highlight until the region is clicked again.
  CDR3 is only a few bases long here: a V gene ends just after the second
  cysteine, and the rest of CDR3 comes from the D and J genes.
  The borders are placed from the conserved residues of a V gene (the two
  cysteines and the tryptophan) and standard framework lengths, not from
  an IMGT alignment, so they can be off by a codon or two. For the 53
  IGHV genes of the built-in list the resulting CDR1 and CDR2 lengths are
  the usual ones (8, 9 or 10 and 7, 8, 9 or 10 codons).
- Pointing at a column shows what is there; a click on a difference of the
  opened allele shows its evidence.
- The header gives the gene, its place on the genome and a key to the
  marks; the "?" beside it holds the full explanation. The dot before
  each allele's name is the verdict of the whole allele.

## Alleles that were not placed cleanly

A sequence is "not placed cleanly" when it fits another gene of the list
at least as well as the gene of its name (`ambiguous_locus`), is too
different from its gene (`low_identity`), or names a gene the list does
not have. Such alleles carry a label in their row ("Fits IGHV1-69D too"),
the **Placement** filter shows only them, and the warning about them has
a link that sets this filter. Opening one explains why, with the gene it
fits and the two alignment scores, and says what would come out on the
other gene. An allele that fits another gene is still judged, but its
differences, and the frequencies found for them, may belong to the other
copy of the gene.

## Genes in question

Near-identical copies of a gene cannot always be told apart by name. When
an allele fits another gene at least as well as the one it is placed on,
the tab **Genes in question** appears. It has one table for every two
such genes, with every allele of both, the alleles in question first.
A pair stays listed after its alleles were placed on the gene they fit
better: its heading then says how many alleles named after one gene are
placed on the other. For an allele that fits its own gene, the values
after the arrows only show how much worse it would do on the other gene.
The label "Fits ... too" in the row of an allele leads here.

- **Genes differ at.** The positions at which the references of the two
  genes differ, and what each allele has there, in the colour of the gene
  it agrees with. The two references are laid under each other once, and
  every allele is read on the gene it is placed on, so all alleles stand
  in the same columns; where one gene has bases the other lacks, each of
  them is a column, marked `+`. An allele that should be on the other gene has the
  colour of that gene throughout; an allele with both colours is a
  mixture of the two, as a chimera or a gene conversion would be; rows of
  one colour under the name of the other gene show a group of alleles
  that belongs elsewhere.
- **Differences, weakest score, verdict, on chromosomes.** Two values
  each: on the gene the allele is placed on and, after the arrow, on the
  other gene. On the other gene the allele is judged by its own
  differences and by its whole sequence on phased chromosomes. A verdict
  that would change is underlined.
- **The name of an allele** opens it under the references of both genes,
  base under base, with every base marked that the allele does not share
  with a reference.
- **Place on.** The button in a row marks the allele to be placed on the
  other gene; "Mark the N that fit another gene better" marks all of
  those. "Run again" then repeats the analysis with the marked alleles on
  their new genes. Everything is judged anew: the alleles of both genes
  are compared with the companions they now have, and the score is
  fitted again. The new run is kept as an analysis of its own, so the two
  can be compared. Results opened from files cannot be run again; the
  command line does the same for all alleles with `--remap`.

**Alleles without a place.** An allele that could not be placed on the
gene of its name, because it is too different from that gene or because
the gene is not in the list, is listed in the first table of the tab. The
table says why it was not placed and, where a gene of the list fits its
sequence, which gene that is and what would come out there: how much of
the sequence is identical to that gene, its differences, their weakest
score, the verdict and the phased chromosomes with exactly its sequence.
The button under "Place on" marks it like any other allele, and "Mark the
N that fit another gene better" includes these alleles. An allele that
fits no gene of the list well enough stays listed, without a button. In
the list of alleles, the label "Fits ... instead" leads here.

An analysis kept in the browser by an earlier version has no such
comparison. The tab then says so and offers to run the analysis again,
which is quick because the population data are kept.

## Alleles of two genes under one name

Alleles of one gene usually differ from each other at one or two of its
variable positions. When the alleles of a gene fall into two groups that
are several positions apart, with nothing in between, the heading of the
gene says so: "Two groups of alleles". That is what a duplicated gene
looks like when both copies carry one name, or a gene that the reference
genome has once and many people twice; it can also be two old lineages
of one gene. The rule is deliberately strict: each group has at least
three alleles, and the groups are at least three positions apart and at
least twice as far as any step inside a group.

The alleles of every gene stand in the order of a tree that joins the
most alike first, and the tree is drawn before their names. Likeness is
the number of the gene's variable positions at which two alleles have
different bases; groups are joined by the average of these numbers. The
blocks of two groups then stand under each other in the table.

The tree has no scale; pointing at a branch gives the distance instead.
The join under the pointer stands out, the alleles below it are
underlined, and a box says at how many variable positions the alleles of
its two branches differ: one number for two alleles, the average with the
smallest and the largest number for two groups.

## Trying it without a file

"Try the example" on the first page loads 566 human IGHV alleles of the
KIARVA set (174 database alleles, 392 candidates) as if you had chosen the
file. The first run downloads about 100 MB.
