# The score

Every single-base variant gets a **score**: how many times more typical its
population support is of the variants of trusted alleles than of arbitrary
base changes.

- a score of **100** means "this much support is 100 times more typical of
  real variants than of arbitrary changes";
- a score of **1** means the evidence does not point either way;
- a score of **0.01** means "this is what an arbitrary change looks like":
  the evidence speaks about 100 to 1 against.

## Why a count of uncommon variants is not enough

Counting has two problems.

**1. "Seen in a database" is weak evidence, and how weak depends on the
database.** Large databases contain a huge number of rare variants. In the
IGHV genes, about one in four of *all possible* single-base changes has
been seen at least once in gnomAD. An invented base change therefore has a
good chance of being "known". A fixed frequency cut-off does not fix this:
any cut-off is too strict for a small dataset and too lenient for a large
one.

**2. All "uncommon" variants are counted the same, but they are not the
same.** These five alleles each have exactly one uncommon variant
(real results, KI IGHV set):

| Allele | The uncommon variant | Seen in 1000 Genomes | Seen in gnomAD | Score |
|---|---|---|---|---|
| IGHV5-51\*01_S3648 | no rsID | 0 of 5,008 | 0 of 152,378 | 0.006 |
| IGHV1-18\*01_S2706 | rs368426916 | 0 of 5,008 | 1 of 150,172 | 0.006 |
| IGHV1-18\*03 | rs373407210 | 2 of 4,936 | 39 of 150,064 | 0.40 |
| IGHV1-18\*01_S1946 | rs370240779 | 5 of 4,938 | 264 of 149,388 | 4.7 |
| IGHV3-13\*01_S2991 | rs535166996 | 24 of 4,918 | 83 of 149,588 | 4.9 |

By count they are identical: one uncommon variant each. By score they span
an 800-fold range, from "looks like an error" to "fairly well
supported, just short of the formal 1% test". The count and the score agree in direction (alleles
with more uncommon variants have lower scores), which is why both are
reported; the score adds *how* uncommon.

## How the score is made

Think of a diagnostic test. A positive result means little if healthy
people often test positive too. What matters is how much more often
patients test positive than healthy people. The score is that ratio.

1. **Measure the support of a variant.** In every group of people of
   every dataset, igpop computes the lowest frequency the data are
   compatible with (the lower 95% confidence bound). The largest
   of these is the variant's *support*. A bound is used instead of the raw
   frequency so that 3 copies in 200 chromosomes do not count like 300 in
   20,000.
2. **See what arbitrary changes look like.** igpop takes every possible
   single-base change in the gene intervals of the run (three per position)
   and measures its support the same way. This is the "healthy" group: most
   of these changes are not real.
3. **See what real variants look like.** It does the same for the variants
   carried by trusted alleles. This is the "patient" group.
4. **Make the comparison fair.** One possible change in three is a
   transition (A with G, C with T), but two real variants in three are,
   and a transition is more often found in people whether or not it
   belongs to an allele. igpop therefore counts each possible transition
   more and each transversion less, so that the two kinds are as frequent
   among the possible changes as among the real variants
   ([below](#why-the-possible-changes-are-weighted)).
5. **Compare the two groups at every support.** The score of a support is
   how much more densely the real variants lie there than the arbitrary
   changes. igpop estimates this as a smooth curve, not in steps:

   - A change that **no dataset has seen** is a case of its own. Its score
     is the share of real variants never seen divided by the share of
     arbitrary changes never seen.
   - For a change that **was seen**, a logistic regression on
     x = log10(support) estimates, at every x, the odds that a seen change
     is one of the real variants rather than one of the arbitrary changes.
     Multiplied by the ratio of the two group sizes, these odds are the
     ratio of the two densities, which is the score:
     log(score) = b0 + b1 x + b2 x².

For the KI IGHV set (213 real variants, 38,316 possible changes, of which
39% were never seen once weighted) the curve is
log(score) = 4.58 + 1.12 x − 0.21 x², and a change never seen scores 0.006.
Some points on it:

| Support (lowest compatible frequency) | Score | 95% interval | Arbitrary changes supported at least as well |
|---|---:|---:|---:|
| never seen | 0.006 | up to 0.10 | 100% |
| 0.01% | 0.04 | 0.01 to 0.12 | 22% |
| 0.03% | 0.13 | 0.06 to 0.31 | 18% |
| 0.1% | 0.49 | 0.27 to 0.89 | 8.6% |
| 0.3% | 1.5 | 0.9 to 2.5 | 4.3% |
| 1% | 4.4 | 2.7 to 7.1 | 2.7% |
| 3% | 11 | 6.9 to 17 | 2.0% |
| 10% | 26 | 18 to 37 | 1.4% |
| 30% | 51 | 37 to 70 | 0.7% |

Read the line for 3% as: a variant shown to reach 3% in some population is
11 times more typical of real variants than of arbitrary changes, and only
2.0% of all possible changes (as weighted) are supported that well. The
score reaches 2, the default limit for `supported`, at a support of 0.42%
(95% interval 0.24% to 0.71%); it reaches 10 at 2.7% and falls to 0.1 at
0.024%.

The curve itself is written to `<prefix>.score_model.tsv`; the two groups
counted in seven levels of support, for reading, to
`<prefix>.score_levels.tsv`.

### Why a curve and not levels

Earlier versions sorted support into seven fixed levels (steps of ten) and
gave every variant of a level the same score. That is easy to read, but a
level lumps together variants that differ ten-fold in support: with levels,
a variant at 0.9% scored 2 and one at 1.1% scored 22, although the data
hardly distinguish them. On the curve they score 4.0 and 4.8. The levels
are still shown, as a ruler; they no longer decide anything.

### Why the possible changes are weighted

A base can change in three ways: one transition (A with G, C with T) and
two transversions. So one possible change in three is a transition. Real
variants are different: in the IGHV example 66% are transitions, because
transitions arise more often by mutation. For the same reason a transition
is more often found in population data, whether or not it belongs to an
allele: 4.8% of the possible transitions reach the support that earns a
score of 2, against 1.5% of the transversions.

Compared with the possible changes as they stand, part of every score
would only say "this is a transition". That is no evidence for an allele,
and an error that happens to be a transition would pass too easily. igpop
therefore gives every possible transition the weight
(share of transitions among real variants) / (share among possible
changes), 1.98 in the example, and every transversion the corresponding
weight, 0.51. The weighted possible changes then have the mix of the real
variants. This is direct standardisation, as used to compare death rates
of populations with different age structures.

It assumes that errors are as rich in transitions as real variation. If
they are less so, the scores are somewhat too low, which is the safe side.
In the example the weighting raised the support needed for a score of 2
from 0.29% to 0.42% and moved 15 candidates from `supported` to
`inconclusive`. The shares are written to `score_model.tsv`
(`transitions_trusted`, `transitions_arbitrary`), and `--score-points`
writes every point with its weight.

### Does the curve fit?

Checked on the IGHV example; the paper shows the figures.

- **Shape.** A straight line, the curved form and two more flexible forms
  were compared. The curved form predicts genes that were left out of the
  fit best; where there are data the forms nearly coincide.
- **On genes it has not seen.** Each gene was left out in turn and scored
  by the curve of the others. Grouped by that score, the ratio of real
  variants to possible changes found in the left-out genes equals the
  score over its whole range (0.1 to 60). A score of 10 means a ratio of
  10.
- **Separation.** For the left-out scores the area under the ROC curve is
  0.986: a real variant outscores an arbitrary change in 99 pairs of 100.
  At the limit of 2, 93% of real variants and 3.8% of possible changes
  pass.

## What makes this work across datasets

- **Dataset size is handled automatically.** A big dataset sees many
  arbitrary changes at low frequency, so low-frequency sightings in it earn
  a low score. Nobody has to choose a cut-off per dataset.
- **Overlap between datasets does no harm.** gnomAD contains the 1000
  Genomes samples, and all short-read datasets share mapping errors.
  Multiplying evidence across datasets, as a naive Bayes classifier does,
  would count the same evidence several times. Here the datasets are first
  summarised into one number, and both groups are measured through the same
  datasets, so shared quirks affect both sides of the ratio equally.
- **No weights are set by hand.** A source in which arbitrary changes look
  as good as real ones produces a ratio near 1 and contributes nothing.

## Details

- **Trusted alleles.** By default every placed allele whose name does not
  contain `_S` (`--candidate-marker`); or give a list with `--trusted`.
  At least 30 distinct trusted single-base variants are needed.
- **Small allele sets.** D and J sets have too few variants to calibrate;
  igpop then uses its built-in human IGHV curve, or one you pass with
  `--calibration`. See [Automatic calibration](calibration.md).
- **From score to verdict.** At least 2: `supported`. At most 0.1:
  `needs_confirmation`. In between: `inconclusive`. Both limits can be
  changed; see below for what they mean and cost.
- **Shape of the curve.** More support can never mean a lower score. The
  curved term (x²) is kept only if it improves the fit (Akaike's
  criterion) and the curve still rises over the whole range; otherwise a
  straight line in x is used. A seen change never scores below one that
  was never seen. For the never-seen score half a count is added to both
  groups, so that an empty group gives neither zero nor infinity.
- **How well the score is known.** `score_low` and `score_high` are a 95%
  interval from the uncertainty of the fitted curve. Variants of one gene
  are not independent observations, so the uncertainty is computed with
  genes, not variants, as the unit (cluster-robust standard errors). It is
  narrow where many real variants lie and wide where few do (below about
  0.05%).
- **How often chance does as well.** `chance` is the share of all possible
  single-base changes in the genes of the run, weighted as above, whose
  support is at least that of the variant.
- **Per allele.** `min_score` is the lowest score among the bases the
  allele is judged by: its variants, and the reference bases it has where
  another allele of its gene differs. An allele is only as well supported
  as its weakest base.
  Scores of several variants are not multiplied, because variants on the
  same chromosome are inherited together and are not independent evidence.
- **Insertions and deletions borrow the curve.** The two groups are
  single-base changes, because every possible one can be listed. An
  insertion or deletion gets the score the curve gives its support, as a
  lower bound (`score_basis` is `borrowed`). The reason: of 988 artificial
  single-base insertions and deletions, 2.8% were found in any dataset and
  0.1% had a support of 0.1% or more, against 54% and 7% of artificial
  base changes. An arbitrary insertion or deletion is far less likely to
  be "known", so the same support is at least as strong evidence. A lower
  bound can speak for a variant but not against it: where the curve is at
  1 or below, the insertion or deletion stays without a score and its
  verdict rests on its class (`absent` is `needs_confirmation`, otherwise
  `inconclusive`).
- **Matched as the exact change.** Every difference is looked up by
  position, reference bases and alternate bases together, after both the
  allele's difference and the records of the population files are brought
  to the same left-aligned, shortest form. A base change recorded at the
  position of a deletion is a different variant with its own rsID and
  counts, and of a record that lists several alternate alleles only the
  one that is the same change is used.

## What the score does not say

- It measures **population support**, not truth. A real allele private to
  one family scores low. A mapping artefact present in every dataset can
  score high; the [site quality](site-qc.md) columns address that.
- It is **relative to your trusted set**. If the trusted alleles are
  unusual, so is the scale.
- Below the support of the rarest real variant (0.018% in the IGHV
  example) the curve is an extrapolation; the interval shows it.

## What is measured and what is a convention

- **The curve is measured.** It comes from the real variants and the
  possible changes of the run (or, for small runs, from the built-in IGHV
  curve). Nothing about it is set by hand.
- **The limits 2 and 0.1 are choices.** Nothing in the data singles them
  out. Where likelihood ratios are used, 1 to 3 is usually read as weak
  evidence, 3 to 10 as positive and 10 or more as strong. The default of 2
  asks that a difference be at least twice as typical of real variants as
  of arbitrary changes: it leaves out what is close to 1, where the
  frequency cannot tell, without asking strong evidence of every single
  difference. Both limits can be changed (`--supported-score`,
  `--confirm-score`). Because the score is smooth, a limit is a line drawn
  across a slope, not a step, and the table shows the number so that you
  can read it that way. What a limit costs, in the IGHV example:

  | Limit for `supported` | Reached at a support of | IGHV alleles supported (of 519) | Artificial substitutions supported (of 3,000) |
  |---:|---:|---:|---:|
  | 2 (default) | 0.42% | 424 | 2.2% |
  | 3 | 0.65% | 413 | 1.7% |
  | 5 | 1.2% | 393 | 1.3% |
  | 10 | 2.7% | 388 | 1.3% |

  The web app has a control for the limit that shows these consequences
  while you move it.

So a score of 1.5 is not a rejection, and a score of 3 is not proof. A
score just under the limit says that such support is somewhat more typical
of real variants than of arbitrary changes; it is reported as
`inconclusive`, which means "the population data do not settle it".

## From a score to a probability

How likely a difference is to be real depends on the score and on what
was known before looking at population data: how reliable the method is
that produced the allele, in how many people it was seen.

```text
odds after = odds before x score
```

| Believed before | Score 0.1 | Score 2 | Score 5 | Score 20 |
|---|---:|---:|---:|---:|
| 50% | 9% | 67% | 83% | 95% |
| 80% | 29% | 89% | 95% | 99% |
| 95% | 66% | 97% | 99% | 99.7% |

An allele found in several people by a careful method starts high, and a
score of 2 leaves it high; with a high starting figure nearly every
difference comes out above 90%, whatever its score. igpop therefore does
not report a probability: it would mostly repeat the figure put in. The
verdict and the score describe what the population data say, and the table
is for weighing that against what you know about your method.

## Seeing what a difference was compared with

In the web app, "show" in the Details column of a difference shows the
comparison itself on one axis of support: the score curve with its
interval and the two limits, every real variant of the run as a dot (point
at it for its rsID and gene), all possible changes as bars, and the
difference marked on the curve.
