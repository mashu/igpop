//! The main score: how much more typical a variant's population support
//! is of the variants of real alleles than of arbitrary base changes.
//!
//! Support is one number per variant: the lower confidence bound of its
//! frequency in the population where that bound is highest (see
//! `evidence::support`). Two groups of
//! single-base changes are compared in the same data: every change that
//! is possible in the loci of the run ("arbitrary"), and the changes found
//! in alleles accepted as real ("real").
//!
//! A change that no dataset has seen is a category of its own: its score
//! is the share of real variants never seen over the share of arbitrary
//! changes never seen.
//!
//! For a change that was seen, the score is a smooth curve of support. A
//! logistic regression on x = log10(support) estimates, at every x, the
//! odds that a seen change is one of the real variants rather than one of
//! the arbitrary changes; multiplied by the ratio of the group sizes this
//! is the ratio of the two densities at x, the likelihood ratio:
//!
//! ```text
//! log score(x) = b0 + b1 x + b2 x^2
//! ```
//!
//! More support must never mean a lower score. The curved term is used
//! only if the fit is better with it (Akaike's criterion) and the curve
//! still rises over the whole range; otherwise the line is used. A seen
//! change never scores below one that was never seen.
//!
//! The arbitrary changes stand for what an error would give, and errors
//! are not spread evenly over the kinds of change. Two of the three
//! changes possible at a position are transversions, but real variation,
//! like the errors of copying DNA, consists mostly of transitions, and a
//! transition is more often a variant somebody carries. The arbitrary
//! changes are therefore weighted so that transitions are as frequent
//! among them as among the real variants: the score then measures what
//! the frequency adds to what the kind of change says already, and an
//! error is given no less credit than a real variant for being a
//! transition. The weights average one, so the group keeps its size.
//!
//! Changes of one gene are not independent observations: its alleles
//! share variants, and what is true of one position of a gene tends to be
//! true of the next. The uncertainty of the curve is therefore computed
//! from whole genes (a cluster-robust covariance), which also is the
//! right one for a weighted fit.

use anyhow::{bail, Result};

/// Upper edges of the support levels; level 0 is "no support at all". The
/// levels do not enter the score: they are a ruler for tables.
const EDGES: [f64; 5] = [1e-5, 1e-4, 1e-3, 1e-2, 1e-1];
pub const BINS: usize = EDGES.len() + 2;
pub const LABELS: [&str; BINS] = ["none", "<0.001%", "0.001-0.01%", "0.01-0.1%", "0.1-1%", "1-10%", ">=10%"];

pub fn bin(support: f64) -> usize {
    if support.is_nan() || support <= 0.0 {
        0
    } else {
        1 + EDGES.iter().take_while(|edge| support >= **edge).count()
    }
}

/// The range of support of level `i` (1 or more), for display.
pub fn level_range(i: usize) -> (f64, f64) {
    (
        if i == 1 { FLOOR } else { EDGES[i - 2] },
        if i == BINS - 1 { 1.0 } else { EDGES[i - 1] },
    )
}

/// Fewer real variants than this cannot place a curve.
pub const MIN_TRUSTED: u64 = 30;

/// The smallest support the curve is evaluated at: one in a million.
const FLOOR: f64 = 1e-6;
/// Supports at which the share of arbitrary changes at least that well
/// supported is kept: eight per step of ten, from FLOOR to 1.
const GRID: usize = 49;
fn grid(k: usize) -> f64 {
    10f64.powf(-6.0 + k as f64 / 8.0)
}
/// Cells of support in which the possible changes that were seen are
/// counted, fine enough to draw each of them where it lies: a hundred per
/// step of ten, from FLOOR to 1.
pub const CELLS: usize = 600;
fn cell(support: f64) -> usize {
    ((((support.clamp(FLOOR, 1.0).log10() + 6.0) * 100.0) + 1e-9).floor() as usize).min(CELLS - 1)
}

/// One single-base change that enters a calibration.
#[derive(Clone, Copy, Debug)]
pub struct Change {
    pub support: f64,
    /// A transition (A with G, C with T); otherwise a transversion.
    pub transition: bool,
    /// The gene it lies in, as a number.
    pub gene: usize,
}

/// Whether changing one base into the other is a transition.
pub fn is_transition(from: u8, to: u8) -> bool {
    matches!(
        (from.to_ascii_uppercase(), to.to_ascii_uppercase()),
        (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C')
    )
}

/// The sizes of the two groups a calibration was made from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Counts {
    pub arbitrary: u64,
    /// The arbitrary changes that were seen, as a weighted number.
    pub arbitrary_seen: f64,
    pub trusted: u64,
    pub trusted_seen: u64,
}

/// The share of transitions in the two groups. The arbitrary changes are
/// weighted from their own share to that of the real variants.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mix {
    pub trusted: f64,
    pub arbitrary: f64,
}

impl Mix {
    /// The weight of an arbitrary change of this kind.
    pub fn weight(&self, transition: bool) -> f64 {
        if self.arbitrary <= 0.0 || self.arbitrary >= 1.0 {
            1.0
        } else if transition {
            self.trusted / self.arbitrary
        } else {
            (1.0 - self.trusted) / (1.0 - self.arbitrary)
        }
    }
}

#[derive(Clone, Debug)]
pub struct Calibration {
    /// Score of a change no dataset has seen.
    pub never: f64,
    /// log score = b0 + b1 x + b2 x^2 for a change seen somewhere.
    pub beta: [f64; 3],
    /// Covariance of `beta`, for the interval of a score.
    pub cov: [[f64; 3]; 3],
    /// Weighted share of all arbitrary changes whose support is at least
    /// `grid(k)`.
    pub tail: [f64; GRID],
    pub counts: Counts,
    pub mix: Mix,
    /// The support of each real variant that was seen, sorted: the points
    /// the curve was drawn through, kept so that they can be shown.
    pub real: Vec<f64>,
    /// Every possible change that was seen, by its support: in each of
    /// the `CELLS` cells the number of transitions and of transversions.
    /// Kept so that the points behind the curve can all be shown; empty
    /// when the model was read from a file of an earlier version.
    pub possible: Vec<[u32; 2]>,
}

impl Calibration {
    fn curve(&self, support: f64) -> (f64, f64) {
        let x = support.clamp(FLOOR, 1.0).log10();
        let v = [1.0, x, x * x];
        let log = v.iter().zip(&self.beta).map(|(a, b)| a * b).sum::<f64>();
        let variance: f64 = (0..3)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| v[i] * self.cov[i][j] * v[j])
            .sum();
        (log, variance.max(0.0).sqrt())
    }

    /// The score of a variant with this support.
    pub fn score(&self, support: f64) -> f64 {
        if support.is_nan() || support <= 0.0 {
            self.never
        } else {
            self.curve(support).0.exp().max(self.never)
        }
    }

    /// A 95% interval for the score: how well the calibration knows it.
    pub fn interval(&self, support: f64) -> (f64, f64) {
        if support.is_nan() || support <= 0.0 {
            let c = self.counts;
            let (t0, a0) = (
                (c.trusted - c.trusted_seen) as f64 + 0.5,
                c.arbitrary as f64 - c.arbitrary_seen + 0.5,
            );
            let se = (1.0 / t0 - 1.0 / (c.trusted as f64 + 1.0) + 1.0 / a0 - 1.0 / (c.arbitrary as f64 + 1.0))
                .max(0.0)
                .sqrt();
            return (self.never * (-1.96 * se).exp(), self.never * (1.96 * se).exp());
        }
        let (log, se) = self.curve(support);
        (
            (log - 1.96 * se).exp().max(self.never.min(self.score(support))),
            (log + 1.96 * se).exp().max(self.never),
        )
    }

    /// The share of all arbitrary changes that are supported at least as
    /// well as a variant with this support: how often chance does as well.
    pub fn chance(&self, support: f64) -> f64 {
        if support.is_nan() || support <= 0.0 {
            return 1.0;
        }
        // The nearest kept support at or below, so that the share is not
        // understated.
        let k = (((support.clamp(FLOOR, 1.0).log10() + 6.0) * 8.0) + 1e-9).floor() as usize;
        self.tail[k.min(GRID - 1)]
    }

    /// The smallest support whose score reaches `score`, if a seen change
    /// can score that much: where a verdict limit lies on the support axis.
    pub fn support_at(&self, score: f64) -> Option<f64> {
        if self.score(1.0) < score {
            return None;
        }
        let (mut low, mut high) = (FLOOR.log10(), 0.0);
        if self.score(FLOOR) >= score {
            return Some(FLOOR);
        }
        for _ in 0..60 {
            let middle = (low + high) / 2.0;
            if self.score(10f64.powf(middle)) >= score {
                high = middle;
            } else {
                low = middle;
            }
        }
        Some(10f64.powf(high))
    }

    /// The two groups counted per level of support, as (possible changes,
    /// real variants): the curve's data on a coarse ruler, for tables. The
    /// possible changes are weighted numbers that add up to all of them.
    pub fn levels(&self) -> [(f64, u64); BINS] {
        let c = self.counts;
        // Possible changes with a support of at least each edge. The edges
        // are points of the kept grid, eight steps apart.
        let at_least = |edge: usize| self.tail[8 * (edge + 1)] * c.arbitrary as f64;
        let mut out = [(0.0, 0); BINS];
        out[0] = (c.arbitrary as f64 - c.arbitrary_seen, c.trusted - c.trusted_seen);
        out[1].0 = c.arbitrary_seen - at_least(0);
        for (edge, level) in out.iter_mut().skip(2).enumerate() {
            level.0 = at_least(edge) - if edge + 1 < EDGES.len() { at_least(edge + 1) } else { 0.0 };
        }
        for support in &self.real {
            out[bin(*support)].1 += 1;
        }
        out
    }

    /// The text of `score_model.tsv`, which `parse` reads back.
    pub fn format(&self) -> String {
        let c = &self.cov;
        let mut out = format!(
            "key\tvalue\tshare\nmodel\tlog(score) = b0 + b1*x + b2*x^2 with x = log10(support); never = score of a change never seen; \
             arbitrary changes weighted to the share of transitions among the trusted variants\n\
             never\t{:e}\nb0\t{:e}\nb1\t{:e}\nb2\t{:e}\ncov\t{:e},{:e},{:e},{:e},{:e},{:e}\n\
             arbitrary\t{}\narbitrary_seen\t{:e}\ntrusted\t{}\ntrusted_seen\t{}\n\
             transitions_trusted\t{:e}\ntransitions_arbitrary\t{:e}\n",
            self.never,
            self.beta[0],
            self.beta[1],
            self.beta[2],
            c[0][0],
            c[0][1],
            c[0][2],
            c[1][1],
            c[1][2],
            c[2][2],
            self.counts.arbitrary,
            self.counts.arbitrary_seen,
            self.counts.trusted,
            self.counts.trusted_seen,
            self.mix.trusted,
            self.mix.arbitrary
        );
        for (k, share) in self.tail.iter().enumerate() {
            out.push_str(&format!("tail\t{:e}\t{share:e}\n", grid(k)));
        }
        for support in &self.real {
            out.push_str(&format!("real\t{support:e}\n"));
        }
        for (k, [transitions, transversions]) in self.possible.iter().enumerate() {
            if transitions + transversions > 0 {
                out.push_str(&format!(
                    "possible\t{:e}\t{transitions},{transversions}\n",
                    10f64.powf(-6.0 + k as f64 / 100.0)
                ));
            }
        }
        out
    }
}

/// Solve the 3x3 system `a x = b` (Gaussian elimination with pivoting).
fn solve(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for col in 0..3 {
        let pivot = (col..3).max_by(|i, j| a[*i][col].abs().total_cmp(&a[*j][col].abs()))?;
        if a[pivot][col].abs() < 1e-12 {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        for row in col + 1..3 {
            let f = a[row][col] / a[col][col];
            let pivot_row = a[col];
            for (cell, above) in a[row].iter_mut().zip(pivot_row).skip(col) {
                *cell -= f * above;
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = [0.0; 3];
    for row in (0..3).rev() {
        let rest: f64 = (row + 1..3).map(|k| a[row][k] * x[k]).sum();
        x[row] = (b[row] - rest) / a[row][row];
    }
    Some(x)
}

/// One observation of the regression: x, whether it is a real variant,
/// its weight, and the group (gene) it belongs to.
#[derive(Clone, Copy)]
struct Point {
    x: f64,
    real: bool,
    weight: f64,
    group: usize,
}

/// A weighted logistic regression of "is a real variant" on 1, x and,
/// with `curved`, x^2, by Newton's method: the coefficients, their
/// covariance and the negative log-likelihood. The covariance is the
/// cluster-robust one: it treats the groups, not the single points, as
/// the independent observations.
fn logistic(points: &[Point], curved: bool) -> Option<([f64; 3], [[f64; 3]; 3], f64)> {
    let terms = if curved { 3 } else { 2 };
    let mut beta = [0.0; 3];
    let linear = |beta: &[f64; 3], x: f64| beta[0] + beta[1] * x + beta[2] * x * x;
    let likelihood = |beta: &[f64; 3]| -> f64 {
        points
            .iter()
            .map(|p| {
                let z = linear(beta, p.x);
                // log(1 + e^z) - y z, written to stay finite for large |z|.
                p.weight * (z.max(0.0) + (-z.abs()).exp().ln_1p() - if p.real { z } else { 0.0 })
            })
            .sum()
    };
    let mut nll = likelihood(&beta);
    let mut hessian = [[0.0; 3]; 3];
    for _ in 0..100 {
        let mut gradient = [0.0; 3];
        hessian = [[0.0; 3]; 3];
        for p in points {
            let v = [1.0, p.x, p.x * p.x];
            let fitted = 1.0 / (1.0 + (-linear(&beta, p.x)).exp());
            let (residual, curvature) = (
                p.weight * (if p.real { 1.0 } else { 0.0 } - fitted),
                p.weight * fitted * (1.0 - fitted),
            );
            for i in 0..terms {
                gradient[i] += residual * v[i];
                for j in 0..terms {
                    hessian[i][j] += curvature * v[i] * v[j];
                }
            }
        }
        if !curved {
            hessian[2][2] = 1.0;
        }
        let step = solve(hessian, gradient)?;
        // Halve the step until the fit does not get worse.
        let mut scale = 1.0;
        let (next, next_nll) = loop {
            let mut next = beta;
            for i in 0..terms {
                next[i] += scale * step[i];
            }
            let value = likelihood(&next);
            if value <= nll + 1e-12 || scale < 1e-6 {
                break (next, value);
            }
            scale /= 2.0;
        };
        let moved = (nll - next_nll).abs();
        (beta, nll) = (next, next_nll);
        if moved < 1e-10 {
            break;
        }
    }
    // The inverse of the Hessian at the solution.
    let mut inverse = [[0.0; 3]; 3];
    for col in 0..terms {
        let mut unit = [0.0; 3];
        unit[col] = 1.0;
        let column = solve(hessian, unit)?;
        for row in 0..terms {
            inverse[row][col] = column[row];
        }
    }
    // What each group pulls on the coefficients, added over its points.
    let groups = points.iter().map(|p| p.group + 1).max().unwrap_or(0);
    let mut pull = vec![[0.0; 3]; groups];
    for p in points {
        let v = [1.0, p.x, p.x * p.x];
        let residual = p.weight * (if p.real { 1.0 } else { 0.0 } - 1.0 / (1.0 + (-linear(&beta, p.x)).exp()));
        for i in 0..terms {
            pull[p.group][i] += residual * v[i];
        }
    }
    let present = pull.iter().filter(|g| g.iter().any(|x| *x != 0.0)).count();
    if present < 2 {
        // One group cannot show how groups differ: the plain covariance.
        return Some((beta, inverse, nll));
    }
    let mut spread = [[0.0; 3]; 3];
    for g in &pull {
        for i in 0..terms {
            for j in 0..terms {
                spread[i][j] += g[i] * g[j];
            }
        }
    }
    let correction = present as f64 / (present as f64 - 1.0);
    let mut cov = [[0.0; 3]; 3];
    for i in 0..terms {
        for j in 0..terms {
            cov[i][j] = correction
                * (0..terms)
                    .flat_map(|k| (0..terms).map(move |l| (k, l)))
                    .map(|(k, l)| inverse[i][k] * spread[k][l] * inverse[l][j])
                    .sum::<f64>();
        }
    }
    Some((beta, cov, nll))
}

/// Calibrate the score from every arbitrary change and every real
/// variant. `None` if the real variants are too few or do not show more
/// support than arbitrary changes.
pub fn calibrate(arbitrary: &[Change], trusted: &[Change]) -> Option<Calibration> {
    let share = |changes: &[Change], smooth: f64| {
        (changes.iter().filter(|c| c.transition).count() as f64 + smooth) / (changes.len() as f64 + 2.0 * smooth)
    };
    // Half a count on each side keeps a kind that no real variant has
    // from dropping out of the arbitrary changes altogether.
    let mix = Mix {
        trusted: share(trusted, 0.5),
        arbitrary: share(arbitrary, 0.0),
    };
    let x = |c: &Change| c.support.clamp(FLOOR, 1.0).log10();
    let seen = |changes: &[Change], real: bool| -> Vec<Point> {
        changes
            .iter()
            .filter(|c| c.support > 0.0)
            .map(|c| Point {
                x: x(c),
                real,
                weight: if real { 1.0 } else { mix.weight(c.transition) },
                group: c.gene,
            })
            .collect()
    };
    let (a, t) = (seen(arbitrary, false), seen(trusted, true));
    let counts = Counts {
        arbitrary: arbitrary.len() as u64,
        arbitrary_seen: a.iter().map(|p| p.weight).sum(),
        trusted: trusted.len() as u64,
        trusted_seen: t.len() as u64,
    };
    if counts.trusted < MIN_TRUSTED || a.is_empty() || t.is_empty() {
        return None;
    }
    // Never seen: the ratio of the two shares, with half a count added so
    // that an empty group gives neither zero nor infinity.
    let never = ((counts.trusted - counts.trusted_seen) as f64 + 0.5)
        / (counts.trusted as f64 + 1.0)
        / ((counts.arbitrary as f64 - counts.arbitrary_seen + 0.5) / (counts.arbitrary as f64 + 1.0));

    let points: Vec<Point> = a.iter().chain(&t).copied().collect();
    let lowest = points.iter().map(|p| p.x).fold(0.0, f64::min);
    let rises = |beta: &[f64; 3]| beta[1] + 2.0 * beta[2] * lowest >= 0.0 && beta[1] >= 0.0;
    let line = logistic(&points, false)?;
    let curve = logistic(&points, true).filter(|(beta, _, nll)| rises(beta) && 2.0 * (line.2 - nll) > 2.0);
    let (mut beta, cov, _) = curve.unwrap_or(line);
    if !rises(&beta) || beta[1] <= 0.0 {
        return None;
    }
    // From the odds among seen changes to the ratio of the two densities:
    // times the ratio of the group sizes.
    beta[0] += (counts.arbitrary as f64 / counts.trusted as f64).ln();

    let mut tail = [0.0; GRID];
    for (k, share) in tail.iter_mut().enumerate() {
        let at = grid(k).log10() - 1e-9;
        *share = a.iter().filter(|p| p.x >= at).map(|p| p.weight).sum::<f64>() / counts.arbitrary as f64;
    }
    let mut real: Vec<f64> = trusted.iter().map(|c| c.support).filter(|s| *s > 0.0).collect();
    real.sort_by(f64::total_cmp);
    let mut possible = vec![[0u32; 2]; CELLS];
    for change in arbitrary.iter().filter(|c| c.support > 0.0) {
        possible[cell(change.support)][usize::from(!change.transition)] += 1;
    }
    Some(Calibration {
        never,
        beta,
        cov,
        tail,
        counts,
        mix,
        real,
        possible,
    })
}

/// The calibration of a run of 566 human IGHV alleles (KIARVA) on GRCh38
/// against every default dataset of that build: used when a run has too
/// few real variants of its own.
const BUILTIN: &str = include_str!("../data/score_model.tsv");

pub fn builtin() -> Calibration {
    parse(BUILTIN, "built-in score model").expect("the built-in score model is complete")
}

/// A calibration from the text of a `<prefix>.score_model.tsv` written by
/// an earlier run; `label` names it in error messages.
pub fn parse(text: &str, label: &str) -> Result<Calibration> {
    let value = |key: &str| -> Result<&str> {
        text.lines()
            .map(|line| line.split('\t').collect::<Vec<_>>())
            .find(|f| f.first() == Some(&key) && f.len() >= 2)
            .map(|f| f[1])
            .ok_or_else(|| anyhow::anyhow!("{label} is not a score model of igpop: no line '{key}' (expected a score_model.tsv)"))
    };
    let number = |key: &str| -> Result<f64> { Ok(value(key)?.trim().parse::<f64>()?) };
    let never = number("never")?;
    let beta = [number("b0")?, number("b1")?, number("b2")?];
    let counts = Counts {
        arbitrary: number("arbitrary")? as u64,
        arbitrary_seen: number("arbitrary_seen")?,
        trusted: number("trusted")? as u64,
        trusted_seen: number("trusted_seen")? as u64,
    };
    let mix = Mix {
        trusted: number("transitions_trusted")?,
        arbitrary: number("transitions_arbitrary")?,
    };
    let c: Vec<f64> = value("cov")?.split(',').filter_map(|x| x.trim().parse().ok()).collect();
    if c.len() != 6 {
        bail!("{label}: the line 'cov' needs six numbers");
    }
    let cov = [[c[0], c[1], c[2]], [c[1], c[3], c[4]], [c[2], c[4], c[5]]];
    let shares: Vec<f64> = text
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|f| f.first() == Some(&"tail") && f.len() >= 3)
        .filter_map(|f| f[2].trim().parse().ok())
        .collect();
    if shares.len() != GRID {
        bail!("{label}: expected {GRID} lines 'tail', found {}", shares.len());
    }
    let mut tail = [0.0; GRID];
    tail.copy_from_slice(&shares);
    let real = text
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|f| f.first() == Some(&"real") && f.len() >= 2)
        .filter_map(|f| f[1].trim().parse().ok())
        .collect();
    let mut possible = vec![[0u32; 2]; CELLS];
    let mut any = false;
    for f in text
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|f| f.first() == Some(&"possible") && f.len() >= 3)
    {
        let (Ok(lower), Some((transitions, transversions))) = (f[1].trim().parse::<f64>(), f[2].trim().split_once(',')) else {
            bail!("{label}: a line 'possible' needs a support and two numbers");
        };
        // The lower edge of a cell is written rounded: read it from the middle.
        possible[cell(lower * 10f64.powf(0.005))] = [transitions.trim().parse()?, transversions.trim().parse()?];
        any = true;
    }
    Ok(Calibration {
        never,
        beta,
        cov,
        tail,
        counts,
        mix,
        real,
        possible: if any { possible } else { Vec::new() },
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn levels_follow_decades() {
        assert_eq!(bin(0.0), 0);
        assert_eq!(bin(5e-6), 1);
        assert_eq!(bin(1e-5), 2);
        assert_eq!(bin(0.005), 4);
        assert_eq!(bin(0.02), 5);
        assert_eq!(bin(0.5), 6);
        assert_eq!(level_range(4), (1e-3, 1e-2));
    }

    /// Arbitrary changes mostly unseen or rare, real variants mostly
    /// frequent. One arbitrary change in three is a transition, two real
    /// variants in three are; ten genes.
    fn example() -> (Vec<Change>, Vec<Change>) {
        let change = |support: f64, i: usize, transition: bool| Change {
            support,
            transition,
            gene: i % 10,
        };
        let mut arbitrary: Vec<Change> = (0..5000).map(|i| change(0.0, i, i % 3 == 0)).collect();
        for i in 0..5000 {
            // Log-uniform between one in a million and one in ten.
            arbitrary.push(change(10f64.powf(-6.0 + 5.0 * (i as f64 + 0.5) / 5000.0), i, i % 3 == 0));
        }
        // Log-uniform between one in a thousand and one.
        let trusted = (0..200)
            .map(|i| change(10f64.powf(-3.0 + 3.0 * (i as f64 + 0.5) / 200.0), i, i % 3 != 0))
            .collect();
        (arbitrary, trusted)
    }

    #[test]
    fn transitions_and_transversions() {
        assert!(is_transition(b'A', b'G') && is_transition(b't', b'C'));
        assert!(!is_transition(b'A', b'C') && !is_transition(b'G', b'T') && !is_transition(b'A', b'A'));
    }

    /// The arbitrary changes are weighted to the share of transitions of
    /// the real variants, and keep their number.
    #[test]
    fn arbitrary_changes_take_the_mix_of_the_real_variants() {
        let (arbitrary, trusted) = example();
        let c = calibrate(&arbitrary, &trusted).unwrap();
        assert!(
            (c.mix.arbitrary - 1.0 / 3.0).abs() < 1e-3 && (c.mix.trusted - 2.0 / 3.0).abs() < 5e-3,
            "{:?}",
            c.mix
        );
        let weights: Vec<f64> = arbitrary.iter().map(|a| c.mix.weight(a.transition)).collect();
        let total: f64 = weights.iter().sum();
        assert!((total - arbitrary.len() as f64).abs() < 1e-6 * total);
        let transitions: f64 = arbitrary.iter().zip(&weights).filter(|(a, _)| a.transition).map(|(_, w)| w).sum();
        assert!((transitions / total - c.mix.trusted).abs() < 1e-9);
        // A mix that is the same in both groups weights nothing.
        let even = Mix {
            trusted: 0.4,
            arbitrary: 0.4,
        };
        assert_eq!((even.weight(true), even.weight(false)), (1.0, 1.0));
    }

    /// A kind of change that is better supported among arbitrary changes
    /// counts for more once it is weighted up: the score falls.
    #[test]
    fn weighting_towards_the_better_supported_kind_lowers_the_score() {
        let (mut arbitrary, trusted) = example();
        let plain = {
            // The same supports with the mix of the real variants: no weighting.
            let even: Vec<Change> = arbitrary
                .iter()
                .enumerate()
                .map(|(i, a)| Change {
                    transition: i % 3 != 0,
                    ..*a
                })
                .collect();
            calibrate(&even, &trusted).unwrap()
        };
        // Transitions among the arbitrary changes ten times as well supported.
        for a in arbitrary.iter_mut().filter(|a| a.transition) {
            a.support = (a.support * 10.0).min(1.0);
        }
        let weighted = calibrate(&arbitrary, &trusted).unwrap();
        assert!(
            weighted.score(0.01) < plain.score(0.01),
            "{} {}",
            weighted.score(0.01),
            plain.score(0.01)
        );
    }

    /// Points that come in groups know less than as many independent
    /// ones: the interval of the score is wider.
    #[test]
    fn groups_widen_the_interval() {
        let (arbitrary, trusted) = example();
        let alone = |changes: &[Change]| -> Vec<Change> { changes.iter().enumerate().map(|(i, c)| Change { gene: i, ..*c }).collect() };
        // Real variants of one gene alike: each gene holds one stretch of support.
        let grouped: Vec<Change> = trusted.iter().enumerate().map(|(i, c)| Change { gene: i / 20, ..*c }).collect();
        let width = |c: &Calibration| {
            let (low, high) = c.interval(0.01);
            high / low
        };
        let independent = calibrate(&alone(&arbitrary), &alone(&trusted)).unwrap();
        let clustered = calibrate(&arbitrary, &grouped).unwrap();
        assert!((independent.score(0.01) - clustered.score(0.01)).abs() < 1e-9 * clustered.score(0.01));
        assert!(
            width(&clustered) > width(&independent),
            "{} {}",
            width(&clustered),
            width(&independent)
        );
    }

    /// The levels are recovered from what a calibration keeps: they
    /// equal a direct, weighted count of the two groups.
    #[test]
    fn levels_equal_a_direct_count() {
        let (arbitrary, trusted) = example();
        let c = calibrate(&arbitrary, &trusted).unwrap();
        for (level, (possible, real)) in c.levels().iter().enumerate() {
            let weighted: f64 = arbitrary
                .iter()
                .filter(|a| bin(a.support) == level)
                .map(|a| c.mix.weight(a.transition))
                .sum();
            assert!(
                (possible - weighted).abs() < 1e-6 * arbitrary.len() as f64,
                "level {level}: {possible} {weighted}"
            );
            assert_eq!(
                *real,
                trusted.iter().filter(|t| bin(t.support) == level).count() as u64,
                "level {level}"
            );
        }
    }

    #[test]
    fn score_rises_smoothly_with_support() {
        let (arbitrary, trusted) = example();
        let c = calibrate(&arbitrary, &trusted).unwrap();
        let supports = [0.0, 1e-6, 1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.5];
        let scores: Vec<f64> = supports.iter().map(|s| c.score(*s)).collect();
        assert!(scores.windows(2).all(|w| w[1] >= w[0]), "{scores:?}");
        // No jump at the edge of a level.
        assert!(c.score(0.0101) / c.score(0.0099) < 1.1);
        assert!(c.never < 0.1 && c.score(0.5) > 10.0);
        // The interval holds the score, and chance falls with support.
        let (low, high) = c.interval(0.01);
        assert!(low <= c.score(0.01) && c.score(0.01) <= high);
        assert_eq!(c.chance(0.0), 1.0);
        assert!(c.chance(0.05) < c.chance(0.001) && c.chance(0.001) < 0.5);
    }

    #[test]
    fn too_few_or_uninformative_variants_give_no_calibration() {
        let (arbitrary, trusted) = example();
        assert!(calibrate(&arbitrary, &trusted[..10]).is_none());
        // "Real" variants that are rarer than arbitrary changes: no rising curve.
        let rare: Vec<Change> = (0..100)
            .map(|i| Change {
                support: 10f64.powf(-6.0 + 2.0 * (i as f64 + 0.5) / 100.0),
                transition: i % 2 == 0,
                gene: i % 10,
            })
            .collect();
        assert!(calibrate(&arbitrary, &rare).is_none());
    }

    #[test]
    fn a_model_survives_writing_and_reading() {
        let (arbitrary, trusted) = example();
        let c = calibrate(&arbitrary, &trusted).unwrap();
        let again = parse(&c.format(), "test").unwrap();
        for s in [0.0, 2e-5, 0.004, 0.3] {
            assert!((c.score(s) - again.score(s)).abs() < 1e-9 * c.score(s));
            assert!((c.chance(s) - again.chance(s)).abs() < 1e-12);
        }
        assert_eq!(c.counts.arbitrary, again.counts.arbitrary);
        assert!((c.counts.arbitrary_seen - again.counts.arbitrary_seen).abs() < 1e-6);
        assert!((c.mix.trusted - again.mix.trusted).abs() < 1e-12 && (c.mix.arbitrary - again.mix.arbitrary).abs() < 1e-12);
        // Every possible change that was seen is counted once, in the
        // cell of its support, and the counts come back as written.
        let seen = arbitrary.iter().filter(|c| c.support > 0.0).count() as u32;
        assert_eq!(c.possible.iter().map(|[a, b]| a + b).sum::<u32>(), seen);
        assert_eq!(c.possible, again.possible);
        // A file of an earlier version has no such lines and still reads.
        let earlier: String = c
            .format()
            .lines()
            .filter(|l| !l.starts_with("possible"))
            .map(|l| format!("{l}\n"))
            .collect();
        assert!(parse(&earlier, "test").unwrap().possible.is_empty());
    }
}
