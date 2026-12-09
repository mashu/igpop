//! The two calibrations of a run as tables.

use super::num;
use crate::assess::{HaplotypeCheck, ScoreModel};
use crate::score;
use anyhow::Result;
use std::fmt::Write;

/// `score_levels.tsv`: the two groups counted per level of support, and
/// the score at the edges of each level. The score itself is the curve of
/// `score_model.tsv`; the levels are a ruler for reading it.
pub fn levels_table(model: &ScoreModel) -> Result<String> {
    let mut out = String::new();
    writeln!(
        out,
        "support\tarbitrary_changes\tarbitrary_fraction\ttrusted_variants\ttrusted_fraction\tratio_of_fractions\tscore_from\tscore_to\tscore_source"
    )?;
    let Some(calibration) = &model.calibration else { return Ok(out) };
    let levels = calibration.levels();
    let (na, nt) = (calibration.counts.arbitrary as f64, calibration.counts.trusted as f64);
    let fraction = |x: f64, n: f64| if n == 0.0 { ".".to_string() } else { format!("{:.5}", x / n) };
    for (i, (arbitrary, trusted)) in levels.iter().enumerate() {
        let trusted = *trusted as f64;
        let ratio = if na == 0.0 || nt == 0.0 || *arbitrary < 0.5 {
            ".".to_string()
        } else {
            format!("{:.3}", (trusted / nt) / (arbitrary / na))
        };
        let (from, to) = match i {
            0 => (calibration.never, calibration.never),
            _ => {
                let (low, high) = score::level_range(i);
                (calibration.score(low), calibration.score(high))
            }
        };
        writeln!(
            out,
            "{}\t{arbitrary:.0}\t{}\t{trusted}\t{}\t{ratio}\t{from:.3}\t{to:.3}\t{}",
            score::LABELS[i],
            fraction(*arbitrary, na),
            fraction(trusted, nt),
            model.source.as_str()
        )?;
    }
    Ok(out)
}

/// `score_points.tsv`: every single-base change the calibration of this
/// run was made from, one row each. Written on request: the fit can be
/// repeated from it, and examined.
pub fn points_table(model: &ScoreModel) -> Result<String> {
    let mut out = String::new();
    writeln!(out, "group\tgene\tcontig\tgenome_pos\treference_base\tbase\tkind\tweight\tsupport")?;
    let mix = model.calibration.as_ref().map(|c| c.mix);
    for point in &model.points {
        let (contig, (pos, reference, alt)) = &point.lookup;
        let weight = match (point.trusted, mix) {
            (false, Some(mix)) => mix.weight(point.change.transition),
            _ => 1.0,
        };
        writeln!(
            out,
            "{}\t{}\t{contig}\t{pos}\t{}\t{}\t{}\t{weight:.6}\t{}",
            if point.trusted { "trusted" } else { "arbitrary" },
            point.gene,
            String::from_utf8_lossy(reference),
            String::from_utf8_lossy(alt),
            if point.change.transition { "transition" } else { "transversion" },
            num(point.change.support),
        )?;
    }
    Ok(out)
}

/// `haplotype_calibration.tsv`: how often an arbitrary single-base change
/// of a real chromosome is itself found on at least so many chromosomes.
pub fn haplotype_table(check: &HaplotypeCheck, limit: f64) -> Result<String> {
    let mut out = String::new();
    writeln!(out, "chromosomes\tcoincidence\tsupports")?;
    if let Some(coincidence) = &check.coincidence {
        for count in [1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100, 200, 500, 1000] {
            let rate = coincidence.rate(count);
            let supports = if count >= 2 && rate <= limit { "yes" } else { "no" };
            writeln!(out, "{count}\t{}\t{supports}", num(rate))?;
        }
    }
    Ok(out)
}
