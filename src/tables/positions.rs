//! `positions.tsv`: every allele at every position it is judged at. These
//! are its own differences from the reference and, for every position
//! where another allele of its gene differs by one base, the reference
//! base it has there. Read by gene, the table is a grid: alleles down,
//! variable positions across, one judged base in every cell.

use super::{num, Table, VariantRow};

pub fn positions_table<'a>() -> Table<VariantRow<'a>> {
    type R<'a> = VariantRow<'a>;
    let text = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
    Table::new()
        .col("allele_name", |r: &R| r.allele.placed.allele.clone())
        .col("gene", |r: &R| r.allele.placed.gene.clone())
        .col("build", |r: &R| r.allele.build.to_string())
        .col("contig", |r: &R| r.allele.placed.contig().to_string())
        .col("genome_pos", |r: &R| r.called.key.0.to_string())
        .col("aln_pos", |r: &R| r.called.allele_pos.to_string())
        .col("strand", |r: &R| if r.called.reverse { "-" } else { "+" }.to_string())
        .col("rsid", |r: &R| r.v.rsid.clone())
        .col("carries", |r: &R| {
            if r.called.kind.is_reference() { "reference" } else { "difference" }.to_string()
        })
        .col("type", |r: &R| r.called.kind.as_str().to_string())
        .col("reference_bases", move |r: &R| text(&r.called.key.1))
        .col("allele_bases", move |r: &R| text(&r.called.key.2))
        .col("verdict", |r: &R| r.v.verdict.as_str().to_string())
        .col("filters", |r: &R| {
            if r.v.filters.is_empty() {
                ".".to_string()
            } else {
                r.v.filters.iter().map(|f| f.as_str()).collect::<Vec<_>>().join(",")
            }
        })
        .col("score", |r: &R| r.v.score.map_or(".".to_string(), |x| format!("{x:.3}")))
        .col("support", |r: &R| {
            if r.ev.reads(&r.v.lookup.0) {
                num(r.v.support)
            } else {
                ".".to_string()
            }
        })
        .col("support_from", |r: &R| r.v.support_from.clone().unwrap_or_else(|| ".".to_string()))
        .col("class", |r: &R| r.v.class.as_str().to_string())
        .col("data_show", |r: &R| r.v.shows.map_or(".".to_string(), |f| f.as_str().to_string()))
        .col("site_quality", |r: &R| r.v.site_quality())
}
