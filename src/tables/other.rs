//! `other_genes.tsv` and `other_genes.txt`: the alleles whose gene is in
//! question, on the gene they are placed on and on the other one.

use super::Table;
use crate::assess::{AlleleResult, Verdict};
use crate::locus::GenePair;
use crate::stats;
use std::fmt::Write;

/// One allele on two genes: as the run placed and judged it (`here`), and
/// placed on the other gene and judged by its own differences (`there`).
pub struct OtherGene<'a> {
    pub here: &'a AlleleResult<'a>,
    pub there: &'a AlleleResult<'a>,
    /// The reference of its gene, the allele, the reference of the other
    /// gene, base under base.
    pub linked: &'a [String; 3],
    /// Where the first row begins in the gene of the allele and the third
    /// in the other gene (see `locus::Elsewhere`).
    pub offsets: (i64, i64),
}

fn alignment_score(r: &AlleleResult) -> i32 {
    r.placed.placement.as_ref().map_or(0, |at| at.score)
}

fn alignment_score_text(r: &AlleleResult) -> String {
    r.placed.placement.as_ref().map_or(".".to_string(), |at| at.score.to_string())
}

fn identity(r: &AlleleResult) -> String {
    r.placed
        .placement
        .as_ref()
        .map_or(".".to_string(), |at| format!("{:.4}", at.identity))
}

fn unsupported(r: &AlleleResult) -> String {
    r.variants.iter().filter(|v| v.verdict != Verdict::Supported).count().to_string()
}

/// The lowest score among the differences of the allele.
fn weakest(r: &AlleleResult) -> String {
    r.variants
        .iter()
        .filter_map(|v| v.score)
        .min_by(|a, b| a.total_cmp(b))
        .map_or(".".to_string(), |x| format!("{x:.3}"))
}

fn chromosomes(r: &AlleleResult) -> String {
    r.haplotype
        .as_ref()
        .and_then(|h| h.exact.as_ref())
        .map_or(".".to_string(), |exact| stats::total(exact).ac.to_string())
}

/// Two columns of the same kind: for the gene of the run, and with
/// `other_` before the name for the other gene.
fn pair<'a>(table: Table<OtherGene<'a>>, name: &str, cell: fn(&AlleleResult) -> String) -> Table<OtherGene<'a>> {
    table
        .col(name, move |r: &OtherGene| cell(r.here))
        .col(&format!("other_{name}"), move |r: &OtherGene| cell(r.there))
}

/// `other_genes.tsv`: one row per allele whose gene is in question, or
/// that has no place and fits a gene.
pub fn other_genes_table<'a>() -> Table<OtherGene<'a>> {
    let mut table = Table::new()
        .col("allele_name", |r: &OtherGene| r.here.placed.allele.clone())
        .col("gene", |r: &OtherGene| r.here.placed.gene.clone())
        .col("other_gene", |r: &OtherGene| r.there.placed.gene.clone())
        .col("fits", |r: &OtherGene| {
            match alignment_score(r.there).cmp(&alignment_score(r.here)) {
                std::cmp::Ordering::Greater => "other_gene_better",
                std::cmp::Ordering::Equal => "equally",
                std::cmp::Ordering::Less => "own_gene_better",
            }
            .to_string()
        });
    table = pair(table, "locus_status", |r| r.placed.status.as_str().to_string());
    table = pair(table, "alignment_score", alignment_score_text);
    table = pair(table, "identity", identity);
    table = pair(table, "n_variants", |r| r.variants.len().to_string());
    table = pair(table, "unsupported", unsupported);
    table = pair(table, "min_score", weakest);
    table = pair(table, "verdict", |r| r.verdict.as_str().to_string());
    table = pair(table, "supported_by", |r| r.supported_by().to_string());
    table = pair(table, "hap_status", |r| r.hap_status().to_string());
    table = pair(table, "hap_exact", chromosomes);
    pair(table, "variants_str", |r| super::list(&r.ids(|_| true)))
}

/// `other_genes.txt`: the two references of every pair of genes under
/// each other, and each of these alleles between the references of its
/// two genes, base under base.
pub fn other_genes_text(rows: &[OtherGene], pairs: &[&GenePair]) -> String {
    let mut out = String::from(
        "# = two genes, and how many bases of the second lie before its row; then the first gene from its first base to its last and the second gene under it\n\
         # > allele, its gene, the other gene, and how many bases of each of the two genes lie before its row; then the reference of its gene, the allele, the reference of the other gene\n\
         # every block is read base under base, in the direction of the gene; - = no base\n",
    );
    for pair in pairs {
        let _ = writeln!(out, "={}\t{}\t{}", pair.genes.0, pair.genes.1, pair.offset);
        for row in &pair.rows {
            let _ = writeln!(out, "{row}");
        }
    }
    for r in rows {
        let _ = writeln!(
            out,
            ">{}\t{}\t{}\t{}\t{}",
            r.here.placed.allele, r.here.placed.gene, r.there.placed.gene, r.offsets.0, r.offsets.1
        );
        for row in r.linked {
            let _ = writeln!(out, "{row}");
        }
    }
    out
}
