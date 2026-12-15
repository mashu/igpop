//! One run: place the alleles, read the population data, judge, and write
//! the tables and the report.

use crate::assess::{self, AlleleHaplotype, AlleleResult, HaplotypeCheck, ScoreModel, Yardstick};
use crate::config::Config;
use crate::evidence::{self, Evidence, Sources};
use crate::io::Coord;
use crate::locus::{self, Placed, Status};
use crate::plan::{BuildData, Plan, BY_SEQUENCE};
use crate::{align, fetch, io, net, note, par, report, search, tables};
use anyhow::{bail, Result};
use std::collections::{HashMap, HashSet};

/// The result of a run.
pub struct Output {
    /// (file name without the prefix, content), the report first.
    pub files: Vec<(&'static str, String)>,
    /// A few lines saying what happened.
    pub summary: Vec<String>,
    /// What limits how far the results can be relied on.
    pub warnings: Vec<String>,
}

/// The alleles judged on one genome build, with its loci and data.
struct Stage {
    build: String,
    windows: Vec<locus::Window>,
    placed: Vec<Placed>,
    /// The alleles whose gene is in question, placed on the other gene.
    elsewhere: Vec<locus::Elsewhere>,
    /// The pairs of genes these alleles are compared on.
    pairs: Vec<locus::GenePair>,
    sources: Sources,
}

/// A run in two halves, for programs that can download concurrently:
/// after `start` (loci and placement) they may fetch `downloads()` ahead,
/// before `finish` reads the population data and judges the alleles.
pub struct Session<'a> {
    config: &'a Config,
    coords_label: String,
    /// Genes that could not be placed because their coordinates are on a
    /// build that is not used in this run.
    elsewhere: HashMap<String, String>,
    /// Alleles placed by sequence because their gene is not in the
    /// coordinates table, with the gene their name gives.
    by_sequence: HashMap<String, String>,
    /// Alleles placed on the gene they fit better than the gene of their
    /// name (`remap`), with the gene of their name.
    /// The alleles `--remap` placed on another gene: the gene of their
    /// name, and whether the gene list has that gene.
    remapped: HashMap<String, (String, bool)>,
    /// The build that was asked for first, then any other build that holds
    /// genes the first one lacks.
    stages: Vec<Stage>,
}

/// One whole run.
pub fn run(config: &Config) -> Result<Output> {
    Session::start(config)?.finish()
}

impl<'a> Session<'a> {
    /// Step 1: loci and placement.
    pub fn start(config: &'a Config) -> Result<Self> {
        config.check()?;
        let (plan, mut aliases) = Plan::new(config)?;
        let Plan {
            builds,
            all_coords,
            coords_label,
            elsewhere,
        } = plan;
        let options = locus::PlaceOptions {
            min_identity: config.min_identity,
            paralog_check: config.paralog_check,
            scoring: align::Scoring::default(),
        };
        let alleles = io::parse_fasta(&config.alleles.content);
        if alleles.is_empty() {
            bail!("{} holds no FASTA records", config.alleles.name);
        }
        let on_main: HashSet<&str> = all_coords
            .iter()
            .filter(|c| c.build == builds[0])
            .map(|c| c.gene.as_str())
            .collect();
        // The genes of each build: all of the main build, and of any other
        // build those the main build lacks.
        let coords_of = |n: usize| -> Vec<io::Coord> {
            all_coords
                .iter()
                .filter(|c| c.build == builds[n] && (n == 0 || !on_main.contains(c.gene.as_str())))
                .cloned()
                .collect()
        };
        // An allele belongs to the first build that has its gene; one that
        // no build has stays with the main build.
        let home = |name: &str, aliases: &HashMap<String, String>| {
            (0..builds.len()).find(|n| coords_of(*n).iter().any(|c| c.gene == locus::gene_for(name, aliases)))
        };
        let homes: Vec<Option<usize>> = alleles.iter().map(|(name, _)| home(name, &aliases)).collect();
        let mut by_sequence: HashMap<String, String> = HashMap::new();
        let mut remapped: HashMap<String, (String, bool)> = HashMap::new();

        let mut stages = Vec::new();
        for (n, build) in builds.iter().enumerate() {
            let main = n == 0;
            let coords = coords_of(n);
            let members: Vec<(String, Vec<u8>)> = alleles
                .iter()
                .zip(&homes)
                .filter(|(_, home)| home.unwrap_or(0) == n)
                .map(|(allele, _)| allele.clone())
                .collect();
            if members.is_empty() && !main {
                continue;
            }
            let data = BuildData::new(config, build, main);
            let Some(reference) = data.reference else {
                bail!("no default reference for build '{build}'; give one");
            };
            note!("{build} reference: {reference}");
            let mut windows = locus::load_windows(coords, &mut io::Reference::open(&reference)?, config.flank)?;
            if main {
                // An allele whose gene is not in the table is looked for
                // first in the locus its name points to: where its gene
                // clearly lies, it goes there, under its own name. Only an
                // allele whose gene cannot be placed that way goes to the
                // gene of the table its sequence fits best, and not even
                // then if no place in the locus comes within 5% of it.
                let mut unknown: Vec<&(String, Vec<u8>)> = alleles
                    .iter()
                    .zip(&homes)
                    .filter(|((name, _), home)| home.is_none() && (config.place_unknown || locus::gene_for(name, &aliases) == BY_SEQUENCE))
                    .map(|(allele, _)| allele)
                    .collect();
                if !unknown.is_empty() && !search::loci(build).is_empty() {
                    note!(
                        "looking for the genes of {} alleles, which the gene list lacks, in their loci",
                        unknown.len()
                    );
                    let named: Vec<(String, Vec<u8>)> = unknown.iter().map(|a| (*a).clone()).collect();
                    let found = search::search(&named, build, &mut io::Reference::open(&reference)?)?;
                    let own: Vec<Coord> = found
                        .iter()
                        .filter(|f| f.outcome == search::Outcome::Placed && !windows.iter().any(|w| w.coord.gene == f.gene))
                        .map(|f| Coord {
                            gene: f.gene.clone(),
                            build: build.clone(),
                            contig: f.places[0].contig.clone(),
                            start: f.places[0].start,
                            end: f.places[0].end,
                            strand: f.places[0].strand,
                        })
                        .collect();
                    let placed: Vec<String> = own.iter().map(|c| c.gene.clone()).collect();
                    let absent: Vec<&str> = found
                        .iter()
                        .filter(|f| f.outcome == search::Outcome::NotFound)
                        .map(|f| f.gene.as_str())
                        .collect();
                    windows.extend(locus::load_windows(own, &mut io::Reference::open(&reference)?, config.flank)?);
                    for (name, _) in &unknown {
                        let gene = locus::gene_of(name);
                        if placed.iter().any(|g| g == gene) {
                            by_sequence.insert(name.clone(), gene.to_string());
                            aliases.insert(name.clone(), gene.to_string());
                        }
                    }
                    unknown.retain(|(name, _)| {
                        let gene = locus::gene_of(name);
                        !placed.iter().any(|g| g == gene) && !absent.contains(&gene)
                    });
                }
                if !unknown.is_empty() {
                    note!("finding the gene of {} alleles by sequence", unknown.len());
                }
                let found = par::map(&unknown, None, |(_, seq)| {
                    locus::best_locus(seq, &windows, &options.scoring).map(|(gene, _)| gene.to_string())
                });
                for (name, _) in &unknown {
                    by_sequence.insert(name.clone(), locus::gene_of(name).to_string());
                }
                for ((name, _), gene) in unknown.iter().zip(found) {
                    match gene {
                        Some(gene) => aliases.insert(name.clone(), gene),
                        None => by_sequence.remove(name),
                    };
                }
            }
            note!("aligning {} alleles to {} loci on {build}", members.len(), windows.len());
            let mut placed = locus::place_all(&members, &windows, &aliases, &options)?;
            if config.remap {
                // An allele that fits another gene better goes there, and
                // everything is placed again: the alleles of both genes
                // are judged together with the ones they now have.
                let better = locus::better_elsewhere(&members, &placed, &windows, &options)?;
                if !better.is_empty() {
                    note!("placing {} alleles on the gene their sequence fits better", better.len());
                    // Every allele by its own name: the table would otherwise
                    // send `X*01_S1` along with `X*01`.
                    let own: Vec<(String, String)> = placed.iter().map(|p| (p.allele.clone(), p.gene.clone())).collect();
                    aliases.extend(own);
                    for (name, gene) in better {
                        let named = locus::gene_for(&name, &aliases).to_string();
                        let listed = windows.iter().any(|w| w.coord.gene == named);
                        remapped.insert(name.clone(), (named, listed));
                        aliases.insert(name, gene);
                    }
                    placed = locus::place_all(&members, &windows, &aliases, &options)?;
                }
            }
            placed.sort_by(|a, b| a.allele.cmp(&b.allele));
            let compared = locus::elsewhere(&members, &placed, &windows, &options)?;
            stages.push(Stage {
                build: build.clone(),
                windows,
                placed,
                elsewhere: compared.alleles,
                pairs: compared.pairs,
                sources: data.sources,
            });
        }
        Ok(Session {
            config,
            coords_label,
            elsewhere,
            by_sequence,
            remapped,
            stages,
        })
    }

    /// The tabix-indexed files `finish` will read, with their regions.
    pub fn downloads(&self) -> Vec<evidence::Download> {
        let main = self.stages.first().map(|stage| stage.build.as_str());
        self.stages
            .iter()
            .flat_map(|stage| {
                // Two builds can read a source of the same name.
                let other = (Some(stage.build.as_str()) != main).then_some(&stage.build);
                let also: Vec<&Placed> = stage.elsewhere.iter().map(|e| &e.placed).collect();
                evidence::downloads(&stage.sources, &stage.windows, &stage.placed, &also)
                    .into_iter()
                    .map(move |download| evidence::Download {
                        title: match other {
                            Some(build) => format!("{} ({build})", download.title),
                            None => download.title,
                        },
                        ..download
                    })
            })
            .collect()
    }

    /// Steps 2 to 4: population evidence, assessment, tables and report.
    pub fn finish(self) -> Result<Output> {
        let Session {
            config,
            coords_label,
            elsewhere,
            by_sequence,
            remapped,
            stages,
        } = self;
        let cache = fetch::Cache(config.cache_dir.as_deref());
        // Step 2: the population data of each build, and its haplotype check.
        struct Loaded {
            build: String,
            windows: Vec<locus::Window>,
            placed: Vec<Placed>,
            elsewhere: Vec<locus::Elsewhere>,
            pairs: Vec<locus::GenePair>,
            ev: Evidence,
        }
        let mut loaded = Vec::new();
        for stage in stages {
            let also: Vec<&Placed> = stage.elsewhere.iter().map(|e| &e.placed).collect();
            let ev = Evidence::load(stage.sources, &stage.windows, &stage.placed, &also, cache)?;
            loaded.push(Loaded {
                build: stage.build,
                windows: stage.windows,
                placed: stage.placed,
                elsewhere: stage.elsewhere,
                pairs: stage.pairs,
                ev,
            });
        }
        let checks: Vec<HaplotypeCheck> = loaded.iter().map(|l| HaplotypeCheck::new(&l.ev, &l.windows, &l.placed)).collect();
        let main = &loaded[0];
        let (build, ev, windows, placed, haplotypes) = (&main.build, &main.ev, &main.windows, &main.placed, &checks[0]);

        // Step 3: calibration and assessment.
        let trusted_names: Option<HashSet<&str>> = config.trusted.as_ref().map(|text| io::names(text).collect());
        let is_trusted = |p: &Placed| match &trusted_names {
            Some(names) => names.contains(p.allele.as_str()),
            None => !p.allele.contains(&config.candidate_marker),
        };
        // The haplotype check comes first: it also tells which alleles are
        // real beyond the named trusted ones.
        let checked: Vec<Vec<AlleleHaplotype>> = loaded
            .iter()
            .zip(&checks)
            .map(|(l, check)| {
                l.placed
                    .iter()
                    .enumerate()
                    .map(|(i, p)| check.of(i, p.variants.len(), config.limits.coincidence))
                    .collect()
            })
            .collect();
        // The yardstick for the score: alleles of the main build, cleanly
        // placed where every source was read, that are named as trusted or
        // whose two or more differences are established together as a
        // haplotype. Other builds have other data and do not calibrate.
        let yardstick: Vec<Yardstick> = placed
            .iter()
            .zip(&checked[0])
            .map(|(p, haplotype)| match p.status {
                Status::Ok if !ev.reads(p.contig()) => Yardstick::No,
                Status::Ok if is_trusted(p) => Yardstick::Named,
                Status::Ok if haplotype.support.is_some() && p.variants.len() >= 2 => Yardstick::Haplotype,
                _ => Yardstick::No,
            })
            .collect();
        let calibrating: Vec<(&Placed, Yardstick)> = placed
            .iter()
            .zip(&yardstick)
            .filter(|(_, y)| **y != Yardstick::No)
            .map(|(p, y)| (p, *y))
            .collect();
        let calibration = config.calibration.as_ref().map(|t| (t.content.as_str(), t.name.as_str()));
        let model = ScoreModel::new(ev, windows, &calibrating, calibration)?;
        if model.calibration.is_some() {
            note!("score: calibrated from {}", model.description.replace('`', ""));
        }
        // Every allele is judged with the data of its build and the score
        // of the main build.
        let mut results: Vec<(usize, AlleleResult)> = Vec::new();
        for (n, (l, haplotypes)) in loaded.iter().zip(checked).enumerate() {
            let judge = assess::Judge {
                ev: &l.ev,
                model: &model,
                limits: &config.limits,
            };
            for (i, (p, haplotype)) in l.placed.iter().zip(haplotypes).enumerate() {
                let marked = if n == 0 { yardstick[i] } else { Yardstick::No };
                let other_build = elsewhere.get(&p.gene).map(String::as_str);
                let mut result = assess::assess_allele(&judge, p, &l.build, is_trusted(p), marked, haplotype, other_build);
                if n > 0 {
                    result.notes.insert(
                        0,
                        format!(
                            "gene absent from {build}: judged on {} with {}",
                            l.build,
                            l.ev.datasets
                                .iter()
                                .map(|counted| counted.dataset.name)
                                .collect::<Vec<_>>()
                                .join(" and ")
                        ),
                    );
                } else if p.placement.is_some() && !evidence::whole_chromosome(p.contig()) {
                    result.notes.insert(
                        0,
                        format!(
                            "gene on {}, which is not part of a chromosome: no population data are read for it",
                            p.contig()
                        ),
                    );
                }
                if let Some((named, listed)) = remapped.get(&p.allele) {
                    result.notes.insert(
                        0,
                        if *listed {
                            format!(
                                "placed on {}: its sequence fits that gene better than {named}, the gene of its name",
                                p.gene
                            )
                        } else {
                            format!(
                                "placed on {}, the gene its sequence fits best: {named}, the gene of its name, is not in the gene list",
                                p.gene
                            )
                        },
                    );
                }
                if let Some(named) = by_sequence.get(&p.allele) {
                    result.notes.insert(
                        0,
                        if *named == p.gene {
                            format!("gene {named} is not in the gene list: placed where it lies, found by its sequence in its locus")
                        } else {
                            format!(
                                "gene {named} is not in the gene list: placed on {} because its sequence fits that gene best",
                                p.gene
                            )
                        },
                    );
                }
                results.push((n, result));
            }
        }
        // The alleles whose gene is in question, judged on the other gene
        // by their own differences and their whole sequence there.
        let mut others: Vec<(AlleleResult, &locus::Elsewhere)> = Vec::new();
        for (l, check) in loaded.iter().zip(&checks) {
            let judge = assess::Judge {
                ev: &l.ev,
                model: &model,
                limits: &config.limits,
            };
            for e in &l.elsewhere {
                let haplotype = check.elsewhere(&l.ev, &e.placed, config.limits.coincidence);
                let result = assess::assess_allele(&judge, &e.placed, &l.build, is_trusted(&e.placed), Yardstick::No, haplotype, None);
                others.push((result, e));
            }
        }
        others.sort_by(|a, b| a.0.placed.allele.cmp(&b.0.placed.allele));
        results.sort_by(|a, b| a.1.placed.allele.cmp(&b.1.placed.allele));
        let stage_of: Vec<usize> = results.iter().map(|(n, _)| *n).collect();
        let results: Vec<AlleleResult> = results.into_iter().map(|(_, r)| r).collect();

        // Step 4: tables and report.
        let rows = |reference: bool| -> Vec<tables::VariantRow> {
            results
                .iter()
                .zip(&stage_of)
                .flat_map(|(allele, n)| {
                    let ev = &loaded[*n].ev;
                    let (judged, called) = match reference {
                        true => (&allele.reference, &allele.placed.reference),
                        false => (&allele.variants, &allele.placed.variants),
                    };
                    judged
                        .iter()
                        .zip(called)
                        .map(move |(v, called)| tables::VariantRow { ev, allele, called, v })
                })
                .collect()
        };
        let variant_rows = rows(false);
        // Every judged base, allele by allele: its differences, then the
        // reference bases at the other variable positions of its gene.
        let mut position_rows = rows(false);
        position_rows.extend(rows(true));
        position_rows.sort_by(|a, b| (&a.allele.placed.allele, a.called.allele_pos).cmp(&(&b.allele.placed.allele, b.called.allele_pos)));
        let placements: Vec<tables::PlacedRow> = results
            .iter()
            .map(|r| tables::PlacedRow {
                build: r.build,
                placed: r.placed,
            })
            .collect();
        let mut alignments = tables::alignments_legend();
        for l in &loaded {
            alignments.push_str(&tables::alignments_text(&l.build, &l.windows, &l.placed)?);
        }
        let (requests, bytes) = net::totals();
        let summary_input = report::Input {
            prefix: &config.prefix,
            build,
            other_builds: loaded[1..].iter().map(|l| (l.build.as_str(), &l.ev, l.placed.len())).collect(),
            alleles: config.alleles.name.clone(),
            coords: coords_label,
            limits: &config.limits,
            results: &results,
            ev,
            model: &model,
            haplotypes,
            requests,
            bytes,
        };
        // The population data behind the verdicts: each judged base once,
        // however many alleles carry it.
        let mut listed: HashSet<(usize, &crate::variant::Lookup)> = HashSet::new();
        let sites: Vec<tables::Site> = results
            .iter()
            .zip(&stage_of)
            .flat_map(|(allele, n)| allele.judged().map(move |v| (*n, allele.build, v)))
            .filter(|(n, _, v)| listed.insert((*n, &v.lookup)))
            .map(|(n, build, v)| tables::Site {
                build,
                ev: &loaded[n].ev,
                lookup: &v.lookup,
                rsid: &v.rsid,
            })
            .collect();
        let population_rows: Vec<tables::PopulationRow> = sites.iter().flat_map(tables::PopulationRow::of).collect();
        let quality_rows: Vec<tables::QualityRow> = sites.iter().flat_map(tables::QualityRow::of).collect();
        let dataset_rows: Vec<tables::DatasetRow> = loaded.iter().flat_map(|l| tables::DatasetRow::of(&l.build, &l.ev)).collect();
        // The final table: the alleles that pass, and whatever the user
        // decided by name.
        let by_hand = config.by_hand()?;
        let in_final = |r: &AlleleResult| by_hand.get(r.placed.allele.as_str()).copied().unwrap_or(r.verdict.passes());
        let final_names: HashSet<&str> = results.iter().filter(|r| in_final(r)).map(|r| r.placed.allele.as_str()).collect();
        let final_fasta: String = io::fasta_records(&config.alleles.content)
            .into_iter()
            .filter(|(name, _)| final_names.contains(name))
            .map(|(_, record)| {
                if record.ends_with('\n') {
                    record.to_string()
                } else {
                    format!("{record}\n")
                }
            })
            .collect();
        let alleles_table = tables::alleles_table();
        let mut files = vec![
            ("report.md", report::render(&summary_input)),
            ("final.tsv", alleles_table.render(results.iter().filter(|r| in_final(r)))),
            ("final.fasta", final_fasta),
            ("alleles.tsv", alleles_table.render(&results)),
            ("variants.tsv", tables::variants_table().render(&variant_rows)),
            ("positions.tsv", tables::positions_table().render(&position_rows)),
            ("populations.tsv", tables::populations_table().render(&population_rows)),
            ("site_quality.tsv", tables::quality_table().render(&quality_rows)),
            ("datasets.tsv", tables::datasets_table().render(&dataset_rows)),
            ("alignments.tsv", tables::alignments_table().render(&placements)),
            ("alignments.txt", alignments),
        ];
        if let Some(calibration) = &model.calibration {
            files.push(("score_levels.tsv", tables::levels_table(&model)?));
            files.push(("score_model.tsv", calibration.format()));
        }
        // The table of the comparison is written even when it is empty:
        // it then says that no allele has another gene to be shown on.
        let here: HashMap<&str, &AlleleResult> = results.iter().map(|r| (r.placed.allele.as_str(), r)).collect();
        let rows: Vec<tables::OtherGene> = others
            .iter()
            .map(|(there, e)| tables::OtherGene {
                here: here[there.placed.allele.as_str()],
                there,
                linked: &e.linked,
                offsets: e.offsets,
            })
            .collect();
        files.push(("other_genes.tsv", tables::other_genes_table().render(&rows)));
        if !rows.is_empty() {
            let pairs: Vec<&locus::GenePair> = loaded.iter().flat_map(|l| &l.pairs).collect();
            files.push(("other_genes.txt", tables::other_genes_text(&rows, &pairs)));
        }
        if config.score_points && !model.points.is_empty() {
            files.push(("score_points.tsv", tables::points_table(&model)?));
        }
        if haplotypes.coincidence.is_some() {
            files.push((
                "haplotype_calibration.tsv",
                tables::haplotype_table(haplotypes, config.limits.coincidence)?,
            ));
        }

        let mut summary = Vec::new();
        if requests > 0 {
            summary.push(format!("downloaded {:.2} MB in {requests} requests", bytes as f64 / 1e6));
        }
        let count = |status: Status| results.iter().filter(|r| r.placed.status == status).count();
        summary.push(format!(
            "{} alleles: {}",
            results.len(),
            Status::ALL
                .iter()
                .map(|s| format!("{} {}", count(*s), s.as_str()))
                .collect::<Vec<_>>()
                .join(", ")
        ));
        let tally: Vec<String> = report::VERDICTS
            .iter()
            .map(|v| (v, results.iter().filter(|r| r.verdict == *v).count()))
            .filter(|(_, k)| *k > 0)
            .map(|(v, k)| format!("{k} {}", v.as_str()))
            .collect();
        summary.push(format!("verdicts: {}", tally.join(", ")));
        if !remapped.is_empty() {
            summary.push(format!(
                "{} alleles placed on the gene their sequence fits better than the gene of their name",
                remapped.len()
            ));
        }
        // The alleles compared on a second gene, by what is in question.
        let placed_here = |name: &str| results.iter().find(|r| r.placed.allele == name).map(|r| r.placed);
        let score = |p: &Placed| p.placement.as_ref().map_or(0, |at| at.score);
        let count = |wanted: &dyn Fn(&Placed, &Placed) -> bool| {
            others
                .iter()
                .filter(|(there, _)| placed_here(&there.placed.allele).is_some_and(|here| wanted(here, there.placed)))
                .count()
        };
        let clean = |p: &Placed| matches!(p.status, Status::Ok | Status::AmbiguousLocus);
        let (better, equally) = (
            count(&|here, there| clean(here) && score(there) > score(here)),
            count(&|here, there| clean(here) && score(there) == score(here)),
        );
        if better + equally > 0 {
            summary.push(format!(
                "{better} alleles fit another gene better than their own and {equally} equally well: compared on both genes in other_genes.tsv"
            ));
        }
        let homeless = count(&|here, there| !clean(here) && there.status != Status::LowIdentity);
        if homeless > 0 {
            summary.push(format!(
                "{homeless} alleles that could not be placed fit a gene of the list: see other_genes.tsv"
            ));
        }
        let moved = |to: bool| results.iter().filter(|r| in_final(r) == to && r.verdict.passes() != to).count();
        let hand = match (moved(true), moved(false)) {
            (0, 0) => String::new(),
            (put_in, left_out) => format!(" ({put_in} put in and {left_out} left out by name)"),
        };
        summary.push(format!("final table: {} of {} alleles{hand}", final_names.len(), results.len()));
        Ok(Output {
            files,
            summary,
            warnings: report::warnings(&summary_input),
        })
    }
}
