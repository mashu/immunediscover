//! `analyze haplotypes`: the haplotypes of stretches of neighbouring
//! genes, estimated from the alleles every donor carries.
//!
//! [`model`] estimates the haplotypes of a run of genes, [`stretches`]
//! decides where one stretch ends and the next begins, [`pairs`] reads
//! off the haplotypes what they say of two alleles at a time. This
//! module reads the table, lays the genes out along their loci and
//! writes the result.

pub mod blocks;
pub mod limits;
pub mod model;
pub mod pairs;
pub mod stretches;

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::PathBuf;

pub use self::limits::Support;
use self::limits::{Chromosomes, Probability};
use self::model::{Gene, State};
pub use self::stretches::Settings;
use self::stretches::{stretches, Stretch};
use super::results::{self, Needs, Row};
use crate::error::Result;
use crate::frame::{round_digits, Column, Frame};
use crate::io::inputs::{self, Input};
use crate::io::tsv::write_tsv;
use crate::logging::counted;
use crate::seq::gene_of;
use crate::seq::locus::{along_loci, Order};
use crate::{info, warn};

pub struct HaplotypesParams {
    pub input: PathBuf,
    pub output: PathBuf,
    /// Where to write the two haplotypes of every donor, if anywhere.
    pub donors: Option<PathBuf>,
    /// Where to write the alleles that lie together on a chromosome, two
    /// at a time, if anywhere.
    pub pairs: Option<PathBuf>,
    /// Where to write the alleles of one gene that are seen in the same
    /// donor, if anywhere.
    pub same_gene: Option<PathBuf>,
    /// Where to write the blocks, alleles that are inherited together,
    /// if anywhere.
    pub blocks: Option<PathBuf>,
    pub case_column: String,
    pub allele_column: String,
    /// A file with the order of the genes, where their names do not tell it.
    pub gene_order: Option<PathBuf>,
    pub settings: Settings,
}

/// What every donor carries, gene by gene.
pub struct Carried {
    pub donors: Vec<String>,
    /// By the name of the gene.
    pub genes: BTreeMap<String, Gene>,
}

/// What every donor carries, from the rows of a table with one row per
/// donor and allele.
pub fn carried(rows: &[Row]) -> Carried {
    let donors: Vec<String> = rows
        .iter()
        .map(|row| row.case.as_str())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .map(str::to_string)
        .collect();
    let donor_at: HashMap<&str, usize> = donors
        .iter()
        .enumerate()
        .map(|(at, donor)| (donor.as_str(), at))
        .collect();
    let mut alleles_of: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
    for row in rows {
        alleles_of
            .entry(gene_of(&row.allele))
            .or_default()
            .insert(&row.allele);
    }
    let mut genes: BTreeMap<String, Gene> = alleles_of
        .iter()
        .map(|(gene, alleles)| {
            (
                gene.to_string(),
                Gene {
                    name: gene.to_string(),
                    alleles: alleles.iter().map(|allele| allele.to_string()).collect(),
                    seen: vec![Vec::new(); donors.len()],
                },
            )
        })
        .collect();
    for row in rows {
        let Some(gene) = genes.get_mut(gene_of(&row.allele)) else {
            continue;
        };
        let Some(at) = gene.alleles.iter().position(|known| *known == row.allele) else {
            continue;
        };
        let (Some(&donor), Ok(state)) = (donor_at.get(row.case.as_str()), State::try_from(at + 1))
        else {
            continue;
        };
        let seen = &mut gene.seen[donor];
        if !seen.contains(&state) {
            seen.push(state);
            seen.sort_unstable();
        }
    }
    Carried { donors, genes }
}

/// The stretches of one locus, with the genes they are made of.
struct Found {
    locus: Option<String>,
    genes: Vec<Gene>,
    stretches: Vec<Stretch>,
}

/// One haplotype of a stretch, as it is written.
struct Listed {
    /// Its place among the haplotypes of the run.
    at: usize,
    chromosomes: Chromosomes,
    /// Its share of the chromosomes of the cohort: `chromosomes` of two
    /// for every donor.
    frequency: f64,
    /// Donors whose most likely pair has it.
    donors: usize,
    /// Those of them whose pair is sure.
    donors_sure: usize,
}

/// The most likely pair of haplotypes of a donor in a stretch.
struct Carries {
    a: usize,
    b: usize,
    probability: Probability,
}

/// The most likely pair of every donor of a stretch.
fn carries(stretch: &Stretch) -> Vec<Option<Carries>> {
    stretch
        .run
        .best_pairs()
        .into_iter()
        .map(|best| {
            best.map(|(pair, probability)| Carries {
                a: pair.a as usize,
                b: pair.b as usize,
                probability,
            })
        })
        .collect()
}

/// The haplotypes of a stretch that are written: the common ones, and
/// those of the most likely pair of some donor. The one on most
/// chromosomes first, as the chromosomes are written; of two on as many,
/// the one whose alleles come first.
fn listed(stretch: &Stretch, min_chromosomes: usize) -> Vec<Listed> {
    let run = &stretch.run;
    let mut donors = vec![0usize; run.haplotypes.len()];
    let mut sure = vec![0usize; run.haplotypes.len()];
    for pair in carries(stretch).into_iter().flatten() {
        let mut count = |at: usize| {
            donors[at] += 1;
            if pair.probability.sure() {
                sure[at] += 1;
            }
        };
        count(pair.a);
        if pair.b != pair.a {
            count(pair.b);
        }
    }
    let mut list: Vec<Listed> = (0..run.haplotypes.len())
        .map(|at| Listed {
            at,
            chromosomes: limits::chromosomes(run.chromosomes[at]),
            frequency: run.share(at),
            donors: donors[at],
            donors_sure: sure[at],
        })
        .filter(|haplotype| {
            haplotype.chromosomes.on_at_least(min_chromosomes) || haplotype.donors > 0
        })
        .collect();
    list.sort_by(|x, y| {
        y.chromosomes
            .value()
            .total_cmp(&x.chromosomes.value())
            .then_with(|| run.haplotypes[x.at].cmp(&run.haplotypes[y.at]))
    });
    list
}

/// One row per haplotype and gene.
fn haplotypes_frame(found: &[Found], settings: &Settings) -> Result<Frame> {
    let mut locus: Vec<&str> = Vec::new();
    let mut stretch_id: Vec<Option<i64>> = Vec::new();
    let mut stretch_genes: Vec<Option<i64>> = Vec::new();
    let mut stretch_accounted: Vec<Option<f64>> = Vec::new();
    let mut stretch_settled: Vec<bool> = Vec::new();
    let mut haplotype_id: Vec<Option<i64>> = Vec::new();
    let mut chromosomes: Vec<Option<f64>> = Vec::new();
    let mut frequency: Vec<Option<f64>> = Vec::new();
    let mut donors: Vec<Option<i64>> = Vec::new();
    let mut donors_sure: Vec<Option<i64>> = Vec::new();
    let mut support: Vec<&str> = Vec::new();
    let mut common: Vec<bool> = Vec::new();
    let mut gene: Vec<&str> = Vec::new();
    let mut gene_at: Vec<Option<i64>> = Vec::new();
    let mut allele: Vec<&str> = Vec::new();
    let mut id = 0;
    for one in found {
        for stretch in &one.stretches {
            id += 1;
            for (rank, haplotype) in listed(stretch, settings.min_chromosomes).iter().enumerate() {
                for (place, &state) in stretch.run.haplotypes[haplotype.at].iter().enumerate() {
                    let of = &one.genes[stretch.first + place];
                    locus.push(one.locus.as_deref().unwrap_or(""));
                    stretch_id.push(Some(id));
                    stretch_genes.push(Some((stretch.last - stretch.first + 1) as i64));
                    stretch_accounted.push(Some(round_digits(stretch.accounted, 3)));
                    stretch_settled.push(stretch.run.settled);
                    haplotype_id.push(Some(rank as i64 + 1));
                    chromosomes.push(Some(haplotype.chromosomes.value()));
                    frequency.push(Some(round_digits(haplotype.frequency, 4)));
                    donors.push(Some(haplotype.donors as i64));
                    donors_sure.push(Some(haplotype.donors_sure as i64));
                    support.push(Support::of(haplotype.donors_sure).word());
                    common.push(haplotype.chromosomes.on_at_least(settings.min_chromosomes));
                    gene.push(&of.name);
                    gene_at.push(Some((stretch.first + place) as i64 + 1));
                    allele.push(of.name_of(state));
                }
            }
        }
    }
    Frame::from_columns([
        ("locus", Column::from_strings(locus)),
        ("stretch_id", Column::Int(stretch_id)),
        ("stretch_genes", Column::Int(stretch_genes)),
        ("stretch_accounted", Column::Float(stretch_accounted)),
        ("stretch_settled", Column::from_bools(stretch_settled)),
        ("haplotype_id", Column::Int(haplotype_id)),
        ("chromosomes", Column::Float(chromosomes)),
        ("frequency", Column::Float(frequency)),
        ("donors", Column::Int(donors)),
        ("donors_sure", Column::Int(donors_sure)),
        ("support", Column::from_strings(support)),
        ("common", Column::from_bools(common)),
        ("gene", Column::from_strings(gene)),
        ("gene_at", Column::Int(gene_at)),
        ("allele", Column::from_strings(allele)),
    ])
}

/// One row per donor and stretch: its most likely two haplotypes.
fn donors_frame(found: &[Found], names: &[String], settings: &Settings) -> Result<Frame> {
    let mut case: Vec<&str> = Vec::new();
    let mut stretch_id: Vec<Option<i64>> = Vec::new();
    let mut first: Vec<Option<i64>> = Vec::new();
    let mut second: Vec<Option<i64>> = Vec::new();
    let mut probability: Vec<Option<f64>> = Vec::new();
    let mut missed: Vec<String> = Vec::new();
    let mut left_out: Vec<String> = Vec::new();
    let mut id = 0;
    for one in found {
        for stretch in &one.stretches {
            id += 1;
            let run = &stretch.run;
            let rank: HashMap<usize, i64> = listed(stretch, settings.min_chromosomes)
                .iter()
                .enumerate()
                .map(|(rank, haplotype)| (haplotype.at, rank as i64 + 1))
                .collect();
            for (donor, pair) in carries(stretch).into_iter().enumerate() {
                // Every donor has a most likely pair, and its haplotypes
                // are among those listed.
                let Some(pair) = pair else { continue };
                let (Some(&a), Some(&b)) = (rank.get(&pair.a), rank.get(&pair.b)) else {
                    continue;
                };
                let (mut not_seen, mut not_placed) = (Vec::new(), Vec::new());
                for (place, (&on_a, &on_b)) in run.haplotypes[pair.a]
                    .iter()
                    .zip(&run.haplotypes[pair.b])
                    .enumerate()
                {
                    let of = &one.genes[stretch.first + place];
                    let has = [on_a, on_b];
                    let seen = &of.seen[donor];
                    for (which, &state) in has.iter().enumerate() {
                        if state != 0 && !seen.contains(&state) && (which == 0 || has[0] != state) {
                            not_seen.push(of.name_of(state));
                        }
                    }
                    not_placed.extend(
                        seen.iter()
                            .filter(|state| !has.contains(state))
                            .map(|&state| of.name_of(state)),
                    );
                }
                case.push(&names[donor]);
                stretch_id.push(Some(id));
                first.push(Some(a.min(b)));
                second.push(Some(a.max(b)));
                probability.push(Some(pair.probability.value()));
                missed.push(not_seen.join(";"));
                left_out.push(not_placed.join(";"));
            }
        }
    }
    Frame::from_columns([
        ("case", Column::from_strings(case)),
        ("stretch_id", Column::Int(stretch_id)),
        ("haplotype_a", Column::Int(first)),
        ("haplotype_b", Column::Int(second)),
        ("probability", Column::Float(probability)),
        (
            "alleles_missed",
            Column::from_strings(missed.iter().map(String::as_str)),
        ),
        (
            "alleles_left_out",
            Column::from_strings(left_out.iter().map(String::as_str)),
        ),
    ])
}

/// Run the command.
pub fn run(params: &HaplotypesParams) -> Result<()> {
    let mut checked = vec![Input::table(&params.input, "alleles found per donor")
        .columns(&[&params.case_column, &params.allele_column])];
    if let Some(order) = &params.gene_order {
        checked.push(Input::table(order, "order of the genes"));
    }
    inputs::check(&checked)?;
    let mut read = vec![params.input.as_path()];
    read.extend(params.gene_order.as_deref());
    inputs::check_output(&params.output, &read)?;
    // No two results in one file.
    read.push(&params.output);
    for path in [
        &params.donors,
        &params.pairs,
        &params.same_gene,
        &params.blocks,
    ]
    .into_iter()
    .flatten()
    {
        inputs::check_output(path, &read)?;
        read.push(path);
    }
    info!(
        "Finding the haplotypes of stretches of neighbouring genes in {}",
        params.input.display()
    );
    let (_, rows) = results::read(
        &params.input,
        &Needs::names(&params.case_column, &params.allele_column),
    )?;
    let carried = carried(&rows);
    let alleles: usize = carried.genes.values().map(|gene| gene.alleles.len()).sum();
    info!(
        "Loaded {}: {}, {}, {}",
        counted(rows.len(), "row", "rows"),
        counted(carried.donors.len(), "donor", "donors"),
        counted(carried.genes.len(), "gene", "genes"),
        counted(alleles, "allele", "alleles"),
    );
    let order = match &params.gene_order {
        Some(path) => Some(Order::read(path)?),
        None => None,
    };
    let names: Vec<String> = carried.genes.keys().cloned().collect();
    let settings = &params.settings;

    // More than two alleles of a gene in a donor do not fit one allele on
    // each chromosome.
    let crowded: Vec<(&str, usize)> = carried
        .genes
        .values()
        .map(|gene| {
            (
                gene.name.as_str(),
                gene.seen.iter().filter(|seen| seen.len() > 2).count(),
            )
        })
        .filter(|(_, donors)| *donors > 0)
        .collect();
    if !crowded.is_empty() {
        let most = crowded
            .iter()
            .max_by_key(|(_, donors)| *donors)
            .expect("there is one");
        info!(
            "More than two alleles of a gene in a donor: {} genes, the most in {} ({} donors). A chromosome is taken to have one allele of a gene, and two of the alleles are taken to be the two: where the gene is there twice on a chromosome, or a sequence is no allele, the haplotypes of its stretch are less sure",
            crowded.len(),
            most.0,
            most.1,
        );
    }

    let mut found: Vec<Found> = Vec::new();
    for locus in along_loci(&names, order.as_ref()) {
        let genes: Vec<Gene> = locus
            .genes
            .iter()
            .map(|name| carried.genes[name].clone())
            .collect();
        match locus.name {
            Some(name) => {
                let stretches = stretches(&genes, settings);
                found.push(Found {
                    locus: Some(name),
                    genes,
                    stretches,
                });
            }
            // Of these genes it is not known what lies beside what: each
            // stands alone.
            None => {
                info!(
                    "Genes whose place is not known: {} ({}). Each stands alone; --gene-order gives their order",
                    genes.len(),
                    genes
                        .iter()
                        .take(5)
                        .map(|gene| gene.name.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                        + if genes.len() > 5 { ", ..." } else { "" },
                );
                for gene in genes {
                    let genes = vec![gene];
                    let stretches = stretches(&genes, settings);
                    found.push(Found {
                        locus: None,
                        genes,
                        stretches,
                    });
                }
            }
        }
    }

    let long: Vec<&Stretch> = found
        .iter()
        .flat_map(|one| &one.stretches)
        .filter(|stretch| stretch.last > stretch.first)
        .collect();
    if long.is_empty() {
        info!("Stretches of two genes or more: none. No two neighbouring genes come in a few versions together");
    } else {
        let sizes = long.iter().map(|stretch| stretch.last - stretch.first + 1);
        let common: usize = long
            .iter()
            .map(|stretch| {
                stretch
                    .run
                    .chromosomes
                    .iter()
                    .filter(|&&chromosomes| {
                        limits::chromosomes(chromosomes).on_at_least(settings.min_chromosomes)
                    })
                    .count()
            })
            .sum();
        let shares = long.iter().map(|stretch| stretch.accounted);
        info!(
            "Stretches of two genes or more: {}, of {} to {} genes, with {} of the {} genes. Haplotypes on {} chromosomes or more: {}; they account for {} to {} of the chromosomes of a stretch",
            long.len(),
            sizes.clone().min().expect("there is one"),
            sizes.clone().max().expect("there is one"),
            sizes.sum::<usize>(),
            carried.genes.len(),
            settings.min_chromosomes,
            common,
            crate::frame::format_float(round_digits(shares.clone().fold(f64::INFINITY, f64::min), 2)),
            crate::frame::format_float(round_digits(shares.fold(0.0, f64::max), 2)),
        );
    }

    // A fit that was stopped before it settled is said, here and in the
    // column stretch_settled.
    let unsettled: Vec<&Stretch> = found
        .iter()
        .flat_map(|one| &one.stretches)
        .filter(|stretch| !stretch.run.settled)
        .collect();
    if !unsettled.is_empty() {
        warn!(
            "The fit of the haplotypes did not settle in {} (stretch_settled is false there): after {} rounds its frequencies were still moving, or a donor fitted more than {} pairs of haplotypes worth following. The numbers of such a stretch are those of where the fit was stopped, and a longer fit could change them: take them as approximate",
            counted(unsettled.len(), "stretch", "stretches"),
            settings.effort.rounds,
            settings.effort.most_pairs,
        );
    }
    let frame = haplotypes_frame(&found, settings)?;
    write_tsv(&params.output, &frame)?;
    info!(
        "Haplotypes saved to {} ({} rows)",
        params.output.display(),
        frame.nrows()
    );
    if let Some(path) = &params.donors {
        let frame = donors_frame(&found, &carried.donors, settings)?;
        write_tsv(path, &frame)?;
        info!(
            "The two haplotypes of every donor saved to {} ({} rows)",
            path.display(),
            frame.nrows()
        );
    }
    if let Some(path) = &params.pairs {
        let frame = pairs::pairs_frame(&found, settings.min_chromosomes)?;
        write_tsv(path, &frame)?;
        info!(
            "The alleles that lie together on a chromosome, two at a time, saved to {} ({} rows)",
            path.display(),
            frame.nrows()
        );
    }

    // The alleles that are inherited together.
    let in_blocks: usize = found
        .iter()
        .flat_map(|one| {
            one.stretches
                .iter()
                .map(|stretch| blocks::blocks(stretch, &one.genes, settings.min_chromosomes).len())
        })
        .sum();
    info!(
        "Blocks of alleles that are inherited together, on {} chromosomes or more: {}",
        settings.min_chromosomes, in_blocks
    );
    if let Some(path) = &params.blocks {
        let frame = blocks::blocks_frame(&found, settings.min_chromosomes)?;
        write_tsv(path, &frame)?;
        info!(
            "The blocks saved to {} ({} rows)",
            path.display(),
            frame.nrows()
        );
    }

    // Two alleles of one gene in the same donors: not what one allele
    // on each chromosome gives.
    let genes: Vec<&Gene> = found.iter().flat_map(|one| &one.genes).collect();
    let one_gene = pairs::of_one_gene(&genes);
    let often: Vec<&pairs::OneGene> = one_gene
        .iter()
        .filter(|pair| pair.more_than_chance())
        .collect();
    if let Some(strongest) = often.iter().min_by(|x, y| x.q_value.total_cmp(&y.q_value)) {
        let gene = genes[strongest.gene];
        info!(
            "Two alleles of one gene in the same donors more often than chance brings about: {} pairs, the clearest {} and {} ({} of the {} donors with the rarer one have both). Either the gene is there twice on a chromosome, or one of the two is no allele of it",
            often.len(),
            gene.name_of(strongest.states.0),
            gene.name_of(strongest.states.1),
            strongest.donors.2,
            strongest.donors.0.min(strongest.donors.1),
        );
    }
    if let Some(path) = &params.same_gene {
        let frame = pairs::same_gene_frame(&genes, &one_gene)?;
        write_tsv(path, &frame)?;
        info!(
            "The alleles of one gene seen in the same donor saved to {} ({} rows)",
            path.display(),
            frame.nrows()
        );
    }
    Ok(())
}
