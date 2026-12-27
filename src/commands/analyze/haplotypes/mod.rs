//! `analyze haplotypes`: the haplotypes of stretches of neighbouring
//! genes, estimated from the alleles every donor carries.
//!
//! Everything goes by one measure, how probable the cohort is ([`pool`]):
//! what the donors carry is sampled by it ([`sample`]), a run of genes is
//! built and pruned by it ([`mod@run`]), and the locus is cut into stretches
//! by it ([`mod@stretches`]). [`report`] works out once what there is to say
//! of every stretch, with the alleles that lie together ([`pairs`]) and
//! those that are inherited together ([`blocks`]); [`tables`] writes it.
//! [`same_gene`] looks at the alleles of one gene by themselves.

pub mod blocks;
pub mod cohort;
pub mod limits;
pub mod pairs;
pub mod pool;
pub mod report;
pub mod run;
pub mod same_gene;
pub mod sample;
pub mod site;
pub mod stretches;
mod tables;

use std::path::{Path, PathBuf};

use self::cohort::Gene;
pub use self::cohort::{carried, Carried};
pub use self::limits::Support;
use self::report::{reports, Locus, Report};
use self::same_gene::{of_one_gene, OneGene};
use self::stretches::stretches;
pub use self::stretches::Settings;
use super::joined::say_who_lacks_genes;
use super::results::{self, Needs};
use crate::error::Result;
use crate::frame::{format_float, round_digits, Frame};
use crate::io::inputs::{self, Input};
use crate::io::tsv::write_tsv;
use crate::logging::{counted, some_of};
use crate::seq::gene_of;
use crate::seq::locus::{along_loci, locus_in_name, Locus as AlongLocus, Order};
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

impl HaplotypesParams {
    /// The input is there with its columns, and no result is written over
    /// what is read or over another.
    fn check(&self) -> Result<()> {
        let mut checked = vec![Input::table(&self.input, "alleles found per donor")
            .columns(&[&self.case_column, &self.allele_column])];
        if let Some(order) = &self.gene_order {
            // A list of one gene looks like a header without rows.
            checked.push(Input::table(order, "order of the genes").may_be_empty());
        }
        inputs::check(&checked)?;
        let mut taken = vec![self.input.as_path()];
        taken.extend(self.gene_order.as_deref());
        let others = [&self.donors, &self.pairs, &self.same_gene, &self.blocks];
        for output in std::iter::once(&self.output).chain(others.into_iter().flatten()) {
            inputs::check_output(output, &taken)?;
            taken.push(output);
        }
        Ok(())
    }
}

/// The genes of the cohort, laid out along their loci and cut into
/// stretches.
fn loci(carried: &Carried, order: Option<&Order>, settings: &Settings) -> Vec<Locus> {
    let names: Vec<String> = carried.genes.keys().cloned().collect();
    let mut loci = Vec::new();
    for along in along_loci(&names, order) {
        if along.name.is_none() {
            say_which_stand_alone(&along.genes);
        }
        for (named, together) in looked_for_together(&along) {
            let donors = carried.donors_with_any(&together);
            say_who_is_left_out(named.as_deref(), &donors, carried);
            let genes = (together.iter()).map(|name| carried.genes[name].of_donors(&donors));
            let runs: Vec<Vec<Gene>> = match along.name {
                Some(_) => vec![genes.collect()],
                // Of these genes it is not known what lies beside what:
                // each stands alone.
                None => genes.map(|gene| vec![gene]).collect(),
            };
            loci.extend(runs.into_iter().map(|genes| Locus {
                name: along.name.clone(),
                donors: donors.clone(),
                stretches: stretches(&genes, settings),
                genes,
            }));
        }
    }
    loci
}

/// The genes that are looked for together in a donor, so that one who
/// shows none of them was not looked at, with the locus they are of: the
/// genes of a locus, and of those whose place is not known the ones whose
/// names begin with the same locus.
fn looked_for_together(along: &AlongLocus) -> Vec<(Option<String>, Vec<String>)> {
    if along.name.is_some() {
        return vec![(along.name.clone(), along.genes.clone())];
    }
    let mut groups: Vec<(Option<String>, Vec<String>)> = Vec::new();
    for gene in &along.genes {
        let named = locus_in_name(gene);
        match groups.iter_mut().find(|(locus, _)| *locus == named) {
            Some((_, genes)) => genes.push(gene.clone()),
            None => groups.push((named, vec![gene.clone()])),
        }
    }
    groups
}

/// Donors without any allele of a locus: most likely it was not looked
/// at in them, or their reads were too few.
fn say_who_is_left_out(locus: Option<&str>, donors: &[usize], carried: &Carried) {
    if donors.len() == carried.donors.len() {
        return;
    }
    let left_out = (carried.donors.iter().enumerate())
        .filter(|(at, _)| donors.binary_search(at).is_err())
        .map(|(_, donor)| donor);
    info!(
        "Left out of the haplotypes of {}: {} of {} donors, in whom none of these genes was found ({}). Either the genes were not looked for in them or their reads are too few, which says nothing of their chromosomes",
        locus.unwrap_or("the genes whose place is not known"),
        carried.donors.len() - donors.len(),
        carried.donors.len(),
        some_of(left_out, 5),
    );
}

fn say_which_stand_alone(genes: &[String]) {
    const NAMED: usize = 5;
    let more = if genes.len() > NAMED { ", ..." } else { "" };
    info!(
        "Genes whose place is not known: {} ({}{more}). Each stands alone; --gene-order gives their order",
        genes.len(),
        genes[..genes.len().min(NAMED)].join(", "),
    );
}

/// More than two alleles of a gene in a donor do not fit one allele on
/// each chromosome.
fn say_which_are_crowded(carried: &Carried) {
    let crowded = || {
        let genes = carried.genes.values();
        genes
            .map(|gene| (&gene.name, gene.crowded_donors()))
            .filter(|&(_, donors)| donors > 0)
    };
    if let Some((most, donors)) = crowded().max_by_key(|&(_, donors)| donors) {
        info!(
            "More than two alleles of a gene in a donor: {} genes, the most in {most} ({donors} donors). A chromosome is taken to have one allele of a gene, and two of the alleles are taken to be the two: where the gene is there twice on a chromosome, or a sequence is no allele, the haplotypes of its stretch are less sure",
            crowded().count(),
        );
    }
}

fn say_what_was_found(reports: &[Report<'_>], genes: usize, settings: &Settings) {
    let long: Vec<&Report> = reports.iter().filter(|of| of.genes.len() > 1).collect();
    let sizes = || long.iter().map(|of| of.genes.len());
    if let (Some(shortest), Some(longest)) = (sizes().min(), sizes().max()) {
        let shares = || long.iter().map(|of| of.stretch.accounted);
        let share = |share: f64| format_float(round_digits(share, 2));
        info!(
            "Stretches of two genes or more: {}, of {shortest} to {longest} genes, with {} of the {genes} genes. Haplotypes on {} chromosomes or more: {}; they account for {} to {} of the chromosomes of a stretch",
            long.len(),
            sizes().sum::<usize>(),
            settings.min_chromosomes,
            long.iter().map(|of| of.common(settings.min_chromosomes)).sum::<usize>(),
            share(shares().fold(f64::INFINITY, f64::min)),
            share(shares().fold(0.0, f64::max)),
        );
    } else {
        info!("Stretches of two genes or more: none. No two neighbouring genes come in a few versions together");
    }
    let unsettled = reports.iter().filter(|of| !of.stretch.run.settled).count();
    if unsettled > 0 {
        warn!(
            "The haplotypes did not settle in {} (stretch_settled is false there): samples of what the donors carry that were begun differently still disagreed about a donor after {} rounds, or a donor fitted more pairs of haplotypes than are followed. The cohort allows more than one reading there; take the numbers of such a stretch as approximate",
            counted(unsettled, "stretch", "stretches"),
            settings.effort.most,
        );
    }
}

/// Two alleles of one gene in the same donors: not what one allele on
/// each chromosome gives.
fn say_which_meet_too_often(pairs: &[OneGene<'_>]) {
    let often = || pairs.iter().filter(|pair| pair.more_than_chance());
    if let Some(clearest) = often().min_by(|x, y| x.p_value.total_cmp(&y.p_value)) {
        let (with_a, with_b, with_both) = clearest.donors;
        info!(
            "Two alleles of one gene in the same donors more often than chance brings about: {} pairs, the clearest {} and {} ({with_both} of the {} donors with the rarer one have both). Either the gene is there twice on a chromosome, or one of the two is no allele of it",
            often().count(),
            clearest.gene.name_of(clearest.states.0),
            clearest.gene.name_of(clearest.states.1),
            with_a.min(with_b),
        );
    }
}

/// Write a table and say so.
fn save(path: &Path, what: &str, table: &Frame) -> Result<()> {
    write_tsv(path, table)?;
    info!(
        "{what} saved to {} ({} rows)",
        path.display(),
        table.nrows()
    );
    Ok(())
}

/// Run the command.
pub fn run(params: &HaplotypesParams) -> Result<()> {
    params.check()?;
    let settings = &params.settings;
    let min_chromosomes = settings.min_chromosomes;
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
    let order = params.gene_order.as_deref().map(Order::read).transpose()?;
    say_which_are_crowded(&carried);
    // Said before the search, which such donors make long.
    say_who_lacks_genes(
        rows.iter().map(|row| (row.case.as_str(), gene_of(&row.allele))),
        "a gene that lacks was lost in the cells and not inherited: haplotypes without the genes next to the join are no haplotypes of these people, stretches come out too long, and the search takes much longer. Use DNA from blood or saliva for haplotypes, or leave these donors out",
    );

    let loci = loci(&carried, order.as_ref(), settings);
    let reports = reports(&loci, min_chromosomes);
    say_what_was_found(&reports, carried.genes.len(), settings);
    save(
        &params.output,
        "Haplotypes",
        &tables::haplotypes(&reports, min_chromosomes)?,
    )?;
    if let Some(path) = &params.donors {
        let table = tables::donors(&reports, &carried.donors)?;
        save(path, "The two haplotypes of every donor", &table)?;
    }
    if let Some(path) = &params.pairs {
        let table = tables::pairs(&reports, min_chromosomes)?;
        save(
            path,
            "The alleles that lie together on a chromosome, two at a time,",
            &table,
        )?;
    }
    info!(
        "Blocks of alleles that are inherited together, on {min_chromosomes} chromosomes or more: {}",
        reports.iter().map(|of| of.blocks.len()).sum::<usize>()
    );
    if let Some(path) = &params.blocks {
        save(path, "The blocks", &tables::blocks(&reports)?)?;
    }
    let one_gene = of_one_gene(loci.iter().flat_map(|locus| &locus.genes));
    say_which_meet_too_often(&one_gene);
    if let Some(path) = &params.same_gene {
        let table = tables::same_gene(&one_gene)?;
        save(
            path,
            "The alleles of one gene seen in the same donor",
            &table,
        )?;
    }
    Ok(())
}
