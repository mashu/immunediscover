//! Where genes lie along their locus: as a file says, or as far as their
//! names tell.
//!
//! The program has no map of any locus. The names of immunoglobulin V
//! genes carry their place, though: the number after the hyphen counts
//! the genes from the constant end of the locus (IGHV6-1 is the V gene
//! nearest to the D genes, IGHV3-74 one of the farthest). T cell receptor
//! V genes are numbered by family along the locus, D and J genes in their
//! order. Genes found later were named after a neighbour (IGHV3-30-3
//! lies beside IGHV3-30); the two names that mislead are listed below.
//! For a species or a locus whose names do not tell the order, a file
//! gives it.

use std::cmp::Ordering;
use std::collections::HashMap;
use std::path::Path;

use crate::error::{Error, Result};
use crate::seq::gene_of;

/// Genes of the heavy chain locus that do not lie where their number says.
const MOVED: [(&str, f64); 2] = [
    // In the stretch some chromosomes carry in place of IGHV3-9 and IGHV1-8.
    ("IGHV3-64D", 10.2),
    // In the stretch some chromosomes carry between IGHV4-39 and IGHV3-38.
    ("IGHV3-43D", 38.25),
];

/// The place of a gene: its locus, and a key by which the genes of a
/// locus sort along the chromosome, from the V genes farthest from the
/// constant genes to the J genes.
#[derive(Debug, Clone, PartialEq)]
pub struct Place {
    pub locus: String,
    pub key: Vec<f64>,
}

/// A number at the start of `text`, and what follows it.
fn number(text: &str) -> Option<(f64, &str)> {
    let end = text
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(text.len());
    if end == 0 {
        return None;
    }
    Some((text[..end].parse().ok()?, &text[end..]))
}

/// `text` without `mark` at its start, and whether it was there.
fn without<'a>(text: &'a str, mark: &str) -> (&'a str, bool) {
    match text.strip_prefix(mark) {
        Some(rest) => (rest, true),
        None => (text, false),
    }
}

/// The place the name of a gene tells, or `None` when it tells none.
pub fn place_of(name: &str) -> Option<Place> {
    let gene = gene_of(name);
    if gene.contains("/OR") || gene.len() < 4 || !gene.is_char_boundary(4) {
        return None;
    }
    let (locus, rest) = gene.split_at(3);
    if !(locus.starts_with("IG") || locus.starts_with("TR"))
        || !locus.as_bytes()[2].is_ascii_uppercase()
    {
        return None;
    }
    let segment = match rest.as_bytes()[0] {
        b'V' => 0.0,
        b'D' => 1.0,
        b'J' => 2.0,
        b'C' => 3.0,
        _ => return None,
    };
    let rest = &rest[1..];
    let at = |key: &[f64]| {
        let mut whole = vec![segment];
        whole.extend_from_slice(key);
        Some(Place {
            locus: locus.to_string(),
            key: whole,
        })
    };
    let immunoglobulin = locus.starts_with("IG");

    if segment == 0.0 && immunoglobulin {
        // family, D for the far copy of the kappa locus, place, a later
        // neighbour, D for a second copy: 3-23, 1D-39, 3-30-3, 1-69D.
        let (family, rest) = number(rest)?;
        let (rest, far) = without(rest, "D");
        let rest = rest.strip_prefix('-')?;
        let (place, rest) = number(rest)?;
        let (beside, rest) = match rest.strip_prefix('-') {
            Some(rest) => number(rest)?,
            None => (0.0, rest),
        };
        let (rest, second) = without(rest, "D");
        if !rest.is_empty() {
            return None;
        }
        let place = MOVED
            .iter()
            .find(|(moved, _)| *moved == gene)
            .map(|(_, place)| *place)
            .unwrap_or(place + beside / 100.0 + if second { 0.005 } else { 0.0 });
        // The far kappa genes are a mirrored copy of the near ones: they
        // come first, from the lowest number to the highest.
        if locus == "IGK" && far {
            return at(&[0.0, place, family]);
        }
        return at(&[1.0, -place, family]);
    }
    if segment == 1.0 && immunoglobulin {
        // IGHD3-10: the tenth D gene.
        if let Some((family, rest)) = number(rest) {
            if let Some((place, _)) = rest.strip_prefix('-').and_then(number) {
                return at(&[place, family]);
            }
        }
    }
    // T cell receptor genes, and J genes: numbered along the locus.
    let (first, rest) = number(rest)?;
    let second = rest
        .strip_prefix('-')
        .and_then(number)
        .map_or(0.0, |(second, _)| second);
    at(&[first, second])
}

fn compare_keys(a: &[f64], b: &[f64]) -> Ordering {
    for i in 0..a.len().max(b.len()) {
        let (x, y) = (
            a.get(i).copied().unwrap_or(0.0),
            b.get(i).copied().unwrap_or(0.0),
        );
        if x != y {
            return x.total_cmp(&y);
        }
    }
    Ordering::Equal
}

/// Names in the order a reader expects: numbers by their value.
fn by_name(a: &str, b: &str) -> Ordering {
    let (mut a, mut b) = (a, b);
    loop {
        match (number(a), number(b)) {
            (Some((x, rest_a)), Some((y, rest_b))) => {
                if x != y {
                    return x.total_cmp(&y);
                }
                (a, b) = (rest_a, rest_b);
            }
            _ => match (a.chars().next(), b.chars().next()) {
                (None, None) => return Ordering::Equal,
                (None, Some(_)) => return Ordering::Less,
                (Some(_), None) => return Ordering::Greater,
                (Some(x), Some(y)) => {
                    if x != y {
                        return x.cmp(&y);
                    }
                    (a, b) = (&a[x.len_utf8()..], &b[y.len_utf8()..]);
                }
            },
        }
    }
}

/// The order of genes a file gives.
///
/// The file names one gene per line, in their order along the chromosome.
/// It may be a table (tab or comma between the columns) whose first
/// column holds the genes; a column `locus` names the locus of each gene,
/// and genes of one locus stay together in the order of the file. Without
/// that column the locus is read from the name (`IGH` of `IGHV1-2`), and
/// genes whose names tell none are one locus, named "locus". A first line
/// `gene` is a heading; empty lines and lines that begin with `#` are
/// skipped. An allele (`IGHV1-2*02`) stands for its gene. A gene named
/// twice keeps its first place.
#[derive(Debug, Default)]
pub struct Order {
    places: HashMap<String, Place>,
}

impl Order {
    pub fn read(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
        let order = Self::from_text(&text);
        if order.places.is_empty() {
            return Err(Error::invalid(format!(
                "{} names no genes: give one gene per line, in their order along the chromosome",
                path.display()
            )));
        }
        Ok(order)
    }

    pub fn from_text(text: &str) -> Self {
        let mut rows: Vec<Vec<&str>> = text
            .lines()
            .map(str::trim)
            .filter(|line| !line.is_empty() && !line.starts_with('#'))
            .map(|line| line.split(['\t', ',']).map(str::trim).collect())
            .collect();
        let mut locus_at = None;
        if rows
            .first()
            .is_some_and(|row| row[0].eq_ignore_ascii_case("gene"))
        {
            let heading = rows.remove(0);
            locus_at = heading
                .iter()
                .position(|cell| cell.eq_ignore_ascii_case("locus"))
                .filter(|&at| at > 0);
        }
        let mut places = HashMap::new();
        for (rank, cells) in rows.iter().enumerate() {
            let gene = gene_of(cells[0]);
            if gene.is_empty() || places.contains_key(gene) {
                continue;
            }
            let named = (gene.len() >= 4
                && gene.is_char_boundary(3)
                && (gene[..2].eq_ignore_ascii_case("IG") || gene[..2].eq_ignore_ascii_case("TR"))
                && gene.as_bytes()[2].is_ascii_alphabetic()
                && matches!(
                    gene.as_bytes()[3].to_ascii_uppercase(),
                    b'V' | b'D' | b'J' | b'C'
                ))
            .then(|| gene[..3].to_ascii_uppercase());
            let locus = locus_at
                .and_then(|at| cells.get(at).copied())
                .filter(|cell| !cell.is_empty())
                .map(str::to_string)
                .or(named)
                .unwrap_or_else(|| "locus".to_string());
            places.insert(
                gene.to_string(),
                Place {
                    locus,
                    key: vec![rank as f64],
                },
            );
        }
        Order { places }
    }
}

/// The genes of one locus, in their order along the chromosome. The
/// genes whose place is not known are under the locus `None`, in the
/// order of their names: of them it is not known what lies beside what.
#[derive(Debug, PartialEq)]
pub struct Locus {
    pub name: Option<String>,
    pub genes: Vec<String>,
}

/// A gene with the key of its place.
type Keyed<'a> = (&'a str, Vec<f64>);

/// Lay genes out along their loci. With `order` the genes stand as the
/// file has them, the loci in the order of their first gene, and genes
/// the file does not name come last, under the locus `None`. Without it
/// the names are read, the loci stand in the order of their names, and
/// genes whose names tell no place come last.
pub fn along_loci(genes: &[String], order: Option<&Order>) -> Vec<Locus> {
    let mut loci: Vec<(String, Vec<Keyed>)> = Vec::new();
    let mut unplaced: Vec<&str> = Vec::new();
    let mut seen: Vec<&str> = Vec::new();
    for gene in genes {
        if seen.contains(&gene.as_str()) {
            continue;
        }
        seen.push(gene);
        let place = match order {
            Some(order) => order.places.get(gene.as_str()).cloned(),
            None => place_of(gene),
        };
        match place {
            None => unplaced.push(gene),
            Some(place) => match loci.iter_mut().find(|(locus, _)| *locus == place.locus) {
                Some((_, list)) => list.push((gene, place.key)),
                None => loci.push((place.locus, vec![(gene.as_str(), place.key)])),
            },
        }
    }
    let first = |list: &[Keyed]| {
        list.iter()
            .map(|(_, key)| key[0])
            .fold(f64::INFINITY, f64::min)
    };
    loci.sort_by(|(a, list_a), (b, list_b)| match order {
        Some(_) => first(list_a).total_cmp(&first(list_b)),
        None => a.cmp(b),
    });
    let mut laid: Vec<Locus> = loci
        .into_iter()
        .map(|(locus, mut list)| {
            list.sort_by(|(a, key_a), (b, key_b)| compare_keys(key_a, key_b).then(by_name(a, b)));
            Locus {
                name: Some(locus),
                genes: list.into_iter().map(|(gene, _)| gene.to_string()).collect(),
            }
        })
        .collect();
    if !unplaced.is_empty() {
        unplaced.sort_by(|a, b| by_name(a, b));
        laid.push(Locus {
            name: None,
            genes: unplaced.into_iter().map(str::to_string).collect(),
        });
    }
    laid
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names(genes: &[&str]) -> Vec<String> {
        genes.iter().map(|gene| gene.to_string()).collect()
    }

    #[test]
    fn heavy_chain_v_genes_run_from_the_far_end_to_the_d_genes() {
        let laid = along_loci(
            &names(&[
                "IGHV1-2",
                "IGHV3-30-3",
                "IGHV6-1",
                "IGHV3-30",
                "IGHV1-69D",
                "IGHV1-69",
                "IGHV3-74",
                "IGHD3-10",
                "IGHJ4",
                "IGHD1-1",
                "IGHV3-64D",
                "IGHV1-8",
                "IGHV3-11",
                "IGHV3-43D",
                "IGHV4-39",
                "IGHV3-38",
            ]),
            None,
        );
        assert_eq!(laid.len(), 1);
        assert_eq!(laid[0].name.as_deref(), Some("IGH"));
        assert_eq!(
            laid[0].genes,
            [
                "IGHV3-74",
                "IGHV1-69D",
                "IGHV1-69",
                "IGHV4-39",
                "IGHV3-43D",
                "IGHV3-38",
                "IGHV3-30-3",
                "IGHV3-30",
                "IGHV3-11",
                "IGHV3-64D",
                "IGHV1-8",
                "IGHV1-2",
                "IGHV6-1",
                "IGHD1-1",
                "IGHD3-10",
                "IGHJ4"
            ]
        );
    }

    #[test]
    fn loci_stand_apart_and_names_without_a_place_come_last() {
        let laid = along_loci(
            &names(&[
                "IGKV1-39",
                "IGKV1D-39",
                "IGKV1D-8",
                "TRBV7-2",
                "TRBV6-1",
                "IGHV1-2*02",
                "mystery10",
                "mystery9",
                "IGHV1/OR15-1",
                "IGKV1-39",
            ]),
            None,
        );
        let listed: Vec<(Option<&str>, Vec<&str>)> = laid
            .iter()
            .map(|locus| {
                (
                    locus.name.as_deref(),
                    locus.genes.iter().map(String::as_str).collect(),
                )
            })
            .collect();
        assert_eq!(
            listed,
            [
                // An allele is given as its name was: the caller passes genes.
                (Some("IGH"), vec!["IGHV1-2*02"]),
                // The far kappa genes first, mirrored.
                (Some("IGK"), vec!["IGKV1D-8", "IGKV1D-39", "IGKV1-39"]),
                (Some("TRB"), vec!["TRBV6-1", "TRBV7-2"]),
                (None, vec!["IGHV1/OR15-1", "mystery9", "mystery10"]),
            ]
        );
        assert_eq!(place_of("IGHV3"), None);
        assert_eq!(place_of("IGHVx-1"), None);
        assert_eq!(place_of("XYZ"), None);
        assert_eq!(place_of(""), None);
    }

    #[test]
    fn a_file_gives_the_order_where_names_do_not() {
        let order = Order::from_text(
            "# macaque heavy chain\nIGHV4-B\n\nIGHV3-A*01\nIGHV1-C\nIGHV4-B\nIGHD2-X\n",
        );
        let laid = along_loci(
            &names(&["IGHV1-C", "IGHD2-X", "IGHV4-B", "IGHV9-9", "IGHV3-A"]),
            Some(&order),
        );
        assert_eq!(
            laid,
            [
                Locus {
                    name: Some("IGH".to_string()),
                    genes: names(&["IGHV4-B", "IGHV3-A", "IGHV1-C", "IGHD2-X"]),
                },
                Locus {
                    name: None,
                    genes: names(&["IGHV9-9"]),
                },
            ]
        );
        // A table with a column for the locus: the loci in the order of
        // their first gene, each kept together.
        let order = Order::from_text("gene\tlocus\nB2\tsecond\nA1\tfirst\nB1\tsecond\n");
        let laid = along_loci(&names(&["A1", "B1", "B2"]), Some(&order));
        assert_eq!(laid[0].name.as_deref(), Some("second"));
        assert_eq!(laid[0].genes, ["B2", "B1"]);
        assert_eq!(laid[1].genes, ["A1"]);
        // Names that tell no locus are one locus.
        let order = Order::from_text("gene\nfoo\nbar\n");
        assert_eq!(
            along_loci(&names(&["bar", "foo"]), Some(&order))[0],
            Locus {
                name: Some("locus".to_string()),
                genes: names(&["foo", "bar"]),
            }
        );
    }

    /// The genes of all loci, as they are laid out.
    fn order_of(genes: &[&str], order: Option<&Order>) -> Vec<String> {
        along_loci(&names(genes), order)
            .into_iter()
            .flat_map(|locus| locus.genes)
            .collect()
    }

    #[test]
    fn every_kind_of_locus_has_its_own_way_of_counting() {
        // Heavy chain V genes count from the D genes outwards; a gene
        // named after a neighbour lies beside it; D and J genes follow.
        assert_eq!(
            order_of(
                &[
                    "IGHJ4",
                    "IGHV6-1",
                    "IGHD3-10",
                    "IGHV3-30",
                    "IGHV1-69",
                    "IGHV3-30-3",
                    "IGHV1-69D",
                    "IGHD1-1",
                    "IGHV1-2",
                    "IGHJ6",
                    "IGHV3-23"
                ],
                None
            ),
            [
                "IGHV1-69D",
                "IGHV1-69",
                "IGHV3-30-3",
                "IGHV3-30",
                "IGHV3-23",
                "IGHV1-2",
                "IGHV6-1",
                "IGHD1-1",
                "IGHD3-10",
                "IGHJ4",
                "IGHJ6"
            ]
        );
        // The two genes whose number misleads lie where they were found.
        assert_eq!(
            order_of(
                &[
                    "IGHV3-11",
                    "IGHV3-64D",
                    "IGHV5-10-1",
                    "IGHV3-7",
                    "IGHV4-39",
                    "IGHV3-43D",
                    "IGHV4-38-2",
                    "IGHV3-38"
                ],
                None
            ),
            [
                "IGHV4-39",
                "IGHV3-43D",
                "IGHV4-38-2",
                "IGHV3-38",
                "IGHV3-11",
                "IGHV3-64D",
                "IGHV5-10-1",
                "IGHV3-7"
            ]
        );
        // The far kappa genes mirror the near ones.
        assert_eq!(
            order_of(
                &["IGKV4-1", "IGKV1D-39", "IGKV1-39", "IGKV3D-7", "IGKJ2"],
                None
            ),
            ["IGKV3D-7", "IGKV1D-39", "IGKV1-39", "IGKV4-1", "IGKJ2"]
        );
        // T cell receptor genes are numbered along the locus.
        assert_eq!(
            order_of(
                &["TRBV7-2", "TRBJ2-1", "TRBV20-1", "TRBV7-9", "TRBD1", "TRBV2"],
                None
            ),
            ["TRBV2", "TRBV7-2", "TRBV7-9", "TRBV20-1", "TRBD1", "TRBJ2-1"]
        );
        // Every locus by itself; names that tell no place come last.
        let laid = along_loci(
            &names(&[
                "IGLV3-21",
                "IGHV3-NL1",
                "IGHV1-2",
                "IGHV1/OR15-1",
                "IGLV2-14",
            ]),
            None,
        );
        assert_eq!(
            laid,
            [
                Locus {
                    name: Some("IGH".to_string()),
                    genes: names(&["IGHV1-2"]),
                },
                Locus {
                    name: Some("IGL".to_string()),
                    genes: names(&["IGLV3-21", "IGLV2-14"]),
                },
                Locus {
                    name: None,
                    genes: names(&["IGHV1/OR15-1", "IGHV3-NL1"]),
                },
            ]
        );
    }

    #[test]
    fn the_file_of_an_order_can_be_written_in_several_ways() {
        // With the file the genes stand as it has them, whatever their names tell.
        assert_eq!(
            order_of(&["IGHV1-2", "IGHV3-74"], None),
            ["IGHV3-74", "IGHV1-2"]
        );
        let order = Order::from_text("IGHV1-2\nIGHV3-74\n");
        assert_eq!(
            order_of(&["IGHV1-2", "IGHV3-74"], Some(&order)),
            ["IGHV1-2", "IGHV3-74"]
        );
        // Lines that end as on Windows, and two loci in the order of the file.
        let order = Order::from_text("gene\tlocus\nVH7\tchr7\r\nVH2\tchr7\nVK1\tchr3\nVH5\tchr7\n");
        assert_eq!(
            along_loci(&names(&["VK1", "VH5", "VH2", "VH7"]), Some(&order)),
            [
                Locus {
                    name: Some("chr7".to_string()),
                    genes: names(&["VH7", "VH2", "VH5"]),
                },
                Locus {
                    name: Some("chr3".to_string()),
                    genes: names(&["VK1"]),
                },
            ]
        );
        // Commas between the columns.
        let order = Order::from_text("gene,note\nb,first\na,second\n");
        assert_eq!(order_of(&["b", "a"], Some(&order)), ["b", "a"]);
        // A table that is no order names no gene: nothing has a place.
        let other = Order::from_text("forward_index\treverse_index\tcase\nACGT\tTTGA\tD1\n");
        assert_eq!(
            along_loci(&names(&["IGHV1-2"]), Some(&other)),
            [Locus {
                name: None,
                genes: names(&["IGHV1-2"]),
            }]
        );
        assert!(Order::from_text("").places.is_empty());
    }
}
