//! Where genes lie along their locus: as a file says, or as far as their
//! names tell.
//!
//! The program has no map of any locus. The names of immunoglobulin V
//! genes carry their place, though: the number after the hyphen counts
//! the genes from the constant end of the locus (IGHV6-1 is the V gene
//! nearest to the D genes, IGHV3-74 one of the farthest), and D and J
//! genes are numbered in their order. Genes found later were named after
//! a neighbour (IGHV3-30-3 lies beside IGHV3-30); the names that mislead
//! are listed below. What the names give is held against the gene order
//! of IMGT for the three immunoglobulin loci of man (Lefranc and Lefranc,
//! Biomolecules 2022, 12:381, doi:10.3390/biom12030381, tables 3, 5 and
//! 6) in the tests.
//!
//! The names of T cell receptor genes do not tell their order. Their V
//! genes are numbered by family, and the members of a family lie apart
//! (TRBV6-1, TRBV7-1, TRBV4-2, TRBV6-2 follow each other); some genes
//! lie beyond the constant genes (TRBV30, TRDV3). These genes get no
//! place from their names.
//!
//! For a species or a locus whose names do not tell the order, a file
//! gives it.

use std::cmp::Ordering;
use std::collections::HashMap;
use std::path::Path;

use crate::error::{Error, Result};
use crate::seq::gene_of;

/// V genes that do not lie where their name says, with the place they
/// are given among the numbers of the others: the place the gene order
/// of IMGT gives them (see the top of this file).
///
/// Most lie in stretches that only some chromosomes carry. The reference
/// assembly of the human genome (GRCh38, chromosome 14) carries two of
/// them and agrees: IGHV2-70, IGHV1-69D, IGHV1-69-2, IGHV2-70D and
/// IGHV1-69 follow each other on it, as do IGHV5-10-1 and IGHV3-64D.
const MOVED: [(&str, f64); 12] = [
    // The stretch some chromosomes carry between IGHV1-69 and IGHV2-70.
    // From the far end: IGHV2-70, IGHV1-69D, IGHV1-68D, IGHV1-69-2,
    // IGHV3-69-1, IGHV2-70D, IGHV1-69. By their names the copies would
    // lie beside the genes they are copies of.
    ("IGHV1-69D", 69.025),
    ("IGHV1-68D", 69.0225),
    ("IGHV2-70D", 69.005),
    // The stretch some chromosomes carry between IGHV4-39 and IGHV3-38.
    // From the far end: IGHV4-39, IGHV1-38-4, IGHV3-38-3, IGHV3-43D,
    // IGHV3-42D, IGHV7-40D, IGHV4-38-2, IGHV3-38.
    ("IGHV3-43D", 38.025),
    ("IGHV3-42D", 38.024),
    ("IGHV7-40D", 38.023),
    // After IGHV4-30-1, not beside IGHV4-30-2.
    ("IGHV3-30-2", 30.005),
    // The stretch some chromosomes carry in place of IGHV3-9 and IGHV1-8,
    // listed after them. From the far end: IGHV3-11, IGHV3-9, IGHV1-8,
    // IGHV5-10-1, IGHV3-64D, IGHV3-7.
    ("IGHV5-10-1", 7.6),
    ("IGHV3-64D", 7.5),
    // Far kappa genes without a near one of their number. From the far
    // end: IGKV1D-8, IGKV1D-43, IGKV1D-42, IGKV2D-10, and IGKV1D-17,
    // IGKV6D-41, IGKV2D-18.
    ("IGKV1D-43", 8.3),
    ("IGKV1D-42", 8.6),
    ("IGKV6D-41", 17.5),
];

/// J genes that do not lie where their number says, with the key of
/// their place: two pseudogenes of the heavy chain locus. IGHJ1P lies
/// before IGHD7-27, the D gene next to the J genes, and IGHJ3P between
/// IGHJ5 and IGHJ6.
const MOVED_J: [(&str, [f64; 3]); 2] = [("IGHJ1P", [1.0, 26.5, 0.0]), ("IGHJ3P", [2.0, 5.5, 0.0])];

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
    if gene.contains("/OR") {
        return None;
    }
    // Three letters of the locus and the letter of the segment. A name
    // that does not begin with four plain letters tells no place.
    let (locus, rest) = gene.split_at_checked(3)?;
    let segment = *rest.as_bytes().first()?;
    // The names of T cell receptor genes tell no order (see above).
    if !locus.starts_with("IG") || !locus.ends_with(|c: char| c.is_ascii_uppercase()) {
        return None;
    }
    if let Some((_, key)) = MOVED_J.iter().find(|(moved, _)| *moved == gene) {
        return Some(Place {
            locus: locus.to_string(),
            key: key.to_vec(),
        });
    }
    let segment = match segment {
        b'V' => 0.0,
        b'D' => 1.0,
        b'J' => 2.0,
        b'C' => 3.0,
        _ => return None,
    };
    // The letter of the segment is one byte, so what follows it is text.
    let rest = rest.get(1..)?;
    let at = |key: &[f64]| {
        let mut whole = vec![segment];
        whole.extend_from_slice(key);
        Some(Place {
            locus: locus.to_string(),
            key: whole,
        })
    };

    if segment == 0.0 {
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
        // A neighbour of a neighbour has two digits: IGHV3-30-52 is the
        // second gene beside IGHV3-30-5, and lies between it and IGHV4-31.
        let beside = if beside >= 10.0 {
            beside / 10.0
        } else {
            beside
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
    if segment == 1.0 {
        // IGHD3-10: the tenth D gene.
        if let Some((family, rest)) = number(rest) {
            if let Some((place, _)) = rest.strip_prefix('-').and_then(number) {
                return at(&[place, family]);
            }
        }
    }
    // J genes and constant genes: numbered along the locus.
    let (first, rest) = number(rest)?;
    if locus == "IGL" {
        // Every J gene of the lambda locus is followed by a constant gene
        // of its number, and where the pair is there more than once, by
        // the further pairs: J2, C2, J2A, C2A, J3.
        let copy = match rest.as_bytes() {
            [] => 0.0,
            [letter @ b'A'..=b'Z'] => f64::from(letter - b'A' + 1),
            _ => return None,
        };
        return Some(Place {
            locus: locus.to_string(),
            key: vec![2.0, first, copy, segment],
        });
    }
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

/// The locus the name of a gene begins with, in upper case: `IGH` of
/// `IGHV1-2`, `TRB` of `trbj2-1`. `None` for a name of another form,
/// whatever letters it is made of.
fn locus_in_name(gene: &str) -> Option<String> {
    let &[first, second, third, segment, ..] = gene.as_bytes() else {
        return None;
    };
    let family = [first.to_ascii_uppercase(), second.to_ascii_uppercase()];
    let named = matches!(&family, b"IG" | b"TR")
        && third.is_ascii_alphabetic()
        && matches!(segment.to_ascii_uppercase(), b'V' | b'D' | b'J' | b'C');
    named.then(|| {
        [first, second, third]
            .iter()
            .map(|letter| char::from(letter.to_ascii_uppercase()))
            .collect()
    })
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
            .and_then(|row| row.first())
            .is_some_and(|cell| cell.eq_ignore_ascii_case("gene"))
        {
            let heading = rows.remove(0);
            locus_at = heading
                .iter()
                .position(|cell| cell.eq_ignore_ascii_case("locus"))
                .filter(|&at| at > 0);
        }
        let mut places = HashMap::new();
        for (rank, cells) in rows.iter().enumerate() {
            let gene = gene_of(cells.first().copied().unwrap_or(""));
            if gene.is_empty() || places.contains_key(gene) {
                continue;
            }
            let named = locus_in_name(gene);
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
                "IGHV1-8",
                "IGHV3-64D",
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
                // The names of T cell receptor genes tell no place.
                (
                    None,
                    vec![
                        "IGHV1/OR15-1",
                        "TRBV6-1",
                        "TRBV7-2",
                        "mystery9",
                        "mystery10"
                    ]
                ),
            ]
        );
        assert_eq!(place_of("IGHV3"), None);
        assert_eq!(place_of("IGHVx-1"), None);
        assert_eq!(place_of("XYZ"), None);
        assert_eq!(place_of(""), None);
    }

    /// The names come from the tables and files of a user: a name of any
    /// letters has no place, and stops nothing. (A letter of more than
    /// one byte among the first four was cut in two.)
    #[test]
    fn a_name_of_any_letters_is_read_without_fault() {
        for name in [
            "IGé1",
            "IGéV1-2",
            "Iéxx",
            "éIGHV1-2",
            "IGH",
            "IGHé",
            "IGHVé-1",
            "ééé",
            "IGKVé",
        ] {
            assert_eq!(place_of(name), None, "{name}");
        }
        // The file of an order: the genes stand as listed, and a name
        // that begins like no locus is of the locus "locus".
        let order = Order::from_text("Iéxx\nIGé1\nIGHV1-2\nééé\n");
        assert_eq!(
            along_loci(&names(&["IGHV1-2", "ééé", "IGé1", "Iéxx"]), Some(&order)),
            [
                Locus {
                    name: Some("locus".to_string()),
                    genes: names(&["Iéxx", "IGé1", "ééé"]),
                },
                Locus {
                    name: Some("IGH".to_string()),
                    genes: names(&["IGHV1-2"]),
                },
            ]
        );
        assert_eq!(locus_in_name("trbj2-1").as_deref(), Some("TRB"));
        assert_eq!(locus_in_name("IGHV"), Some("IGH".to_string()));
        assert_eq!(locus_in_name("IGH"), None);
        assert_eq!(locus_in_name("IG1V3"), None);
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
        // The genes whose name misleads lie where they were found.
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
                "IGHV5-10-1",
                "IGHV3-64D",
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
        // The lambda J genes each with the constant gene that follows.
        assert_eq!(
            order_of(
                &["IGLC2", "IGLJ3", "IGLJ2", "IGLV3-1", "IGLC1", "IGLJ1"],
                None
            ),
            ["IGLV3-1", "IGLJ1", "IGLC1", "IGLJ2", "IGLC2", "IGLJ3"]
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
    fn the_stretches_only_some_chromosomes_carry_lie_as_on_the_reference_genome() {
        // GRCh38, chromosome 14, where a larger number is farther from
        // the D genes: IGHV1-69 at 106,714,682, IGHV2-70D at 106,723,574,
        // IGHV1-69-2 at 106,737,110, IGHV1-69D at 106,762,092 and IGHV2-70
        // at 106,770,577.
        assert_eq!(
            order_of(
                &[
                    "IGHV3-66",
                    "IGHV1-69",
                    "IGHV1-69-2",
                    "IGHV1-69D",
                    "IGHV2-70",
                    "IGHV2-70D",
                    "IGHV3-72"
                ],
                None
            ),
            [
                "IGHV3-72",
                "IGHV2-70",
                "IGHV1-69D",
                "IGHV1-69-2",
                "IGHV2-70D",
                "IGHV1-69",
                "IGHV3-66"
            ]
        );
        // IGHV3-64D at 106,088,122 lies nearer to the D genes than
        // IGHV5-10-1 at 106,107,972. The two stand in place of IGHV3-9
        // and IGHV1-8, and are listed after them.
        assert_eq!(
            order_of(
                &[
                    "IGHV3-7",
                    "IGHV1-8",
                    "IGHV3-9",
                    "IGHV5-10-1",
                    "IGHV3-64D",
                    "IGHV3-11"
                ],
                None
            ),
            [
                "IGHV3-11",
                "IGHV3-9",
                "IGHV1-8",
                "IGHV5-10-1",
                "IGHV3-64D",
                "IGHV3-7"
            ]
        );
        // The reference genome does not carry the stretch between
        // IGHV4-39 and IGHV3-38: its genes stand as IMGT orders them, the
        // copy of IGHV3-43 between IGHV3-38-3 and IGHV4-38-2.
        assert_eq!(
            order_of(
                &[
                    "IGHV3-38",
                    "IGHV3-43D",
                    "IGHV4-38-2",
                    "IGHV3-38-3",
                    "IGHV1-38-4",
                    "IGHV4-39",
                    "IGHV3-43"
                ],
                None
            ),
            [
                "IGHV3-43",
                "IGHV4-39",
                "IGHV1-38-4",
                "IGHV3-38-3",
                "IGHV3-43D",
                "IGHV4-38-2",
                "IGHV3-38"
            ]
        );
    }

    #[test]
    fn the_names_give_the_gene_order_of_imgt() {
        // The genes of the three immunoglobulin loci of man in the gene
        // order of IMGT, from the V genes farthest from the constant
        // genes to the J genes (Lefranc and Lefranc, Biomolecules 2022,
        // 12:381, doi:10.3390/biom12030381, tables 3, 5 and 6): every
        // gene but the pseudogenes whose names hold a clan in brackets,
        // the genes that are not localized and the constant genes
        // outside the lambda locus.
        let heavy = [
            "IGHV7-81",
            "IGHV4-80",
            "IGHV3-79",
            "IGHV5-78",
            "IGHV7-77",
            "IGHV3-76",
            "IGHV3-75",
            "IGHV3-74",
            "IGHV3-73",
            "IGHV3-72",
            "IGHV3-71",
            "IGHV2-70",
            "IGHV1-69D",
            "IGHV1-68D",
            "IGHV1-69-2",
            "IGHV3-69-1",
            "IGHV2-70D",
            "IGHV1-69",
            "IGHV1-68",
            "IGHV1-67",
            "IGHV3-66",
            "IGHV3-65",
            "IGHV3-64",
            "IGHV3-63",
            "IGHV3-62",
            "IGHV4-61",
            "IGHV3-60",
            "IGHV4-59",
            "IGHV1-58",
            "IGHV3-57",
            "IGHV7-56",
            "IGHV4-55",
            "IGHV3-54",
            "IGHV3-53",
            "IGHV3-52",
            "IGHV8-51-1",
            "IGHV5-51",
            "IGHV3-50",
            "IGHV3-49",
            "IGHV3-48",
            "IGHV3-47",
            "IGHV1-46",
            "IGHV1-45",
            "IGHV3-43",
            "IGHV3-42",
            "IGHV3-41",
            "IGHV7-40",
            "IGHV4-39",
            "IGHV1-38-4",
            "IGHV3-38-3",
            "IGHV3-43D",
            "IGHV3-42D",
            "IGHV7-40D",
            "IGHV4-38-2",
            "IGHV3-38",
            "IGHV3-37",
            "IGHV3-36",
            "IGHV3-35",
            "IGHV7-34-1",
            "IGHV4-34",
            "IGHV3-33-2",
            "IGHV3-33",
            "IGHV3-32",
            "IGHV4-31",
            "IGHV3-30-52",
            "IGHV3-30-5",
            "IGHV3-30-42",
            "IGHV4-30-4",
            "IGHV3-30-33",
            "IGHV3-30-3",
            "IGHV3-30-22",
            "IGHV4-30-2",
            "IGHV4-30-1",
            "IGHV3-30-2",
            "IGHV3-30",
            "IGHV3-29",
            "IGHV4-28",
            "IGHV7-27",
            "IGHV2-26",
            "IGHV3-25",
            "IGHV1-24",
            "IGHV3-23D",
            "IGHV3-23",
            "IGHV3-22",
            "IGHV3-21",
            "IGHV3-20",
            "IGHV3-19",
            "IGHV1-18",
            "IGHV1-17",
            "IGHV3-16",
            "IGHV3-15",
            "IGHV1-14",
            "IGHV3-13",
            "IGHV1-12",
            "IGHV3-11",
            "IGHV2-10",
            "IGHV3-9",
            "IGHV1-8",
            "IGHV5-10-1",
            "IGHV3-64D",
            "IGHV3-7",
            "IGHV3-6",
            "IGHV2-5",
            "IGHV7-4-1",
            "IGHV4-4",
            "IGHV1-3",
            "IGHV1-2",
            "IGHV6-1",
            "IGHD1-1",
            "IGHD2-2",
            "IGHD3-3",
            "IGHD4-4",
            "IGHD5-5",
            "IGHD6-6",
            "IGHD1-7",
            "IGHD2-8",
            "IGHD3-9",
            "IGHD3-10",
            "IGHD4-11",
            "IGHD5-12",
            "IGHD6-13",
            "IGHD1-14",
            "IGHD2-15",
            "IGHD3-16",
            "IGHD4-17",
            "IGHD5-18",
            "IGHD6-19",
            "IGHD1-20",
            "IGHD2-21",
            "IGHD3-22",
            "IGHD4-23",
            "IGHD5-24",
            "IGHD6-25",
            "IGHD1-26",
            "IGHJ1P",
            "IGHD7-27",
            "IGHJ1",
            "IGHJ2",
            "IGHJ2P",
            "IGHJ3",
            "IGHJ4",
            "IGHJ5",
            "IGHJ3P",
            "IGHJ6",
        ];
        let kappa = [
            "IGKV3D-7",
            "IGKV1D-8",
            "IGKV1D-43",
            "IGKV1D-42",
            "IGKV2D-10",
            "IGKV3D-11",
            "IGKV1D-12",
            "IGKV1D-13",
            "IGKV2D-14",
            "IGKV3D-15",
            "IGKV1D-16",
            "IGKV1D-17",
            "IGKV6D-41",
            "IGKV2D-18",
            "IGKV2D-19",
            "IGKV3D-20",
            "IGKV6D-21",
            "IGKV1D-22",
            "IGKV2D-23",
            "IGKV2D-24",
            "IGKV3D-25",
            "IGKV2D-26",
            "IGKV1D-27",
            "IGKV2D-28",
            "IGKV2D-29",
            "IGKV2D-30",
            "IGKV3D-31",
            "IGKV1D-32",
            "IGKV1D-33",
            "IGKV3D-34",
            "IGKV1D-35",
            "IGKV2D-36",
            "IGKV1D-37",
            "IGKV2D-38",
            "IGKV1D-39",
            "IGKV2D-40",
            "IGKV2-40",
            "IGKV1-39",
            "IGKV2-38",
            "IGKV1-37",
            "IGKV2-36",
            "IGKV1-35",
            "IGKV3-34",
            "IGKV1-33",
            "IGKV1-32",
            "IGKV3-31",
            "IGKV2-30",
            "IGKV2-29",
            "IGKV2-28",
            "IGKV1-27",
            "IGKV2-26",
            "IGKV3-25",
            "IGKV2-24",
            "IGKV2-23",
            "IGKV1-22",
            "IGKV6-21",
            "IGKV3-20",
            "IGKV2-19",
            "IGKV2-18",
            "IGKV1-17",
            "IGKV1-16",
            "IGKV3-15",
            "IGKV2-14",
            "IGKV1-13",
            "IGKV1-12",
            "IGKV3-11",
            "IGKV2-10",
            "IGKV1-9",
            "IGKV1-8",
            "IGKV3-7",
            "IGKV1-6",
            "IGKV1-5",
            "IGKV2-4",
            "IGKV7-3",
            "IGKV5-2",
            "IGKV4-1",
            "IGKJ1",
            "IGKJ2",
            "IGKJ3",
            "IGKJ4",
            "IGKJ5",
        ];
        let lambda = [
            "IGLV4-69",
            "IGLV10-67",
            "IGLV1-62",
            "IGLV8-61",
            "IGLV4-60",
            "IGLV6-57",
            "IGLV11-55",
            "IGLV10-54",
            "IGLV5-52",
            "IGLV1-51",
            "IGLV1-50",
            "IGLV9-49",
            "IGLV5-48",
            "IGLV1-47",
            "IGLV7-46",
            "IGLV5-45",
            "IGLV1-44",
            "IGLV7-43",
            "IGLV1-41",
            "IGLV1-40",
            "IGLV5-39",
            "IGLV5-37",
            "IGLV1-36",
            "IGLV7-35",
            "IGLV2-34",
            "IGLV2-33",
            "IGLV3-32",
            "IGLV3-31",
            "IGLV3-30",
            "IGLV3-29",
            "IGLV2-28",
            "IGLV3-27",
            "IGLV3-26",
            "IGLV3-25",
            "IGLV3-24",
            "IGLV2-23",
            "IGLV3-22",
            "IGLV3-21",
            "IGLV3-19",
            "IGLV2-18",
            "IGLV3-17",
            "IGLV3-16",
            "IGLV3-15",
            "IGLV2-14",
            "IGLV3-13",
            "IGLV3-12",
            "IGLV2-11",
            "IGLV3-10",
            "IGLV3-9",
            "IGLV2-8",
            "IGLV3-7",
            "IGLV3-6",
            "IGLV2-5",
            "IGLV3-4",
            "IGLV4-3",
            "IGLV3-2",
            "IGLV3-1",
            "IGLJ1",
            "IGLC1",
            "IGLJ2",
            "IGLC2",
            "IGLJ2A",
            "IGLC2A",
            "IGLJ2B",
            "IGLC2B",
            "IGLJ2C",
            "IGLC2C",
            "IGLJ2D",
            "IGLC2D",
            "IGLJ3",
            "IGLC3",
            "IGLJ4",
            "IGLC4",
            "IGLC5",
            "IGLJ6",
            "IGLC6",
            "IGLJ7",
            "IGLC7",
        ];
        for genes in [&heavy[..], &kappa[..], &lambda[..]] {
            // Given in another order, they are laid out in this one.
            let mut given: Vec<&str> = genes.to_vec();
            given.reverse();
            given.rotate_left(genes.len() / 3);
            assert_eq!(order_of(&given, None), genes);
        }
        // What is not in the lists has no place.
        for gene in [
            "IGHV(III)-82",
            "IGHV3-NL1",
            "IGKV1-NL1",
            "IGLJCBN5",
            "IGHM",
            "IGKC",
        ] {
            assert_eq!(place_of(gene), None, "{gene}");
        }
    }

    #[test]
    fn the_names_of_t_cell_receptor_genes_tell_no_order() {
        // TRBV6-1, TRBV7-1, TRBV4-2 and TRBV6-2 follow each other on the
        // chromosome, and TRBV30 lies beyond the constant genes: no rule
        // reads that from the names.
        for gene in [
            "TRBV6-1", "TRBV7-1", "TRBV4-2", "TRBV6-2", "TRBV30", "TRBD2", "TRBJ2-1", "TRAV8-2",
            "TRAJ61", "TRDV3", "TRGV9",
        ] {
            assert_eq!(place_of(gene), None, "{gene}");
        }
        let laid = along_loci(&names(&["TRBV7-2", "TRBV20-1", "TRBV2"]), None);
        assert_eq!(
            laid,
            [Locus {
                name: None,
                genes: names(&["TRBV2", "TRBV7-2", "TRBV20-1"]),
            }]
        );
        // A file gives their order, and their locus is still read from
        // their names.
        let order = Order::from_text("TRBV6-1\nTRBV7-1\nTRBV4-2\nTRBV6-2\n");
        assert_eq!(
            along_loci(
                &names(&["TRBV4-2", "TRBV6-2", "TRBV6-1", "TRBV7-1"]),
                Some(&order)
            ),
            [Locus {
                name: Some("TRB".to_string()),
                genes: names(&["TRBV6-1", "TRBV7-1", "TRBV4-2", "TRBV6-2"]),
            }]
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
