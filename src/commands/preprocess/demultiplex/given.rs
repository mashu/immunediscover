//! The reads that are given to donors: written into the table a piece at
//! a time, and counted by well and by donor.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use crate::commands::preprocess::wells::Well;
use crate::error::Result;
use crate::frame::{Column, Frame};
use crate::io::tsv::BlockedTable;
use crate::seq::demux::MetNames;

use super::assign::AssignedRead;
use super::of_wells::OfWell;

/// How many reads are gathered before they are written.
const PIECE: usize = 50_000;

/// Reads gathered to be written together.
#[derive(Default)]
struct Piece {
    wells: Vec<i64>,
    donors: Vec<String>,
    names: Vec<String>,
    sequences: Vec<String>,
    errors: Vec<Option<f64>>,
}

impl Piece {
    fn len(&self) -> usize {
        self.wells.len()
    }

    fn push(&mut self, read: &AssignedRead<'_>) {
        self.wells.push(read.well.number as i64);
        self.donors.push(read.well.donor.clone());
        self.names.push(read.name.to_string());
        self.sequences.push(read.sequence.to_string());
        self.errors.push(read.expected_errors);
    }

    /// The rows of the reads table: `well`, `donor`, `name`,
    /// `genomic_sequence`, `expected_errors`.
    fn into_frame(self) -> Result<Frame> {
        Frame::from_columns([
            ("well", Column::from_ints(self.wells)),
            ("donor", Column::from_strings(self.donors)),
            ("name", Column::from_strings(self.names)),
            ("genomic_sequence", Column::from_strings(self.sequences)),
            ("expected_errors", Column::Float(self.errors)),
        ])
    }
}

/// What is made of the reads that are given to donors: the table,
/// written a piece at a time, and what the report says of the wells and
/// the donors. Of a single read only a sum of its name stays
/// ([`MetNames`]).
pub(super) struct Given {
    table: BlockedTable,
    piece: Piece,
    pub(super) names: MetNames,
    /// Every well of the sheet whose donor is kept, one that no read is
    /// given to included.
    of_wells: BTreeMap<usize, OfWell>,
    /// Reads per donor, in the order in which the donors first occur.
    per_donor: Vec<(String, usize)>,
    donor_at: HashMap<String, usize>,
}

impl Given {
    pub(super) fn new(table: &Path, wells: &[Well]) -> Result<Self> {
        Ok(Given {
            table: BlockedTable::create(table)?,
            piece: Piece::default(),
            names: MetNames::default(),
            of_wells: wells
                .iter()
                .filter(|well| well.kept)
                .map(|well| (well.number, OfWell::new(well)))
                .collect(),
            per_donor: Vec::new(),
            donor_at: HashMap::new(),
        })
    }

    /// Write the read into the table and count it.
    pub(super) fn add(&mut self, read: &AssignedRead<'_>) -> Result<()> {
        self.of_wells
            .entry(read.well.number)
            .or_insert_with(|| OfWell::new(read.well))
            .add(read);
        let place = match self.donor_at.get(read.well.donor.as_str()) {
            Some(&place) => place,
            None => {
                self.donor_at
                    .insert(read.well.donor.clone(), self.per_donor.len());
                self.per_donor.push((read.well.donor.clone(), 0));
                self.per_donor.len() - 1
            }
        };
        if let Some((_, reads)) = self.per_donor.get_mut(place) {
            *reads += 1;
        }
        self.piece.push(read);
        if self.piece.len() >= PIECE {
            self.table
                .write(&std::mem::take(&mut self.piece).into_frame()?)?;
        }
        Ok(())
    }

    /// End the table, and give what was counted: of the wells, and the
    /// reads per donor.
    #[allow(clippy::type_complexity)]
    pub(super) fn finish(mut self) -> Result<(BTreeMap<usize, OfWell>, Vec<(String, usize)>)> {
        // The last piece; an empty one still gives the header.
        self.table.write(&self.piece.into_frame()?)?;
        self.table.finish()?;
        Ok((self.of_wells, self.per_donor))
    }
}
