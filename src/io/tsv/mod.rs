//! The tables of the program: what a table is in a file, how one is read
//! ([`read_table`]) and how one is written ([`write_table`]).
//!
//! A table is a text file in UTF-8, plain or compressed with gzip; which
//! of the two is seen from the content of the file, not from its name.
//!
//! * A line ends with a line feed, or with a carriage return and a line
//!   feed. The last line may lack its end. A carriage return that no
//!   line feed follows is no line end and can stand in no cell: a file
//!   with one is refused.
//! * A byte-order mark before the first line is no part of the table.
//! * The first line names the columns: the names, separated by tabs.
//!   Every column has a name, and no two columns have the same.
//! * Every line after it is a row: one cell for every column, separated
//!   by tabs. A cell is the text between two tabs, whatever it is: a
//!   quote is a character like any other. A cell without a character is
//!   empty: it holds nothing. A line with more or fewer cells than there
//!   are columns is refused, and the message gives its number, counted
//!   over all lines of the file. So an empty line is a row in a table of
//!   one column (the row whose cell is empty) and a fault in a table of
//!   several.
//! * A line that repeats the first line of a table of several columns is
//!   no row. Tables written one after another (`cat a.tsv b.tsv`) have
//!   such lines; they are left out, and the reader says how many there
//!   were.
//!
//! A table that is written is read back as the same table, and a table
//! that is read and written without a change keeps every cell as it
//! stood. So no cell and no name can hold a tab or a line end, and no
//! row of a table of several columns can repeat its first line; the
//! writer refuses what would break this. Nothing is quoted, by either
//! side.
//!
//! How large a table is changes nothing of this. A file is read block by
//! block, and a block ends where a line ends.
//!
//! **Sheets from a spreadsheet.** A reader that is asked to
//! ([`ReadOptions::default`]) also takes a comma-separated file, which
//! is what a spreadsheet program saves most readily: the file is
//! comma-separated when its first line holds no tab. In such a file a
//! cell that starts with a double quote ends at the next double quote
//! that is not doubled; a comma between them is part of the cell, two
//! double quotes stand for one, and the quotes around the cell are no
//! part of it. After the closing quote the cell must end. A cell does
//! not run over several lines. The index sheet is read this way; the
//! tables the program writes are tab-separated, all of them.

mod fault;
mod read;
mod write;

pub use read::{column_names, for_each_piece, read_table, read_tsv, read_work_table, ReadOptions};
pub use write::{
    write_table, write_tsv, write_tsv_gz, write_work_table, BlockedTable, TablePieces, WriteOptions,
};

pub(in crate::io) use fault::{carriage_return, not_utf8};
pub(in crate::io) use read::{names_of_first_line, separator_of};

/// The column that names the donor. It is text in every table, whatever
/// the names look like: donors are often numbered, and `12.10` read as a
/// number is `12.1`.
pub const DONOR_COLUMN: &str = "donor";

/// What stands between the cells of a table.
pub(in crate::io) const TAB: u8 = b'\t';
/// What stands between the cells of a sheet saved as comma-separated.
pub(in crate::io) const COMMA: u8 = b',';
