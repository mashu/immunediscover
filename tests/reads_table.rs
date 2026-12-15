//! The reads table from the command line, as the searches and discovery
//! read it: a read whose name stands twice, reads of two donors under the
//! same names, and a table cut off between two of its blocks.

mod common;

use std::path::Path;

use common::*;

const QUIET: [&str; 2] = ["--no-log", "--no-plot"];

/// Run a command that has to fail, without a log and without charts.
fn refused(dir: &Path, arguments: &[&str]) -> String {
    let all: Vec<&str> = arguments.iter().chain(QUIET.iter()).copied().collect();
    failed(dir, &all)
}

/// A table of reads that was cut off between two of its blocks is still
/// gzip, and is refused: it lacks the block that ends every such file.
#[test]
fn a_table_cut_off_between_two_blocks_is_refused() {
    let (dir, _) = common::demultiplexed();
    let at = dir.path();
    // Where the blocks start, from the index beside the table.
    let index = std::fs::read(at.join("demux.tsv.gz.gzi")).unwrap();
    let number = |from: usize| u64::from_le_bytes(index[from..from + 8].try_into().unwrap());
    let blocks = number(0) as usize;
    assert!(blocks >= 3, "the table has {blocks} blocks");
    let start_of_third = number(8 + 16) as usize;
    let whole = std::fs::read(at.join("demux.tsv.gz")).unwrap();
    std::fs::write(at.join("cut.tsv.gz"), &whole[..start_of_third]).unwrap();
    let said = refused(
        at,
        &[
            "search",
            "exact",
            "cut.tsv.gz",
            "db.fasta",
            "cut-exact.tsv",
            "-g",
            "V",
        ],
    );
    assert!(
        said.contains("cut.tsv.gz") && said.contains("the file is not complete blocked gzip"),
        "{said}"
    );
    assert!(!at.join("cut-exact.tsv.gz").exists());
}
