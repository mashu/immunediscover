//! The tables the program writes, read back as columns of text.

use std::path::PathBuf;

use immunediscover::frame::Frame;
use immunediscover::io::tsv::read_tsv;

pub fn column(frame: &Frame, name: &str) -> Vec<String> {
    frame
        .column(name)
        .unwrap_or_else(|_| panic!("column {name} is missing"))
        .iter()
        .map(|v| {
            if v.is_missing() {
                String::new()
            } else {
                v.text()
            }
        })
        .collect()
}

pub fn table(path: PathBuf) -> Frame {
    read_tsv(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}
