//! Where a genome is read from: a file, the standard input, or the
//! internet.
//!
//! A genome as FASTA is read as a stream and never stored, so one that
//! lives on a public server can be searched without keeping a copy: the
//! download is piped through the search. A genome as a `.2bit` file is
//! not read through at all: only the stretches that are searched are
//! fetched from it ([`crate::io::twobit`]). For the human assemblies
//! that can be named, those stretches are the regions that hold
//! immunoglobulin genes ([`Assembly::regions`]). `curl` does the
//! downloading.

use std::io::{BufRead, BufReader, Read};
use std::path::Path;
use std::process::{Child, ChildStdout, Command, Stdio};

use flate2::read::MultiGzDecoder;

use crate::error::{Error, Result};

/// A human genome assembly that can be named instead of a file.
#[derive(Debug, PartialEq, Eq)]
pub struct Assembly {
    /// The names it answers to.
    pub names: &'static [&'static str],
    /// What it is called in messages and tables.
    pub label: &'static str,
    /// Its name in the table of regions.
    pub id: &'static str,
    /// Where UCSC serves it as a 2bit file. The file of a patch release
    /// is named: its content does not change.
    pub twobit: &'static str,
}

/// The assemblies that can be named, each with its latest patches.
pub const KNOWN_GENOMES: [Assembly; 3] = [
    Assembly {
        names: &["grch38", "hg38"],
        label: "GRCh38.p14 (hg38)",
        id: "hg38.p14",
        twobit: "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/p14/hg38.p14.2bit",
    },
    Assembly {
        names: &["t2t", "chm13", "hs1"],
        label: "T2T-CHM13 v2.0 (hs1)",
        id: "hs1",
        twobit: "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.2bit",
    },
    Assembly {
        names: &["grch37", "hg19"],
        label: "GRCh37.p13 (hg19)",
        id: "hg19.p13.plusMT",
        twobit: "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/p13.plusMT/hg19.p13.plusMT.2bit",
    },
];

/// The regions of the known assemblies that hold immunoglobulin genes:
/// `assembly`, `record`, `start` (from 0), `end` (the base after the
/// last) and the number of places that were found there. Written by
/// `cargo genome-regions`, which reads a whole genome once and notes
/// every place that resembles a known allele.
const REGIONS: &str = include_str!("regions.tsv");

/// A stretch of a record of a genome: from `start` (counted from 0) up to
/// but not including `end`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Region {
    pub record: String,
    pub start: usize,
    pub end: usize,
}

impl Region {
    /// A region as it is written for a genome browser, `chr2:88000000-90500000`:
    /// the first and the last base, counted from 1.
    pub fn parse(text: &str) -> Result<Region> {
        let wrong = || {
            Error::invalid(format!(
                "'{text}' is not a region. A region is the name of a record of the genome, a colon, and the first and the last base counted from 1, for example chr2:88000000-90500000"
            ))
        };
        let (record, span) = text.trim().rsplit_once(':').ok_or_else(wrong)?;
        let (first, last) = span.split_once('-').ok_or_else(wrong)?;
        let number = |digits: &str| digits.replace(',', "").trim().parse::<usize>().ok();
        match (number(first), number(last)) {
            (Some(first), Some(last)) if first >= 1 && last >= first && !record.is_empty() => {
                Ok(Region {
                    record: record.to_string(),
                    start: first - 1,
                    end: last,
                })
            }
            _ => Err(wrong()),
        }
    }
}

impl Assembly {
    /// The assembly called `name`, or served as the file `name`.
    pub fn named(name: &str) -> Option<&'static Assembly> {
        let lower = name.to_ascii_lowercase();
        KNOWN_GENOMES.iter().find(|assembly| {
            assembly.names.contains(&lower.as_str()) || assembly.file() == lower.as_str()
        })
    }

    /// The name of its 2bit file.
    pub fn file(&self) -> &'static str {
        self.twobit.rsplit('/').next().unwrap_or(self.twobit)
    }

    /// Its regions with immunoglobulin genes, in the order of the table.
    pub fn regions(&self) -> Vec<Region> {
        REGIONS
            .lines()
            .skip(1)
            .filter_map(|line| {
                let mut cells = line.split('\t');
                let (assembly, record) = (cells.next()?, cells.next()?);
                let (start, end) = (cells.next()?.parse().ok()?, cells.next()?.parse().ok()?);
                (assembly == self.id).then(|| Region {
                    record: record.to_string(),
                    start,
                    end,
                })
            })
            .collect()
    }
}

const BUFFER: usize = 1 << 20;
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// What a genome argument refers to.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Origin {
    File(String),
    StandardInput,
    /// The address of a genome as FASTA, read through as a stream.
    Internet {
        url: String,
    },
    /// A genome as a 2bit file, on disk or behind an address, of which
    /// only stretches are read; the assembly if it is a known one.
    TwoBit {
        location: String,
        remote: bool,
        assembly: Option<&'static Assembly>,
    },
}

fn is_twobit(name: &str) -> bool {
    name.to_ascii_lowercase().ends_with(".2bit")
}

fn file_name(location: &str) -> &str {
    location.rsplit(['/', '\\']).next().unwrap_or(location)
}

impl Origin {
    /// Decide what `argument` means: an existing file, `-` for the
    /// standard input, the name of a known assembly, or an address.
    pub fn of(argument: &str) -> Result<Origin> {
        if argument == "-" {
            return Ok(Origin::StandardInput);
        }
        if Path::new(argument).is_file() {
            if is_twobit(argument) {
                return Ok(Origin::TwoBit {
                    location: argument.to_string(),
                    remote: false,
                    assembly: Assembly::named(file_name(argument)),
                });
            }
            return Ok(Origin::File(argument.to_string()));
        }
        if let Some(assembly) = Assembly::named(argument) {
            return Ok(Origin::TwoBit {
                location: assembly.twobit.to_string(),
                remote: true,
                assembly: Some(assembly),
            });
        }
        let lower = argument.to_ascii_lowercase();
        let schemes = ["https://", "http://", "ftp://", "file://"];
        if schemes.iter().any(|scheme| lower.starts_with(scheme)) {
            if is_twobit(argument) {
                return Ok(Origin::TwoBit {
                    location: argument.to_string(),
                    remote: true,
                    assembly: Assembly::named(file_name(argument)),
                });
            }
            return Ok(Origin::Internet {
                url: argument.to_string(),
            });
        }
        let names: Vec<&str> = KNOWN_GENOMES.iter().map(|a| a.names[0]).collect();
        Err(Error::invalid(format!(
            "there is no file '{argument}', and it is neither an address (https://...) nor one of the known genomes ({})",
            names.join(", ")
        )))
    }

    /// How the genome is called in messages and tables.
    pub fn label(&self) -> String {
        match self {
            Origin::File(path) => path.clone(),
            Origin::StandardInput => "standard input".to_string(),
            Origin::Internet { url } => url.clone(),
            Origin::TwoBit {
                assembly: Some(assembly),
                ..
            } => assembly.label.to_string(),
            Origin::TwoBit { location, .. } => location.clone(),
        }
    }
}

/// An opened genome: FASTA text, decompressed if it was gzip.
pub struct Source {
    pub reader: Box<dyn BufRead + Send>,
    download: Option<(Child, String)>,
}

/// Decompress when the content is gzip (told by its first bytes, not by a
/// name).
fn decompressed<R: Read + Send + 'static>(input: R) -> std::io::Result<Box<dyn BufRead + Send>> {
    let mut reader = BufReader::with_capacity(BUFFER, input);
    let is_gzip = reader.fill_buf()?.starts_with(&GZIP_MAGIC);
    Ok(if is_gzip {
        Box::new(BufReader::with_capacity(
            BUFFER,
            MultiGzDecoder::new(reader),
        ))
    } else {
        Box::new(reader)
    })
}

fn download(url: &str) -> Result<(Child, ChildStdout)> {
    let mut child = Command::new("curl")
        .args(["--fail", "--silent", "--show-error", "--location"])
        .args(["--retry", "3", "--connect-timeout", "30"])
        .arg(url)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .spawn()
        .map_err(|e| {
            Error::tool(
                "curl",
                format!(
                    "could not be started ({e}). Reading a genome from the internet needs curl; without it, download the file and give its path"
                ),
            )
        })?;
    let output = child
        .stdout
        .take()
        .ok_or_else(|| Error::tool("curl", "gave no output to read"))?;
    Ok((child, output))
}

impl Source {
    pub fn open(origin: &Origin) -> Result<Source> {
        let label = origin.label();
        let failed = |e: std::io::Error| Error::io(&label, e);
        match origin {
            Origin::File(path) => {
                // Opened as every file the run reads: the record of the
                // run lists the genome.
                let file = crate::io::compress::open(Path::new(path))?;
                Ok(Source {
                    reader: decompressed(file).map_err(failed)?,
                    download: None,
                })
            }
            Origin::StandardInput => {
                // What comes on standard input cannot be read a second
                // time: the record says that it was read, and the run
                // is never taken for one that was made before.
                crate::io::record::reads_standard_input()?;
                Ok(Source {
                    reader: decompressed(std::io::stdin()).map_err(failed)?,
                    download: None,
                })
            }
            Origin::TwoBit { .. } => Err(Error::invalid(format!(
                "{label} is a 2bit file: it is read by stretches, not as a stream"
            ))),
            Origin::Internet { url } => {
                let (child, output) = download(url)?;
                // Nothing arriving is a failed download; `finish` tells why.
                let reader = decompressed(output).map_err(failed)?;
                Ok(Source {
                    reader,
                    download: Some((child, url.clone())),
                })
            }
        }
    }

    /// Close the genome after it was read to its end. A download that
    /// broke off is an error: a genome read in part would give wrong
    /// answers.
    pub fn finish(self) -> Result<()> {
        drop(self.reader);
        let Some((mut child, url)) = self.download else {
            return Ok(());
        };
        let status = child
            .wait()
            .map_err(|e| Error::tool("curl", e.to_string()))?;
        if status.success() {
            Ok(())
        } else {
            Err(Error::tool(
                "curl",
                format!("the download of {url} failed ({status})"),
            ))
        }
    }

    /// Close a genome that could not be read to its end. If its download
    /// had already failed, that failure is returned: it is the reason.
    pub fn abandon(self) -> Option<Error> {
        let (mut child, url) = self.download?;
        let ended = child.try_wait().ok().flatten();
        let _ = child.kill();
        let _ = child.wait();
        drop(self.reader);
        ended
            .filter(|status| !status.success())
            .map(|status| Error::tool("curl", format!("the download of {url} failed ({status})")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn names_files_and_addresses_are_told_apart() {
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("genome.fa");
        std::fs::write(&file, ">chr1\nACGT\n").unwrap();
        let path = file.to_string_lossy().into_owned();
        assert_eq!(Origin::of(&path).unwrap(), Origin::File(path));
        assert_eq!(Origin::of("-").unwrap(), Origin::StandardInput);
        // A known assembly is its 2bit file at UCSC, read by stretches.
        for (name, label) in [
            ("GRCh38", "GRCh38.p14 (hg38)"),
            ("hg19", "GRCh37.p13 (hg19)"),
            ("t2t", "T2T-CHM13 v2.0 (hs1)"),
        ] {
            let origin = Origin::of(name).unwrap();
            assert_eq!(origin.label(), label);
            assert!(
                matches!(&origin, Origin::TwoBit { location, remote: true, assembly: Some(_) } if location.ends_with(".2bit"))
            );
        }
        // So is its file under its own name, wherever it lies.
        let copy = dir.path().join("hs1.2bit");
        std::fs::write(&copy, b"").unwrap();
        let origin = Origin::of(&copy.to_string_lossy()).unwrap();
        assert!(
            matches!(&origin, Origin::TwoBit { remote: false, assembly: Some(a), .. } if a.id == "hs1")
        );
        let other = "https://example.org/mouse.2bit";
        assert!(matches!(
            Origin::of(other).unwrap(),
            Origin::TwoBit {
                remote: true,
                assembly: None,
                ..
            }
        ));
        let address = "https://example.org/genome.fa.gz";
        assert_eq!(Origin::of(address).unwrap().label(), address);
        let error = Origin::of("no-such-genome.fa").unwrap_err().to_string();
        assert!(error.contains("grch38, t2t, grch37"), "{error}");
    }

    #[test]
    fn a_file_is_read_plain_or_gzipped_whatever_its_name() {
        let dir = tempfile::tempdir().unwrap();
        let plain = dir.path().join("plain.txt");
        std::fs::write(&plain, ">chr1\nACGT\n").unwrap();
        let zipped = dir.path().join("zipped.txt");
        let mut encoder = flate2::write::GzEncoder::new(
            std::fs::File::create(&zipped).unwrap(),
            flate2::Compression::fast(),
        );
        encoder.write_all(b">chr1\nACGT\n").unwrap();
        encoder.finish().unwrap();
        for path in [plain, zipped] {
            let origin = Origin::of(&path.to_string_lossy()).unwrap();
            let mut source = Source::open(&origin).unwrap();
            let mut text = String::new();
            source.reader.read_to_string(&mut text).unwrap();
            assert_eq!(text, ">chr1\nACGT\n");
            source.finish().unwrap();
        }
    }

    #[test]
    fn every_known_assembly_has_its_regions_with_the_heavy_chain_locus() {
        for assembly in &KNOWN_GENOMES {
            let regions = assembly.regions();
            assert!(regions.len() >= 10, "{}", assembly.id);
            assert!(regions.iter().all(|region| region.start < region.end));
            // The locus at the end of chromosome 14 is the largest of them.
            let largest = regions.iter().max_by_key(|r| r.end - r.start).unwrap();
            assert!(largest.record.starts_with("chr14"), "{largest:?}");
            assert!(largest.end - largest.start > 900_000);
            let bases: usize = regions.iter().map(|r| r.end - r.start).sum();
            assert!(bases < 6_000_000, "{}: {bases}", assembly.id);
        }
    }

    #[test]
    fn a_region_is_written_as_for_a_genome_browser() {
        let region = Region::parse("chr2:88,000,001-90,500,000").unwrap();
        assert_eq!(
            (region.record.as_str(), region.start, region.end),
            ("chr2", 88_000_000, 90_500_000)
        );
        assert_eq!(Region::parse("chr14_KI270846v1_alt:1-10").unwrap().end, 10);
        for wrong in ["chr2", "chr2:5", "chr2:9-3", ":1-5", "chr2:0-5", "chr2:a-b"] {
            assert!(Region::parse(wrong).is_err(), "{wrong}");
        }
    }
}
