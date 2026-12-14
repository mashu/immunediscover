//! Telling from the header of a genome record which chromosome it belongs
//! to.
//!
//! Genome files name their records differently. UCSC writes `chr14` and
//! `chr14_KI270846v1_alt`; NCBI writes an accession followed by
//! `Homo sapiens chromosome 14, GRCh38.p14 Primary Assembly`; Ensembl
//! writes `14 dna:chromosome ...`, and `CHR_HSCHR14_3_CTG1 dna:chromosome
//! ...` for an alternate locus. All of them are understood here, for
//! whatever chromosomes a genome has: no list of chromosomes is built in.

/// The chromosome a record belongs to (`"14"`, `"X"`), or `None` for
/// records that belong to none or do not say (unplaced scaffolds, the
/// mitochondrion of an NCBI file, an Ensembl patch named after its issue).
pub fn chromosome_of(header: &str) -> Option<String> {
    let name = header.split_ascii_whitespace().next().unwrap_or("");
    let upper = name.to_ascii_uppercase();
    // Ensembl, alternate loci and patches: CHR_HSCHR14_3_CTG1 holds the
    // chromosome behind the letters of the species; CHR_HG2030_PATCH
    // holds none.
    if let Some(rest) = upper.strip_prefix("CHR_") {
        let at = rest.find("CHR")? + "CHR".len();
        let rest = &rest[at..];
        let digits = rest.bytes().take_while(u8::is_ascii_digit).count();
        return if digits > 0 {
            Some(rest[..digits].to_string())
        } else {
            label(rest)
        };
    }
    // The word in full: chromosome14, CHROMOSOME_IV. Alone, it is the
    // first word of a description (see below).
    if let Some(rest) = upper.strip_prefix("CHROMOSOME") {
        let rest = rest.trim_start_matches(['_', '-', '.']);
        if !rest.is_empty() {
            return label(rest);
        }
    } else if let Some(rest) = upper.strip_prefix("CHR") {
        // UCSC: chr14, chr14_GL000009v2_random, chrUn_KI270302v1.
        return label(rest);
    }
    // Ensembl: the name is the chromosome itself.
    if is_chromosome_name(&upper) {
        return Some(upper);
    }
    // Ensembl says of a record whether it is a chromosome.
    if ["dna:", "dna_sm:", "dna_rm:"]
        .iter()
        .any(|kind| header.contains(&format!(" {kind}chromosome ")))
    {
        return label(&upper);
    }
    // NCBI: "... chromosome 14, ..." in the description. A space is put
    // before the header, so that the word is found at its start too; in
    // lower case the header has as many bytes, and the position holds.
    let lower = format!(" {}", header.to_ascii_lowercase());
    let word = " chromosome ";
    let at = lower.find(word)? + word.len() - 1;
    label(&header.get(at..)?.to_ascii_uppercase())
}

/// The letters and digits `text` starts with, as the name of a
/// chromosome; `None` if there are none, or for `Un`, which UCSC writes
/// for pieces that belong to no chromosome.
fn label(text: &str) -> Option<String> {
    let end = text
        .find(|c: char| !c.is_ascii_alphanumeric())
        .unwrap_or(text.len());
    let found = &text[..end];
    (!found.is_empty() && found != "UN").then(|| found.to_string())
}

/// Whether a record name in upper case is that of a chromosome as it
/// stands: a number, with a letter behind it or not (`14`, `2A`), one of
/// the letters chromosomes are called by, or a Roman numeral.
fn is_chromosome_name(name: &str) -> bool {
    let digits = name.bytes().take_while(u8::is_ascii_digit).count();
    let rest = &name.as_bytes()[digits..];
    if (1..=2).contains(&digits) {
        return rest.is_empty() || (rest.len() == 1 && rest[0].is_ascii_uppercase());
    }
    if digits > 0 || name.is_empty() {
        return false;
    }
    matches!(name, "X" | "Y" | "Z" | "W" | "M" | "MT")
        || (name.len() <= 5 && name.bytes().all(|letter| b"IVX".contains(&letter)))
}

/// The chromosome a user asks for, from `14`, `chr14` or `chromosome 14`.
pub fn wanted_chromosome(text: &str) -> String {
    let trimmed = text.trim();
    let lower = trimmed.to_ascii_lowercase();
    let rest = ["chromosome", "chr"]
        .iter()
        .find_map(|prefix| lower.strip_prefix(prefix).map(|_| &trimmed[prefix.len()..]))
        .unwrap_or(trimmed);
    rest.trim().to_ascii_uppercase()
}

/// The name under which two ways of writing a chromosome are the same:
/// upper case, and `M` for the mitochondrion, which Ensembl calls `MT`.
pub fn compared(chromosome: &str) -> String {
    let upper = chromosome.trim().to_ascii_uppercase();
    if upper == "MT" {
        "M".to_string()
    } else {
        upper
    }
}

/// A key that puts chromosomes in their usual order: the numbered ones
/// by number, then the others by name, then (for `None`) the records
/// that belong to no chromosome.
pub fn in_order(chromosome: Option<&str>) -> (u8, u64, String) {
    let Some(name) = chromosome else {
        return (2, 0, String::new());
    };
    let name = compared(name);
    let digits = name.bytes().take_while(u8::is_ascii_digit).count();
    match name[..digits].parse::<u64>() {
        Ok(number) => (0, number, name[digits..].to_string()),
        Err(_) => (1, 0, name),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_three_common_ways_of_naming_records_are_understood() {
        let cases = [
            ("chr14", Some("14")),
            ("chr14_KI270846v1_alt", Some("14")),
            ("chr14_GL000009v2_random", Some("14")),
            ("chrX", Some("X")),
            ("chrUn_KI270302v1", None),
            ("chrM", Some("M")),
            (
                "NC_000014.9 Homo sapiens chromosome 14, GRCh38.p14 Primary Assembly",
                Some("14"),
            ),
            (
                "NT_187600.1 Homo sapiens chromosome 14 genomic contig, GRCh38.p14 alternate locus group ALT_REF_LOCI_1 HSCHR14_3_CTG1",
                Some("14"),
            ),
            (
                "NC_060938.1 Homo sapiens isolate CHM13 chromosome 14, alternate assembly T2T-CHM13v2.0",
                Some("14"),
            ),
            ("NC_000001.11 Homo sapiens chromosome 1, GRCh38.p14 Primary Assembly", Some("1")),
            ("NT_187361.1 Homo sapiens unplaced genomic scaffold, GRCh38.p14 Primary Assembly HSCHRUN_RANDOM_CTG1", None),
            ("NC_012920.1 Homo sapiens mitochondrion, complete genome", None),
            ("14 dna:chromosome chromosome:GRCh38:14:1:107043718:1 REF", Some("14")),
            ("X dna:chromosome chromosome:GRCh38:X:1:156040895:1 REF", Some("X")),
            ("KI270728.1 dna:scaffold scaffold:GRCh38:KI270728.1:1:1872759:1 REF", None),
        ];
        for (header, expected) in cases {
            assert_eq!(chromosome_of(header).as_deref(), expected, "{header}");
        }
    }

    #[test]
    fn alternate_loci_of_ensembl_belong_to_their_chromosome() {
        let cases = [
            (
                "CHR_HSCHR14_3_CTG1 dna:chromosome chromosome:GRCh38:CHR_HSCHR14_3_CTG1:1:107043718:1 HAP",
                Some("14"),
            ),
            ("CHR_HSCHR14_7_CTG1", Some("14")),
            ("CHR_HSCHR6_MHC_APD_CTG1", Some("6")),
            ("CHR_HSCHRX_2_CTG12", Some("X")),
            // The chromosome is the number, whatever is written behind it.
            ("CHR_HSCHR19KIR_ABC08_A1_HAP_CTG3_1", Some("19")),
            ("CHR_MMCHR1_CHORI29_IDD5_1", Some("1")),
            // A patch named after its issue does not say where it belongs.
            (
                "CHR_HG2030_PATCH dna:chromosome chromosome:GRCh38:CHR_HG2030_PATCH:1:133822201:1 HAP",
                None,
            ),
            ("CHR_HSCHRUN_RANDOM_CTG1", None),
            // A scaffold of Ensembl is named by its accession alone.
            ("GL000009.2 dna:scaffold scaffold:GRCh38:GL000009.2:1:201709:1 REF", None),
        ];
        for (header, expected) in cases {
            assert_eq!(chromosome_of(header).as_deref(), expected, "{header}");
        }
    }

    #[test]
    fn chromosomes_of_other_genomes_are_understood_too() {
        let cases = [
            // Dog, chicken, chimpanzee, fly, yeast.
            ("chr26", Some("26")),
            ("chr30", Some("30")),
            ("chr38", Some("38")),
            ("chrZ", Some("Z")),
            ("chrW_NW_020110165v1_random", Some("W")),
            ("chr2A", Some("2A")),
            ("2B dna:chromosome chromosome:Pan_tro_3.0:2B:1:133216015:1 REF", Some("2B")),
            ("chr2L", Some("2L")),
            ("chrIV", Some("IV")),
            ("IV dna:chromosome chromosome:R64-1-1:IV:1:1531933:1 REF", Some("IV")),
            ("26", Some("26")),
            ("MT dna:chromosome chromosome:GRCh38:MT:1:16569:1 REF", Some("MT")),
            ("LG12 dna:chromosome chromosome:ASM:LG12:1:20000000:1 REF", Some("LG12")),
            (
                "NC_006608.4 Canis lupus familiaris isolate Tasha breed boxer chromosome 26, Dog10K_Boxer_Tasha",
                Some("26"),
            ),
            (
                "NC_072399.2 Pan troglodytes isolate AG18354 chromosome 2A, NHGRI_mPanTro3-v2.0_pri",
                Some("2A"),
            ),
            // Not chromosomes: a contig named by a long number, an
            // accession, a name that only holds the word.
            ("chromosome 7 of a genome put together at home", Some("7")),
            ("chromosome14", Some("14")),
            ("CHROMOSOME_IV", Some("IV")),
            ("12345", None),
            ("NW_003315905.1", None),
            ("contig_17 dna:contig", None),
            ("", None),
            ("chr", None),
            ("chr_", None),
            // Letters that are not plain do no harm.
            ("aa\u{e9}14 a record", None),
            ("\u{e9}\u{e9} chromosome \u{e9}", None),
        ];
        for (header, expected) in cases {
            assert_eq!(chromosome_of(header).as_deref(), expected, "{header}");
        }
    }

    #[test]
    fn chromosomes_are_compared_and_put_in_order_by_their_names() {
        assert_eq!(compared("mt"), "M");
        assert_eq!(compared("M"), "M");
        assert_eq!(compared(" x "), "X");
        let mut names = vec![
            None,
            Some("X"),
            Some("10"),
            Some("2"),
            Some("MT"),
            Some("2A"),
            Some("1"),
            Some("Y"),
            Some("22"),
        ];
        names.sort_by_key(|name| in_order(*name));
        let expected = [
            Some("1"),
            Some("2"),
            Some("2A"),
            Some("10"),
            Some("22"),
            Some("MT"),
            Some("X"),
            Some("Y"),
            None,
        ];
        assert_eq!(names, expected);
    }

    #[test]
    fn chromosome_one_is_not_chromosome_fourteen() {
        let fourteen = "NC_000014.9 Homo sapiens chromosome 14, GRCh38.p14 Primary Assembly";
        assert_ne!(chromosome_of(fourteen).unwrap(), wanted_chromosome("1"));
        assert_eq!(
            chromosome_of(fourteen).unwrap(),
            wanted_chromosome("chromosome 14")
        );
    }

    #[test]
    fn the_wanted_chromosome_can_be_written_in_several_ways() {
        for text in ["14", "chr14", "Chr14", "chromosome 14", " 14 "] {
            assert_eq!(wanted_chromosome(text), "14", "{text}");
        }
        assert_eq!(wanted_chromosome("x"), "X");
        assert_eq!(wanted_chromosome("chromosome 22"), "22");
    }
}
