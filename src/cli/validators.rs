//! Checks of option values. A refused value is answered with what is
//! allowed, in words: the message follows clap's "invalid value '…' for
//! '--option <NAME>':".
//!
//! A value that is wrong in itself is refused here, before a file is
//! opened, so that a mistyped value is a wrong command line in every
//! command. Numbers are read by the functions of this file. A value that
//! is text for a command (a pattern, a region of a genome, the parts of
//! the recombination signal) is read by the rule of the command that uses
//! it, and handed on as it was typed.

use crate::commands::preprocess::array_index::Requested;
use crate::commands::search::exact::RssElement;
use crate::commands::search::genome::source::Region;
use crate::commands::table::common::Pattern;
use crate::seq::GeneType;

use super::presets::Preset;

/// A number that can be compared with others. `NaN` and the infinities
/// are none, and neither is a number written with digits that is too
/// large to be told from infinity (`1e400`).
fn number(text: &str) -> Result<f64, String> {
    match text.trim().parse::<f64>() {
        Ok(value) if value.is_finite() => Ok(value),
        Ok(value) if value.is_infinite() && text.bytes().any(|byte| byte.is_ascii_digit()) => {
            Err("this number is too large".to_string())
        }
        _ => Err("this is not a number".to_string()),
    }
}

/// A whole number, written in digits.
fn whole(text: &str) -> Result<i64, String> {
    let text = text.trim();
    if let Ok(value) = text.parse::<i64>() {
        return Ok(value);
    }
    let digits = text.strip_prefix(['-', '+']).unwrap_or(text);
    let why = if !digits.is_empty() && digits.bytes().all(|byte| byte.is_ascii_digit()) {
        "this number has too many digits"
    } else if number(text).is_ok() {
        "a whole number is needed here (no decimals)"
    } else {
        "this is not a whole number"
    };
    Err(why.to_string())
}

/// A whole number as a size, on a computer whose sizes may be smaller
/// than the number (the web app counts in 32 bits).
fn size(value: i64) -> Result<usize, String> {
    usize::try_from(value).map_err(|_| "this number is too large".to_string())
}

/// Any number, also below zero.
pub fn any_number(text: &str) -> Result<f64, String> {
    number(text).map_err(|e| format!("{e}; give a number, for example 3 or -1.5"))
}

/// A share in `[0, 1]`.
pub fn share(text: &str) -> Result<f64, String> {
    let hint = "give a share between 0 and 1, for example 0.1 for 10 %";
    let value = number(text.trim_end_matches('%')).map_err(|e| format!("{e}; {hint}"))?;
    if text.trim_end().ends_with('%') {
        Err(format!(
            "write it as a share without the % sign: {}",
            value / 100.0
        ))
    } else if (0.0..=1.0).contains(&value) {
        Ok(value)
    } else {
        Err(format!("it is outside 0 to 1; {hint}"))
    }
}

/// A share in `(0, 1]`.
pub fn positive_share(text: &str) -> Result<f64, String> {
    let value = share(text)?;
    if value > 0.0 {
        Ok(value)
    } else {
        Err("it must be larger than 0 (and at most 1)".to_string())
    }
}

/// A share in per cent, from 0 to 100.
pub fn percent(text: &str) -> Result<f64, String> {
    number(text.trim_end().trim_end_matches('%'))
        .ok()
        .filter(|value| (0.0..=100.0).contains(value))
        .ok_or_else(|| "a share in % is a number between 0 and 100".to_string())
}

/// A number `>= 0`.
pub fn non_negative(text: &str) -> Result<f64, String> {
    let value = number(text)?;
    if value >= 0.0 {
        Ok(value)
    } else {
        Err("it must not be negative".to_string())
    }
}

/// A whole number `>= 0`.
pub fn non_negative_integer(text: &str) -> Result<i64, String> {
    match whole(text)? {
        value if value >= 0 => Ok(value),
        _ => Err("it must not be negative; give 0 or a larger whole number".to_string()),
    }
}

/// A whole number `>= 1`.
pub fn positive_integer(text: &str) -> Result<i64, String> {
    match whole(text)? {
        value if value >= 1 => Ok(value),
        _ => Err("the smallest allowed value is 1".to_string()),
    }
}

/// A whole number `>= 0`, as a size.
pub fn count(text: &str) -> Result<usize, String> {
    non_negative_integer(text).and_then(size)
}

/// A whole number `>= 1`, as a size.
pub fn positive_count(text: &str) -> Result<usize, String> {
    positive_integer(text).and_then(size)
}

/// A base quality: a whole number from 0 to 93, the range a FASTQ file
/// can hold.
pub fn quality(text: &str) -> Result<u8, String> {
    whole(text)
        .ok()
        .and_then(|value| u8::try_from(value).ok())
        .filter(|value| *value <= 93)
        .ok_or_else(|| "a quality is a whole number between 0 and 93".to_string())
}

/// A whole number as a score of the aligner, which counts in 32 bits.
fn score(value: i64) -> Result<i32, String> {
    i32::try_from(value).map_err(|_| "this number is too large".to_string())
}

/// A score or cost of the aligner: a whole number `>= 1`.
pub fn positive_score(text: &str) -> Result<i32, String> {
    positive_integer(text).and_then(score)
}

/// A cost of the aligner that may be 0.
pub fn non_negative_score(text: &str) -> Result<i32, String> {
    non_negative_integer(text).and_then(score)
}

/// A port of a computer: a whole number from 0 to 65535. With 0 the
/// system picks a port that is free.
pub fn port(text: &str) -> Result<u16, String> {
    whole(text)
        .ok()
        .and_then(|value| u16::try_from(value).ok())
        .ok_or_else(|| "a port is a whole number between 0 and 65535".to_string())
}

/// The kind of gene, V, D or J, in capital or small letters.
pub fn gene_type(text: &str) -> Result<GeneType, String> {
    text.parse::<GeneType>().map_err(|error| error.to_string())
}

/// The settings of `discover alleles` that are tuned for a kind of gene.
/// The kind is written as everywhere else.
pub fn preset(text: &str) -> Result<Preset, String> {
    gene_type(text).map(|gene| match gene {
        GeneType::V => Preset::V,
        GeneType::D => Preset::D,
        GeneType::J => Preset::J,
    })
}

/// A value that a command reads by a rule of its own: the value as it
/// was typed when the rule takes it, and else what the rule says.
fn read_by<T>(
    text: &str,
    rule: impl FnOnce(&str) -> crate::error::Result<T>,
) -> Result<String, String> {
    rule(text)
        .map(|_| text.to_string())
        .map_err(|error| error.to_string())
}

/// A pattern (regular expression).
pub fn pattern(text: &str) -> Result<String, String> {
    read_by(text, Pattern::new)
}

/// The parts of the recombination signal to report, comma-separated.
pub fn rss_parts(text: &str) -> Result<String, String> {
    read_by(text, RssElement::parse_list)
}

/// A stretch of a genome, written as for a genome browser.
pub fn region(text: &str) -> Result<String, String> {
    read_by(text, Region::parse)
}

/// An array index in bases, or `auto`.
pub fn array_index(text: &str) -> Result<String, String> {
    read_by(text, Requested::of)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shares_are_between_zero_and_one() {
        assert_eq!(share("0.25"), Ok(0.25));
        assert_eq!(share("1"), Ok(1.0));
        assert!(share("10").unwrap_err().contains("outside 0 to 1"));
        assert!(share("-0.1").unwrap_err().contains("outside 0 to 1"));
        assert_eq!(
            share("10%").unwrap_err(),
            "write it as a share without the % sign: 0.1"
        );
        assert!(share("half").unwrap_err().contains("not a number"));
        assert!(share("NaN").is_err());
        assert!(positive_share("0").unwrap_err().contains("larger than 0"));
    }

    #[test]
    fn counts_are_whole_and_not_negative() {
        assert_eq!(count("0"), Ok(0));
        assert_eq!(positive_count("7"), Ok(7));
        assert!(count("-1").unwrap_err().contains("must not be negative"));
        assert!(count("2.5").unwrap_err().contains("no decimals"));
        assert!(count("many").unwrap_err().contains("not a whole number"));
        assert!(positive_integer("0")
            .unwrap_err()
            .contains("smallest allowed value is 1"));
        assert_eq!(non_negative_score("0"), Ok(0));
        assert!(positive_score("0").is_err());
        assert!(non_negative("-2").is_err());
    }

    /// A number on the command line is one that can be counted or
    /// compared with: what is no number, or cannot be told from the
    /// numbers next to it, is said to be so, each in its own words.
    #[test]
    fn what_is_no_number_is_refused_with_the_reason() {
        for no_number in ["NaN", "nan", "inf", "-inf", "infinity", "", "x", "1,5"] {
            assert_eq!(
                any_number(no_number).unwrap_err(),
                "this is not a number; give a number, for example 3 or -1.5",
                "'{no_number}'"
            );
            assert!(share(no_number).is_err(), "'{no_number}'");
            assert!(non_negative(no_number).is_err(), "'{no_number}'");
            assert_eq!(
                count(no_number).unwrap_err(),
                "this is not a whole number",
                "'{no_number}'"
            );
        }
        // 1e400 is written like a number, but no number of the computer
        // is that large.
        for too_large in ["1e400", "-1e400"] {
            assert!(
                any_number(too_large)
                    .unwrap_err()
                    .starts_with("this number is too large"),
                "{too_large}"
            );
            assert!(share(too_large).is_err() && non_negative(too_large).is_err());
        }
        assert_eq!(any_number("-1.5"), Ok(-1.5));
        assert_eq!(any_number(" 3 "), Ok(3.0));
        assert_eq!(any_number("1e3"), Ok(1000.0));
        // The largest whole number that is read has 19 digits.
        assert_eq!(positive_integer("9223372036854775807"), Ok(i64::MAX));
        for many_digits in ["9223372036854775808", "-99999999999999999999"] {
            assert_eq!(
                non_negative_integer(many_digits).unwrap_err(),
                "this number has too many digits",
                "{many_digits}"
            );
        }
    }

    #[test]
    fn shares_in_per_cent_and_scores_have_their_ranges() {
        assert_eq!(percent("0"), Ok(0.0));
        assert_eq!(percent("12.5"), Ok(12.5));
        assert_eq!(percent("100%"), Ok(100.0));
        for wrong in ["100.5", "-1", "NaN", "inf", "ten"] {
            assert_eq!(
                percent(wrong).unwrap_err(),
                "a share in % is a number between 0 and 100",
                "{wrong}"
            );
        }
        // The aligner counts its scores in 32 bits.
        assert_eq!(positive_score("2147483647"), Ok(i32::MAX));
        assert_eq!(
            positive_score("2147483648").unwrap_err(),
            "this number is too large"
        );
        assert_eq!(non_negative_score("0"), Ok(0));
    }

    #[test]
    fn qualities_and_ports_have_their_ranges() {
        assert_eq!(quality("0"), Ok(0));
        assert_eq!(quality("93"), Ok(93));
        for wrong in ["94", "-1", "300", "2.5", "high"] {
            assert_eq!(
                quality(wrong).unwrap_err(),
                "a quality is a whole number between 0 and 93",
                "{wrong}"
            );
        }
        assert_eq!(port("0"), Ok(0));
        assert_eq!(port("65535"), Ok(65535));
        for wrong in ["65536", "-1", "80.5", "http"] {
            assert_eq!(
                port(wrong).unwrap_err(),
                "a port is a whole number between 0 and 65535",
                "{wrong}"
            );
        }
    }

    /// The kind of gene is one of three letters, and the settings tuned
    /// for it are named by the same letters.
    #[test]
    fn the_kind_of_gene_is_v_d_or_j_in_either_case() {
        assert_eq!(gene_type("V"), Ok(GeneType::V));
        assert_eq!(gene_type("d"), Ok(GeneType::D));
        assert_eq!(preset("J"), Ok(Preset::J));
        assert_eq!(preset("v"), Ok(Preset::V));
        assert_eq!(preset("D"), Ok(Preset::D));
        for wrong in ["", "X", "VD", "IGHV"] {
            assert_eq!(gene_type(wrong).unwrap_err(), "the gene type is V, D or J");
            assert_eq!(preset(wrong).unwrap_err(), "the gene type is V, D or J");
        }
    }

    /// Text that a command reads by a rule comes through as it was
    /// typed, and what the rule does not take is refused in its words.
    #[test]
    fn text_for_a_command_is_read_by_the_rule_of_the_command() {
        assert_eq!(pattern(r"^IGHV1-69\*"), Ok(r"^IGHV1-69\*".to_string()));
        assert!(pattern("([")
            .unwrap_err()
            .starts_with("'([' is not a valid pattern (regular expression)"));
        assert_eq!(
            rss_parts("heptamer,nonamer"),
            Ok("heptamer,nonamer".to_string())
        );
        assert!(rss_parts("heptamer,banana")
            .unwrap_err()
            .starts_with("'banana' is no part of the recombination signal"));
        assert_eq!(
            region("chr2:88500000-90500000"),
            Ok("chr2:88500000-90500000".to_string())
        );
        for wrong in ["chr2", "chr2:5", "chr2:9-3", "chr2:0-3", ":1-2"] {
            assert!(
                region(wrong)
                    .unwrap_err()
                    .starts_with(&format!("'{wrong}' is not a region")),
                "{wrong}"
            );
        }
        assert_eq!(array_index("auto"), Ok("auto".to_string()));
        assert_eq!(array_index("ggatccga"), Ok("ggatccga".to_string()));
        assert!(array_index("GGAT|CCGA")
            .unwrap_err()
            .contains("'GGAT|CCGA' is no array index, because '|' is no base"));
    }
}
