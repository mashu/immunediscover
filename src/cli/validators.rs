//! Checks of option values. A refused value is answered with what is
//! allowed, in words: the message follows clap's "invalid value '…' for
//! '--option <NAME>':".

fn number(text: &str) -> Result<f64, String> {
    match text.trim().parse::<f64>() {
        Ok(value) if value.is_finite() => Ok(value),
        _ => Err("this is not a number".to_string()),
    }
}

fn whole(text: &str) -> Result<i64, String> {
    let text = text.trim();
    text.parse::<i64>().map_err(|_| {
        if text.parse::<f64>().is_ok() {
            "a whole number is needed here (no decimals)".to_string()
        } else {
            "this is not a whole number".to_string()
        }
    })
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
    non_negative_integer(text).map(|v| v as usize)
}

/// A whole number `>= 1`, as a size.
pub fn positive_count(text: &str) -> Result<usize, String> {
    positive_integer(text).map(|v| v as usize)
}

/// A base quality: a whole number from 0 to 93, the range a FASTQ file
/// can hold.
pub fn quality(text: &str) -> Result<u8, String> {
    match whole(text)? {
        value @ 0..=93 => Ok(value as u8),
        _ => Err("a quality is a whole number between 0 and 93".to_string()),
    }
}

/// A score or cost of the aligner: a whole number `>= 1`.
pub fn positive_score(text: &str) -> Result<i32, String> {
    positive_integer(text).and_then(|v| i32::try_from(v).map_err(|_| "it is too large".to_string()))
}

/// A cost of the aligner that may be 0.
pub fn non_negative_score(text: &str) -> Result<i32, String> {
    non_negative_integer(text)
        .and_then(|v| i32::try_from(v).map_err(|_| "it is too large".to_string()))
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
}
