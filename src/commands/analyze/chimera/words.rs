//! Numbers as the messages and the reasons of `analyze chimera` say them.

pub fn donors(count: usize) -> String {
    format!("{count} donor{}", if count == 1 { "" } else { "s" })
}

/// A probability in words: nothing is ever 0 % or 100 % sure.
pub fn chance(probability: f64) -> String {
    if probability > 0.99 {
        "over 99 %".to_string()
    } else if probability < 0.01 {
        "under 1 %".to_string()
    } else {
        format!("{:.0} %", 100.0 * probability)
    }
}

pub fn percent(share: f64) -> String {
    let percent = 100.0 * share;
    if percent >= 10.0 {
        format!("{percent:.0} %")
    } else {
        format!("{percent:.1} %")
    }
}
