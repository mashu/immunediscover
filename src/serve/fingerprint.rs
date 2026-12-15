//! FNV-1a: a number that changes when the content does. It tells
//! versions apart and nothing more; it is no defence against anybody
//! who wants two contents to give the same number.
//!
//! Two places use it, and this file is both: the build (`build.rs`
//! takes it in as a module of its own) for the build of the program and
//! the tag of every file of the page, and `serve` for the version of
//! the page and the tag of the page with its notes.

/// Where FNV-1a starts (its offset basis).
pub const FNV_START: u64 = 0xcbf2_9ce4_8422_2325;

/// FNV-1a, continued from `hash` over `bytes`.
pub fn fnv(hash: u64, bytes: &[u8]) -> u64 {
    bytes.iter().fold(hash, |hash, byte| {
        (hash ^ u64::from(*byte)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// A number that changes when the content does (FNV-1a): the browser
/// asks with it whether its copy of a file is still the one served.
pub fn fingerprint(content: &[u8]) -> u64 {
    fnv(FNV_START, content)
}
