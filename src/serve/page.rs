//! The files of the web app that were built into the program.

/// The page itself, which `/` stands for.
pub const INDEX: &str = "index.html";

/// One file of the page.
#[derive(Debug, Clone, Copy)]
pub struct File<'a> {
    /// Where the page asks for it: `js/main.js`.
    pub path: &'a str,
    /// Its content, gzip-compressed when `packed`.
    pub body: &'a [u8],
    pub packed: bool,
    /// Changes when the content does.
    pub tag: &'a str,
}

/// The page as it was when the program was built, or none when the
/// program was built without it (`build.rs`).
pub fn built_in() -> Option<&'static [File<'static>]> {
    #[cfg(feature = "serve")]
    {
        static FILES: &[File<'static>] = include!(concat!(env!("OUT_DIR"), "/page/files.rs"));
        Some(FILES)
    }
    #[cfg(not(feature = "serve"))]
    {
        None
    }
}
