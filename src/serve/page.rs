//! The files of the web app that were built into the program.

/// The page itself, which `/` stands for.
pub const INDEX: &str = "index.html";

/// The name of the note in `index.html` that says which version of the
/// page it is. A tab compares its own with that of the page the server
/// has now before it starts a step (`web/js/current.js`).
pub const VERSION_NOTE: &str = "immunediscover-page";

/// `index` with a note (`<meta name="…" content="…">`) at the end of its
/// head, or none when it has no head to put the note in.
pub fn noted(index: &str, name: &str, content: &str) -> Option<String> {
    let escaped = content
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;");
    let at = index.find("</head>")?;
    Some(format!(
        "{}<meta name=\"{name}\" content=\"{escaped}\">\n{}",
        &index[..at],
        &index[at..]
    ))
}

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
