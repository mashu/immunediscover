//! What differs between a computer and a web browser.
//!
//! Compiled to WebAssembly (`wasm32-wasip1`) the program runs inside a
//! browser tab, for the web app: one run at a time, with files the page
//! hands to it, without other programs to start, and with threads only
//! where the page provides them.

/// The number of this process. A browser tab has none: it is always 1.
pub fn process_id() -> u32 {
    if cfg!(target_family = "wasm") {
        1
    } else {
        std::process::id()
    }
}

/// Whether other runs of the program can be going on beside this one.
pub fn other_runs_possible() -> bool {
    !cfg!(target_family = "wasm")
}

/// Prepare the pool that work is spread over. On a computer the pool
/// starts its threads by itself when first used.
///
/// In a browser tab threads exist only when the page provides them: it
/// then says how many in `RAYON_NUM_THREADS`, and the pool starts that
/// many. Without that word the work is done on the thread that asks for
/// it, and no thread is ever started.
pub fn prepare_work_pool() {
    #[cfg(target_family = "wasm")]
    {
        let given = std::env::var("RAYON_NUM_THREADS")
            .ok()
            .and_then(|threads| threads.parse::<usize>().ok())
            .unwrap_or(1);
        if given <= 1 {
            // Already prepared: nothing to do.
            let _ = rayon::ThreadPoolBuilder::new()
                .num_threads(1)
                .use_current_thread()
                .build_global();
        }
    }
}
