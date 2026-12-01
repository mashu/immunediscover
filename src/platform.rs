//! What differs between a computer and a web browser.
//!
//! Compiled to WebAssembly (`wasm32-wasip1`) the program runs inside a
//! browser tab, for the web app: one run at a time, on one thread, with
//! files the page hands to it, and without other programs to start.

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
/// starts its threads by itself when first used. Where threads cannot be
/// started, the work is done on the thread that asks for it.
pub fn prepare_work_pool() {
    #[cfg(all(target_family = "wasm", not(target_feature = "atomics")))]
    {
        // Already prepared: nothing to do.
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .use_current_thread()
            .build_global();
    }
}
