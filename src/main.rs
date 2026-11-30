//! `immunediscover` command-line entry point.

use std::process::ExitCode;

fn main() -> ExitCode {
    match immunediscover::cli::main() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            let args: Vec<String> = std::env::args().skip(1).collect();
            eprintln!("{}", immunediscover::cli::failure_report(&error, &args));
            ExitCode::FAILURE
        }
    }
}
