//! The program Forma 3D starts in place of Python. It takes the arguments Forma
//! passes to its interpreter (`-I -B cad.py`, or `-I worker.py step|brep` for
//! Img2CAD), ignores the script, and answers the request in the working
//! directory.

use std::path::Path;
use std::process::ExitCode;

use occt_rs::forma;

enum Mode {
    Cad,
    Model { step: bool },
}

fn mode(args: &[String]) -> Mode {
    match args.iter().position(|a| a.ends_with("worker.py")) {
        Some(at) => Mode::Model {
            step: args.get(at + 1).is_some_and(|a| a == "step"),
        },
        None => Mode::Cad,
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a == "--version") {
        println!("occt-forma {}", env!("CARGO_PKG_VERSION"));
        return ExitCode::SUCCESS;
    }
    let mode = mode(&args);
    let dir = Path::new(".");
    let outcome = std::panic::catch_unwind(|| match mode {
        Mode::Cad => forma::run(dir),
        Mode::Model { step } => Err(forma::Refusal::unsupported(format!(
            "worker.py (STEP: {step})"
        ))),
    })
    .unwrap_or_else(|_| Err(forma::Refusal::new("occt-forma 內部錯誤")));
    let Err(refusal) = outcome else {
        return ExitCode::SUCCESS;
    };
    let report = refusal.report();
    // Forma reads error.txt; Img2CAD reads the last line of standard error.
    match mode {
        Mode::Cad => {
            if let Err(error) = std::fs::write(dir.join("error.txt"), &report) {
                eprintln!("error.txt: {error}");
            }
        }
        Mode::Model { .. } => eprintln!("\n{report}"),
    }
    ExitCode::FAILURE
}
