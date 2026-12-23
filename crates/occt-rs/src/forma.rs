//! Drop-in replacement for the Python Open CASCADE workers of Forma 3D
//! (`cad.py`, `cad_enclosure.py`, `cad_intersection.py` and the Img2CAD
//! `worker.py`), with the same files in the working directory: `job.json` and
//! `input.<format>` in, `result.<format>` or `result.json` out, and on failure
//! `error.txt` and a non-zero exit. The `occt-forma` binary is the program
//! Forma starts in place of Python.
//!
//! Every answer is exact kernel geometry. A request the kernel cannot satisfy
//! exactly is refused, never approximated by a mesh.

mod display;
mod exchange_ops;
mod features;
mod gaps;
mod intersection;
pub mod json;
mod missing;
mod nurbs;
mod shape;

use std::path::Path;

use occt_core::KernelError;

use json::Value;

/// Longest message Forma reads, in characters.
const MESSAGE_LIMIT: usize = 400;

/// Why a request was not carried out. The message is what `error.txt` holds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Refusal {
    message: String,
}

impl Refusal {
    #[must_use]
    pub fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
        }
    }

    /// A request this kernel cannot answer exactly.
    #[must_use]
    pub fn unsupported(what: impl std::fmt::Display) -> Self {
        Self::new(format!("unsupported：occt-forma 尚未支援 {what}"))
    }

    /// `context` with the cause; a kernel limit keeps its own wording.
    #[must_use]
    pub fn kernel(context: &str, error: &KernelError) -> Self {
        match error {
            KernelError::UnsupportedOperation { detail } => {
                Self::new(format!("{context}（unsupported：{detail}）"))
            }
            other => Self::new(format!("{context}（{other}）")),
        }
    }

    #[must_use]
    pub fn message(&self) -> &str {
        &self.message
    }

    /// The first 400 characters, as the Python worker writes them.
    #[must_use]
    pub fn report(&self) -> String {
        self.message.chars().take(MESSAGE_LIMIT).collect()
    }
}

impl std::fmt::Display for Refusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for Refusal {}

fn require(condition: bool, message: &str) -> Result<(), Refusal> {
    if condition {
        Ok(())
    } else {
        Err(Refusal::new(message))
    }
}

fn read_file(path: &Path, limit: u64) -> Result<Vec<u8>, Refusal> {
    let size = std::fs::metadata(path)
        .map_err(|e| Refusal::new(format!("{}: {e}", path.display())))?
        .len();
    require(size <= limit, "輸入檔過大")?;
    std::fs::read(path).map_err(|e| Refusal::new(format!("{}: {e}", path.display())))
}

fn write_file(path: &Path, data: &[u8]) -> Result<(), Refusal> {
    std::fs::write(path, data).map_err(|e| Refusal::new(format!("{}: {e}", path.display())))
}

/// Carries out one request of the operation named `op`.
fn dispatch(cfg: &Value, dir: &Path) -> Result<(), Refusal> {
    match cfg.field("op")?.str()? {
        op @ ("shell" | "shell-step" | "shell-audit") => Err(Refusal::unsupported(op)),
        "intersection" => intersection::intersect(cfg, dir),
        "solid-gaps" => gaps::gaps(cfg, dir),
        "precision" => features::precision(cfg, dir),
        "export" => exchange_ops::encode(cfg, dir),
        "sew" => exchange_ops::sew(cfg, dir),
        // As in the Python worker, anything else reads a file.
        _ => exchange_ops::decode(cfg, dir),
    }
}

/// Carries out `dir/job.json`.
pub fn run(dir: &Path) -> Result<(), Refusal> {
    let data = read_file(&dir.join("job.json"), json::MAX_BYTES)?;
    dispatch(&json::parse(&data)?, dir)
}
