//! Hooks that come with the package.

use std::error::Error;
use std::io::Write;
use std::path::PathBuf;

use super::data::AnyData;
use super::step::{Hook, Phase, StepEvent};

type HookResult = Result<(), Box<dyn Error + Send + Sync>>;

/// Writes one line for each step when it ends (and each warning):
///
/// ```text
/// [1/3] Reconstruct(tolerance 0.001) ... 0.05 s
/// [2/3] warning: ...
/// ```
pub struct Progress<W: Write> {
    out: W,
}

impl Progress<std::io::Stdout> {
    /// Progress to the standard output.
    pub fn stdout() -> Progress<std::io::Stdout> {
        Progress { out: std::io::stdout() }
    }
}

impl<W: Write> Progress<W> {
    /// Progress to `out`.
    pub fn new(out: W) -> Progress<W> {
        Progress { out }
    }

    /// The writer.
    pub fn into_inner(self) -> W {
        self.out
    }
}

/// The text that [`Progress`] writes for an event (`None`: nothing).
pub fn progress_line(e: &StepEvent<'_>) -> Option<String> {
    match e.phase {
        Phase::Start => None,
        Phase::End => Some(format!("[{}/{}] {} ... {:.2} s\n", e.position, e.total, e.step.describe(), e.seconds)),
        Phase::Warning(w) => Some(format!("[{}/{}] warning: {}: {}\n", e.position, e.total, e.step.describe(), w)),
    }
}

impl<W: Write> Hook for Progress<W> {
    fn on_event(&mut self, e: &StepEvent<'_>) -> HookResult {
        if let Some(l) = progress_line(e) {
            self.out.write_all(l.as_bytes())?;
            self.out.flush()?;
        }
        Ok(())
    }
}

/// Writes the NJOY listing of each step when it ends.
pub struct Log<W: Write> {
    out: W,
}

impl Log<std::io::Stdout> {
    /// Listings to the standard output.
    pub fn stdout() -> Log<std::io::Stdout> {
        Log { out: std::io::stdout() }
    }
}

impl<W: Write> Log<W> {
    /// Listings to `out`.
    pub fn new(out: W) -> Log<W> {
        Log { out }
    }

    /// The writer.
    pub fn into_inner(self) -> W {
        self.out
    }
}

/// The text that [`Log`] writes for an event (`None`: nothing).
pub fn log_text(e: &StepEvent<'_>) -> Option<String> {
    match (e.phase, e.output) {
        (Phase::End, Some(out)) => {
            Some(format!("==== [{}/{}] {} ====\n{}", e.position, e.total, e.step.describe(), out.last_listing()))
        }
        _ => None,
    }
}

impl<W: Write> Hook for Log<W> {
    fn on_event(&mut self, e: &StepEvent<'_>) -> HookResult {
        if let Some(t) = log_text(e) {
            self.out.write_all(t.as_bytes())?;
            self.out.flush()?;
        }
        Ok(())
    }
}

/// Writes the result of each step to a file in a folder:
/// `01-reconstruct.endf`, `02-broaden.endf`, ... (a product in its own
/// format: `.dtf`, `.powr`, `.resxs`).
pub struct WriteEach {
    folder: PathBuf,
    format: Option<String>,
    written: Vec<PathBuf>,
}

impl WriteEach {
    /// Write to `folder` (it must exist) in the ENDF format.
    pub fn new(folder: impl Into<PathBuf>) -> WriteEach {
        WriteEach { folder: folder.into(), format: None, written: Vec::new() }
    }

    /// Write in the format `format`.
    pub fn format(mut self, format: &str) -> WriteEach {
        self.format = Some(format.to_string());
        self
    }

    /// The files that were written, in order.
    pub fn written(&self) -> &[PathBuf] {
        &self.written
    }
}

impl Hook for WriteEach {
    fn on_event(&mut self, e: &StepEvent<'_>) -> HookResult {
        let (Phase::End, Some(out)) = (e.phase, e.output) else { return Ok(()) };
        let ext = match out {
            AnyData::Product(p) => p.what().to_string(),
            _ => match self.format.as_deref() {
                None | Some("endf") => "endf".to_string(),
                Some(f) => f.to_string(),
            },
        };
        let name = format!("{:02}-{}.{}", e.position, e.step.name().to_ascii_lowercase(), ext);
        let path = self.folder.join(name);
        let format = if matches!(out, AnyData::Product(_)) { None } else { self.format.as_deref() };
        std::fs::write(&path, out.to_bytes(format)?)?;
        self.written.push(path);
        Ok(())
    }
}
