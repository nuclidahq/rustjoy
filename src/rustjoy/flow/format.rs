//! File formats (serializers) of the data types.
//!
//! In memory, all the data is ENDF records on an NJOY tape. A [`Format`]
//! turns the bytes of a file into such a tape, and a tape into bytes. So a
//! new format (for example GNDS) is one more `Format`, and the operations do not
//! change.
//!
//! The formats that are always there:
//!
//! | Name | What | Extensions |
//! |---|---|---|
//! | `endf` | ENDF-6 text (the default) | `endf`, `pendf`, `gendf`, `txt` |
//! | `njoy-binary` | NJOY blocked binary (gfortran records) | `bin`, `njoy` |
//!
//! [`register`] adds a format. When no format is given, the extension of the
//! file name chooses it; when the extension is not known, the first format
//! whose [`Format::detect`] accepts the bytes is used.

use std::io::Read;
use std::path::Path;
use std::sync::{Arc, OnceLock, RwLock};

use crate::api;
use crate::deck::Options;
use crate::tape::{Mode, Tape};

use super::error::{FlowError, Result};
use super::header::looks_binary;

/// The kinds of data that a format can be asked to read or write.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DataKind {
    /// Evaluated data: one material ([`super::Evaluation`]).
    Evaluation,
    /// Evaluated data: many materials ([`super::Library`]).
    Library,
    /// Pointwise data (PENDF).
    Pointwise,
    /// Multigroup data (GENDF).
    Groupwise,
    /// A final output (DTF tables, POWR library, RESXS file).
    Product,
}

impl DataKind {
    /// The name of the data type (`Evaluation`, `Pointwise`, ...).
    pub fn name(&self) -> &'static str {
        match self {
            DataKind::Evaluation => "Evaluation",
            DataKind::Library => "Library",
            DataKind::Pointwise => "Pointwise",
            DataKind::Groupwise => "Groupwise",
            DataKind::Product => "Product",
        }
    }
}

/// A file format.
pub trait Format: Send + Sync {
    /// The name, for example `endf`.
    fn name(&self) -> &str;
    /// The file name extensions (lower case, without the dot).
    fn extensions(&self) -> &[&str];
    /// True if the bytes look like this format.
    fn detect(&self, bytes: &[u8]) -> bool;
    /// True if the format can hold this kind of data.
    fn supports(&self, kind: DataKind) -> bool;
    /// The mode of the tape, if a file of this format is an NJOY tape as it
    /// is: `read` and `write` do not change its bytes. Then a file needs less
    /// memory. (`detect` can get the first megabyte of a file.)
    fn mode(&self) -> Option<Mode> {
        None
    }
    /// The tape of the bytes.
    fn read(&self, bytes: &[u8], kind: DataKind) -> Result<Tape>;
    /// The bytes of the tape.
    fn write(&self, tape: &Tape, kind: DataKind) -> Result<Vec<u8>>;
}

/// The tape in `mode`: the same tape if it is in that mode, else a MODER
/// run.
pub(crate) fn in_mode(tape: &Tape, mode: Mode) -> Result<Tape> {
    if tape.mode == mode {
        return Ok(tape.clone());
    }
    let opts = Options { threads: 1 };
    let r = match mode {
        Mode::Text => api::to_text(tape, &opts),
        Mode::Binary => api::to_binary(tape, &opts),
    };
    r.map(|o| o.tape).map_err(|e| {
        if e.exit_code == crate::cancel::STOPPED {
            // a stop is not an error of the format
            return FlowError::Data(crate::cancel::MESSAGE.into());
        }
        FlowError::Format(format!("mode change failed: {}", e))
    })
}

/// ENDF-6 text.
pub struct Endf;

impl Format for Endf {
    fn name(&self) -> &str {
        "endf"
    }
    fn extensions(&self) -> &[&str] {
        &["endf", "pendf", "gendf", "txt", "endf6"]
    }
    fn detect(&self, bytes: &[u8]) -> bool {
        !looks_binary(bytes)
    }
    fn mode(&self) -> Option<Mode> {
        Some(Mode::Text)
    }
    fn supports(&self, kind: DataKind) -> bool {
        kind != DataKind::Product
    }
    fn read(&self, bytes: &[u8], _kind: DataKind) -> Result<Tape> {
        Ok(Tape::from_bytes(Mode::Text, bytes))
    }
    fn write(&self, tape: &Tape, _kind: DataKind) -> Result<Vec<u8>> {
        Ok(in_mode(tape, Mode::Text)?.to_bytes())
    }
}

/// NJOY blocked binary.
pub struct NjoyBinary;

impl Format for NjoyBinary {
    fn name(&self) -> &str {
        "njoy-binary"
    }
    fn extensions(&self) -> &[&str] {
        &["bin", "njoy"]
    }
    fn detect(&self, bytes: &[u8]) -> bool {
        looks_binary(bytes)
    }
    fn mode(&self) -> Option<Mode> {
        Some(Mode::Binary)
    }
    fn supports(&self, kind: DataKind) -> bool {
        kind != DataKind::Product
    }
    fn read(&self, bytes: &[u8], _kind: DataKind) -> Result<Tape> {
        Ok(Tape::from_bytes(Mode::Binary, bytes))
    }
    fn write(&self, tape: &Tape, _kind: DataKind) -> Result<Vec<u8>> {
        Ok(in_mode(tape, Mode::Binary)?.to_bytes())
    }
}

fn registry() -> &'static RwLock<Vec<Arc<dyn Format>>> {
    static R: OnceLock<RwLock<Vec<Arc<dyn Format>>>> = OnceLock::new();
    R.get_or_init(|| RwLock::new(vec![Arc::new(NjoyBinary), Arc::new(Endf)]))
}

/// Add a format (or replace the format with the same name).
pub fn register(format: Arc<dyn Format>) {
    let mut r = registry().write().unwrap();
    r.retain(|f| f.name() != format.name());
    r.push(format);
}

/// The names of the formats.
pub fn names() -> Vec<String> {
    registry().read().unwrap().iter().map(|f| f.name().to_string()).collect()
}

/// The format with this name.
pub fn get(name: &str) -> Result<Arc<dyn Format>> {
    let r = registry().read().unwrap();
    r.iter().find(|f| f.name() == name).cloned().ok_or_else(|| {
        let names: Vec<&str> = r.iter().map(|f| f.name()).collect();
        FlowError::Format(format!("unknown format {:?}; the formats are: {}", name, names.join(", ")))
    })
}

fn check(f: &dyn Format, kind: DataKind) -> Result<()> {
    if f.supports(kind) {
        Ok(())
    } else {
        Err(FlowError::Format(format!("the {} format cannot hold {} data", f.name(), kind.name())))
    }
}

/// The format for reading: by name, else by the extension of `path` if
/// that format accepts the bytes, else from the bytes. (A binary NJOY tape
/// in a file `h1.pendf` is read as binary, not as text.) If no format
/// accepts the bytes, the format of the extension is used.
fn for_reading(name: Option<&str>, path: Option<&Path>, bytes: &[u8]) -> Result<Arc<dyn Format>> {
    if let Some(n) = name {
        return get(n);
    }
    let by_ext = path.and_then(by_extension);
    if let Some(f) = &by_ext {
        if f.detect(bytes) {
            return Ok(f.clone());
        }
    }
    // The newest format first: a format that is registered later is more
    // specific than the built-in ones.
    let r = registry().read().unwrap();
    r.iter()
        .rev()
        .find(|f| f.detect(bytes))
        .cloned()
        .or(by_ext)
        .ok_or_else(|| FlowError::Format("no format accepts the bytes of the file".into()))
}

fn by_extension(path: &Path) -> Option<Arc<dyn Format>> {
    let ext = path.extension()?.to_str()?.to_ascii_lowercase();
    let r = registry().read().unwrap();
    r.iter().rev().find(|f| f.extensions().contains(&ext.as_str())).cloned()
}

/// Read `bytes` as `kind` data.
pub(crate) fn read_bytes(bytes: &[u8], kind: DataKind, name: Option<&str>, path: Option<&Path>) -> Result<Tape> {
    let f = for_reading(name, path, bytes)?;
    check(f.as_ref(), kind)?;
    f.read(bytes, kind)
}

/// Read the file `path` as `kind` data.
pub(crate) fn read_file(path: &Path, kind: DataKind, name: Option<&str>) -> Result<Tape> {
    // (another format can need all the bytes to know its files)
    let tapes = match name {
        Some(n) => get(n)?.mode().is_some(),
        None => registry().read().unwrap().iter().all(|f| f.mode().is_some()),
    };
    if tapes {
        let mut start = Vec::new();
        std::fs::File::open(path)?.take(1 << 20).read_to_end(&mut start)?;
        let f = for_reading(name, Some(path), &start)?;
        check(f.as_ref(), kind)?;
        // (a format can be registered at this moment)
        if let Some(mode) = f.mode() {
            return Ok(Tape::from_file(path, mode)?);
        }
    }
    let bytes = std::fs::read(path)?;
    let f = for_reading(name, Some(path), &bytes)?;
    check(f.as_ref(), kind)?;
    match f.mode() {
        // (no copy of the bytes)
        Some(mode) => Ok(Tape::from_vec(mode, bytes)),
        None => f.read(&bytes, kind),
    }
}

/// The bytes of `tape` in the format `name` (default `endf`).
pub(crate) fn write_bytes(tape: &Tape, kind: DataKind, name: Option<&str>) -> Result<Vec<u8>> {
    let f = get(name.unwrap_or("endf"))?;
    check(f.as_ref(), kind)?;
    f.write(tape, kind)
}

/// The format for writing `path`: by name, else by the extension when it is
/// known, else `endf`.
pub(crate) fn write_file(tape: &Tape, kind: DataKind, path: &Path, name: Option<&str>) -> Result<()> {
    let f = match name {
        Some(n) => get(n)?,
        None => by_extension(path).map_or_else(|| get("endf"), Ok)?,
    };
    check(f.as_ref(), kind)?;
    match f.mode() {
        Some(mode) => in_mode(tape, mode)?.to_file(path)?,
        None => std::fs::write(path, f.write(tape, kind)?)?,
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const TEXT: &[u8] = b" a text tape\n";
    const BINARY: &[u8] = &[2, 0, 0, 0, 7, 7, 2, 0, 0, 0];

    fn name_for(name: Option<&str>, path: Option<&str>, bytes: &[u8]) -> String {
        for_reading(name, path.map(Path::new), bytes).unwrap().name().to_string()
    }

    /// A format of the tests: text that starts with `UNIT-TEST`.
    struct Marked;

    impl Format for Marked {
        fn name(&self) -> &str {
            "unit-test-marked"
        }
        fn extensions(&self) -> &[&str] {
            &["marked"]
        }
        fn detect(&self, bytes: &[u8]) -> bool {
            bytes.starts_with(b"UNIT-TEST")
        }
        fn supports(&self, kind: DataKind) -> bool {
            kind == DataKind::Pointwise
        }
        fn read(&self, bytes: &[u8], _kind: DataKind) -> Result<Tape> {
            Ok(Tape::from_bytes(Mode::Text, &bytes[9..]))
        }
        fn write(&self, _tape: &Tape, _kind: DataKind) -> Result<Vec<u8>> {
            Ok(b"UNIT-TEST".to_vec())
        }
    }

    #[test]
    fn the_built_in_formats_are_there() {
        let n = names();
        assert!(n.contains(&"endf".to_string()) && n.contains(&"njoy-binary".to_string()));
    }

    #[test]
    fn an_unknown_name_is_a_format_error() {
        let e = get("gnds").err().unwrap();
        assert!(matches!(&e, FlowError::Format(m) if m.contains("unknown format \"gnds\"")), "{}", e);
    }

    #[test]
    fn a_name_wins_over_the_extension_and_the_bytes() {
        assert_eq!(name_for(Some("endf"), Some("a.bin"), BINARY), "endf");
    }

    #[test]
    fn the_extension_chooses_when_it_fits_the_bytes() {
        assert_eq!(name_for(None, Some("a.pendf"), TEXT), "endf");
        assert_eq!(name_for(None, Some("a.BIN"), BINARY), "njoy-binary");
    }

    #[test]
    fn the_bytes_choose_when_the_extension_does_not_fit() {
        assert_eq!(name_for(None, Some("a.pendf"), BINARY), "njoy-binary");
        assert_eq!(name_for(None, Some("a.bin"), TEXT), "endf");
    }

    #[test]
    fn the_bytes_choose_without_a_known_extension() {
        assert_eq!(name_for(None, Some("a.xyz"), BINARY), "njoy-binary");
        assert_eq!(name_for(None, None, TEXT), "endf");
    }

    #[test]
    fn a_registered_format_is_found_by_extension_and_by_bytes() {
        register(Arc::new(Marked));
        assert_eq!(name_for(None, Some("a.marked"), b"UNIT-TEST x"), "unit-test-marked");
        assert_eq!(name_for(None, None, b"UNIT-TEST x"), "unit-test-marked");
        // A format that cannot hold the data kind is refused.
        let e = read_bytes(b"UNIT-TEST x", DataKind::Evaluation, Some("unit-test-marked"), None).unwrap_err();
        assert!(e.to_string().contains("cannot hold Evaluation data"), "{}", e);
    }

    #[test]
    fn writing_uses_endf_by_default() {
        let t = Tape::from_bytes(Mode::Text, TEXT);
        assert_eq!(write_bytes(&t, DataKind::Pointwise, None).unwrap(), TEXT);
    }

    #[test]
    fn the_text_format_cannot_hold_a_product() {
        let t = Tape::from_bytes(Mode::Text, TEXT);
        assert!(matches!(write_bytes(&t, DataKind::Product, Some("endf")), Err(FlowError::Format(_))));
    }

    /// A stop during a mode change is a stop, not an error of the format.
    #[test]
    fn a_stop_during_a_mode_change_is_known_as_a_stop() {
        use crate::flow::operation::Failure;
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/h2-reconr/tape20");
        let tape = Tape::from_file(path, Mode::Text).unwrap();
        assert!(in_mode(&tape, Mode::Binary).is_ok());
        let token = crate::cancel::CancelToken::new();
        token.cancel();
        let e = token.scope(|| in_mode(&tape, Mode::Binary)).unwrap_err();
        assert!(matches!(&e, FlowError::Data(m) if m == crate::cancel::MESSAGE), "{}", e);
        assert!(crate::flow::recipe::is_stop(&Failure::from(e)));
        // another error is still an error of the format
        let e = in_mode(&Tape::from_bytes(Mode::Text, b"not a tape\n"), Mode::Binary).unwrap_err();
        assert!(matches!(&e, FlowError::Format(m) if m.starts_with("mode change failed: ")), "{}", e);
        assert!(!crate::flow::recipe::is_stop(&Failure::from(e)));
    }
}
