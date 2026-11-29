//! Ports of the PREPRO codes (IAEA-NDS, MIT licence) that the NJOY step of a
//! FISPACT-II style processing chain runs beside: SIGMA1 and RECENT. Each one
//! is a drop-in replacement for the Fortran program: it reads `<CODE>.INP`
//! in the current directory and writes the same files, byte for byte.

pub mod endfio;
pub mod recent;
pub mod sigma1;

use std::sync::atomic::{AtomicPtr, Ordering};

static ENDF: AtomicPtr<endfio::Endf> = AtomicPtr::new(std::ptr::null_mut());

/// Record the I/O state, so that a run-time error can flush the files.
pub fn register(e: &mut endfio::Endf) {
    ENDF.store(e as *mut _, Ordering::SeqCst);
}

/// Flush the output files (before a run-time error stops the program).
pub fn flush_all() {
    let p = ENDF.load(Ordering::SeqCst);
    if !p.is_null() {
        unsafe { (*p).flush() };
    }
}
