//! Stop a module in the middle of its run.
//!
//! A [`CancelToken`] is a flag that any thread can set. The modules that run
//! in [`CancelToken::scope`] look at it when they read or write a record and
//! in the long loops. When it is set, the module stops there: its run gives
//! an error with the exit code [`STOPPED`], and no output. A run that is not
//! stopped does not depend on the token.

use std::cell::{Cell, RefCell};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

/// The exit code of a module that was stopped by a [`CancelToken`].
pub const STOPPED: i32 = 130;

/// The message of a module that was stopped by a [`CancelToken`].
pub(crate) const MESSAGE: &str = "stopped: the run was cancelled";

/// A flag that stops the runs that use it. A clone is the same flag.
///
/// ```
/// use rustjoy::{cancel::{CancelToken, STOPPED}, deck, tape::{Mode, Tape}};
///
/// let endf = Tape::new(Mode::Text);
/// let token = CancelToken::new();
/// token.cancel(); // in general from another thread
/// let r = token.scope(|| {
///     deck::run_deck("moder\n20 -21/\nstop\n", [("tape20".to_string(), endf)], &Default::default())
/// });
/// assert_eq!(r.unwrap_err().exit_code, STOPPED);
/// ```
#[derive(Clone, Debug, Default)]
pub struct CancelToken(Arc<AtomicBool>);

thread_local! {
    /// The tokens of the scopes that this thread is in.
    static TOKENS: RefCell<Vec<CancelToken>> = const { RefCell::new(Vec::new()) };
    /// True while a module runs in a scope: `check` can stop it.
    static ARMED: Cell<bool> = const { Cell::new(false) };
}

impl CancelToken {
    /// A token that is not set.
    pub fn new() -> CancelToken {
        CancelToken::default()
    }

    /// Stop the runs that use this token. It stays set.
    pub fn cancel(&self) {
        self.0.store(true, Ordering::Relaxed);
    }

    /// True after [`CancelToken::cancel`].
    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::Relaxed)
    }

    /// Call `f`. The modules that `f` runs on this thread stop when this
    /// token (or the token of a scope around this one) is set.
    pub fn scope<T>(&self, f: impl FnOnce() -> T) -> T {
        Watch(vec![self.clone()]).scope(f)
    }
}

/// The tokens of a thread, to use them on another thread.
pub(crate) struct Watch(Vec<CancelToken>);

impl Watch {
    /// The tokens of the scopes that this thread is in.
    pub(crate) fn here() -> Watch {
        Watch(TOKENS.with(|t| t.borrow().clone()))
    }

    pub(crate) fn is_cancelled(&self) -> bool {
        self.0.iter().any(CancelToken::is_cancelled)
    }

    /// `CancelToken::scope` with all these tokens.
    pub(crate) fn scope<T>(&self, f: impl FnOnce() -> T) -> T {
        struct Leave(usize);
        impl Drop for Leave {
            fn drop(&mut self) {
                TOKENS.with(|t| t.borrow_mut().truncate(self.0));
            }
        }
        let _leave = Leave(TOKENS.with(|t| {
            let mut t = t.borrow_mut();
            let n = t.len();
            t.extend(self.0.iter().cloned());
            n
        }));
        f()
    }
}

/// The payload of the unwind that stops a module.
pub(crate) struct Stopped;

/// Run a module: `check` can stop it with the payload [`Stopped`], which
/// the caller catches.
pub(crate) fn armed<T>(f: impl FnOnce() -> T) -> T {
    struct Back(bool);
    impl Drop for Back {
        fn drop(&mut self) {
            ARMED.set(self.0);
        }
    }
    let _back = Back(ARMED.replace(TOKENS.with(|t| !t.borrow().is_empty())));
    f()
}

/// Stop the module that runs on this thread if a token of its scopes is set.
#[inline]
pub(crate) fn check() {
    if ARMED.get() {
        check_tokens();
    }
}

#[cold]
#[inline(never)]
fn check_tokens() {
    if TOKENS.with(|t| t.borrow().iter().any(CancelToken::is_cancelled)) && !std::thread::panicking() {
        // the module ends now: what it still does (close its units) goes on
        ARMED.set(false);
        std::panic::resume_unwind(Box::new(Stopped));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stops() -> bool {
        std::panic::catch_unwind(|| armed(check)).is_err_and(|p| p.is::<Stopped>())
    }

    #[test]
    fn only_a_set_token_of_a_scope_around_stops() {
        let (a, b) = (CancelToken::new(), CancelToken::new());
        b.cancel();
        assert!(!stops());
        assert!(!a.scope(stops));
        assert!(b.scope(stops));
        assert!(b.scope(|| a.scope(stops)));
        assert!(a.scope(|| b.scope(stops)));
        // after the scope, and out of a module, there is no effect
        assert!(!a.scope(|| {
            b.scope(|| ());
            stops()
        }));
        b.scope(check);
    }

    #[test]
    fn another_thread_gets_the_tokens_of_a_watch() {
        let a = CancelToken::new();
        let w = a.scope(Watch::here);
        assert!(!w.is_cancelled());
        a.cancel();
        assert!(w.is_cancelled());
        assert!(std::thread::spawn(move || w.scope(stops)).join().unwrap());
        assert!(!std::thread::spawn(stops).join().unwrap());
    }
}
