//! Memory that the `rustjoy` command gives back between two modules, and in a
//! long one.

use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::Mutex;
use std::time::{Duration, Instant};

/// Give back the memory that the program does not use at this moment: the
/// heap that is free, and the pages of the program and its libraries.
///
/// Linux counts each page of a program that was used once as memory of the
/// process, until the end. A deck needs the code of one module at a time, and
/// the pages come back from the file when they are used again. Only the parts
/// of a file that cannot be written are dropped, so nothing is lost.
fn trim() {
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    linux::trim();
}

/// If [`between_steps`] does its work: only in the `rustjoy` command, and on a
/// system where [`trim`] does something. In a program that uses the library, the
/// memory is not ours to change.
static ON: AtomicBool = AtomicBool::new(false);

/// When the next [`trim`] in a module can be.
static NEXT: Mutex<Option<Instant>> = Mutex::new(None);

/// The first [`trim`] in a module: its start uses code that is not used later.
const FIRST: Duration = Duration::from_millis(20);
/// The time from there to the next one. The pages come back in some tenths of
/// a millisecond, so this costs less than 1% of the time.
const THEN: Duration = Duration::from_millis(50);

/// [`trim`] between two modules of the `rustjoy` command.
pub(crate) fn between_modules() {
    if ON.load(Relaxed) {
        trim();
        *NEXT.lock().unwrap() = Some(Instant::now() + FIRST);
    }
}

/// [`trim`] in a long module, which does not use the code of its last step
/// again. A tape calls this when it reads or writes its buffer, and so do the
/// steps that need the most memory. A short run does not do this.
pub(crate) fn between_steps() {
    if !ON.load(Relaxed) {
        return;
    }
    // (if another thread does this now, there is nothing to do)
    let Ok(mut next) = NEXT.try_lock() else { return };
    if next.is_some_and(|t| Instant::now() >= t) {
        trim();
        *next = Some(Instant::now() + THEN);
    }
}

/// Give back the pages that the start of the program used, if it has shared
/// libraries: the loader reads their tables. For the start. The other steps
/// ([`between_modules`], [`between_steps`]) work from here on.
pub(crate) fn trim_loader() {
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    {
        *NEXT.lock().unwrap() = Some(Instant::now() + FIRST);
        ON.store(true, Relaxed);
        if linux::has_loader() {
            linux::trim();
        }
    }
}

/// Join small free pieces of the heap at once. For the start.
///
/// glibc keeps small pieces apart after a `free`. Then a long loop with many
/// short texts goes through a large free area, where an array was, and uses all
/// of its pages.
pub(crate) fn join_free_pieces() {
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    linux::join_free_pieces();
}

/// Let the system load less of the program at a time. For the start.
///
/// Linux gives a process all of the 64 kB block of a file in which an address
/// is that it uses, but not past the end of an area of memory. A run uses a
/// few small functions of many modules, so this divides each block in three,
/// and in five in the shared libraries, which are small. Smaller areas need
/// less memory, but the start is slower: each area takes some microseconds.
/// So only the code is divided, and not the tables.
pub(crate) fn small_parts() {
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    linux::small_parts();
}

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
mod linux {
    use std::ffi::{c_char, c_int, c_void};

    /// `Elf64_Phdr`: a part of a program in memory.
    #[repr(C)]
    struct Part {
        kind: u32,
        flags: u32,
        offset: u64,
        vaddr: u64,
        paddr: u64,
        file_size: u64,
        size: u64,
        align: u64,
    }

    /// The start of `struct dl_phdr_info`: a program or a library.
    #[repr(C)]
    struct Object {
        base: u64,
        name: *const c_char,
        parts: *const Part,
        n: u16,
    }

    extern "C" {
        fn dl_iterate_phdr(f: extern "C" fn(*const Object, usize, *mut c_void) -> c_int, data: *mut c_void) -> c_int;
        fn madvise(addr: *mut c_void, length: usize, advice: c_int) -> c_int;
        fn mallopt(param: c_int, value: c_int) -> c_int;
        fn malloc_trim(pad: usize) -> c_int;
        fn getauxval(kind: u64) -> u64;
        fn sysconf(name: c_int) -> i64;
    }

    const PT_LOAD: u32 = 1;
    const PF_X: u32 = 1;
    const PF_W: u32 = 2;
    const MADV_DONTNEED: c_int = 4;
    const SC_PAGESIZE: c_int = 30;

    /// Calls `f` with the start and the end of each part of `object` that is
    /// not writable and has the flags `with`, in whole pages: a page at an end
    /// can also be of the next part.
    fn each_part(object: *const Object, page: u64, with: u32, mut f: impl FnMut(u64, u64)) {
        // SAFETY: the C library gives a valid object with `n` parts.
        let (base, parts) = unsafe {
            let o = &*object;
            if o.parts.is_null() {
                return;
            }
            (o.base, std::slice::from_raw_parts(o.parts, o.n as usize))
        };
        for p in parts.iter().filter(|p| p.kind == PT_LOAD && p.flags & (PF_W | with) == with) {
            // (the base is a difference of addresses, which can be below 0)
            let start = base.wrapping_add(p.vaddr);
            let from = start.next_multiple_of(page);
            let to = (start + p.size) / page * page;
            if from < to {
                f(from, to);
            }
        }
    }

    extern "C" fn drop_pages(object: *const Object, _: usize, page: *mut c_void) -> c_int {
        each_part(object, page as u64, 0, |from, to| {
            // SAFETY: a part that is not writable is the same as in its file,
            // and its pages are read from there again.
            unsafe { madvise(from as *mut c_void, (to - from) as usize, MADV_DONTNEED) };
        });
        0
    }

    /// The kernel joins areas that are the same, so each second area is
    /// marked: not for a core dump (which has no program code by default).
    extern "C" fn mark_parts(object: *const Object, _: usize, _: *mut c_void) -> c_int {
        const MADV_DONTDUMP: c_int = 16;
        const BLOCK: u64 = 64;
        // SAFETY: the C library gives a valid object; the name of the program
        // is empty.
        let program = unsafe { (*object).name.is_null() || *(*object).name == 0 };
        // the marked areas of each block, in kB
        let areas: &[(u64, u64)] = if program { &[(20, 44)] } else { &[(12, 24), (40, 52)] };
        each_part(object, 4096, PF_X, |from, to| {
            for block in (from >> 10) / BLOCK..=(to >> 10) / BLOCK {
                for (a, b) in areas {
                    let a = ((block * BLOCK + a) << 10).max(from);
                    let b = ((block * BLOCK + b) << 10).min(to);
                    if a < b {
                        // SAFETY: a mark on whole pages of the program.
                        unsafe { madvise(a as *mut c_void, (b - a) as usize, MADV_DONTDUMP) };
                    }
                }
            }
        });
        0
    }

    pub(super) fn join_free_pieces() {
        const M_MXFAST: c_int = 1;
        // SAFETY: a setting of the allocator, which can change at any time.
        unsafe { mallopt(M_MXFAST, 0) };
    }

    pub(super) fn small_parts() {
        // SAFETY: a call of the C library with a function of the right type.
        unsafe {
            // (with larger pages the system loads one page at a time)
            if sysconf(SC_PAGESIZE) == 4096 {
                dl_iterate_phdr(mark_parts, std::ptr::null_mut());
            }
        }
    }

    /// The kernel gives the address of the loader, or 0 if there is none.
    pub(super) fn has_loader() -> bool {
        const AT_BASE: u64 = 7;
        // SAFETY: a call of the C library that only reads.
        unsafe { getauxval(AT_BASE) != 0 }
    }

    pub(super) fn trim() {
        // SAFETY: calls of the C library with the arguments that it needs.
        unsafe {
            malloc_trim(0);
            let page = sysconf(SC_PAGESIZE);
            if page > 0 {
                dl_iterate_phdr(drop_pages, page as *mut c_void);
            }
        }
    }
}
