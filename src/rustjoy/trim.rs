//! Memory that the `rustjoy` command gives back between two modules.

/// Give back the memory that the program does not use at this moment: the
/// heap that is free, and the pages of the program and its libraries.
///
/// Linux counts each page of a program that was used once as memory of the
/// process, until the end. A deck needs the code of one module at a time, and
/// the pages come back from the file when they are used again. Only the parts
/// of a file that cannot be written are dropped, so nothing is lost.
pub(crate) fn trim() {
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    linux::trim();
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
        fn malloc_trim(pad: usize) -> c_int;
        fn sysconf(name: c_int) -> i64;
    }

    const PT_LOAD: u32 = 1;
    const PF_W: u32 = 2;
    const MADV_DONTNEED: c_int = 4;
    const SC_PAGESIZE: c_int = 30;

    extern "C" fn drop_pages(object: *const Object, _: usize, page: *mut c_void) -> c_int {
        let page = page as u64;
        // SAFETY: the C library gives a valid object with `n` parts.
        let (base, parts) = unsafe {
            let o = &*object;
            if o.parts.is_null() {
                return 0;
            }
            (o.base, std::slice::from_raw_parts(o.parts, o.n as usize))
        };
        for p in parts.iter().filter(|p| p.kind == PT_LOAD && p.flags & PF_W == 0) {
            // (whole pages: a page at an end can also be of the next part)
            let from = (base + p.vaddr).next_multiple_of(page);
            let to = (base + p.vaddr + p.size) / page * page;
            if from < to {
                // SAFETY: a part that is not writable is the same as in its
                // file, and its pages are read from there again.
                unsafe { madvise(from as *mut c_void, (to - from) as usize, MADV_DONTNEED) };
            }
        }
        0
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
