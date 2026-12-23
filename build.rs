//! Linux programs (`rustjoy`, `prustpro`): link them at a fixed address.
//!
//! The programs hold about 14,000 addresses (each array check has the address
//! of its place in the source). In a position-independent program, the loader
//! must correct all of them at each start. That took 0.15 ms, which is 10% of
//! the shortest runs. The library and the Python package are not changed.

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    let is = |name: &str, value: &str| std::env::var(name).is_ok_and(|v| v == value);
    if is("CARGO_CFG_TARGET_OS", "linux") && is("CARGO_CFG_TARGET_ENV", "gnu") {
        println!("cargo:rustc-link-arg-bins=-no-pie");
    }
}
