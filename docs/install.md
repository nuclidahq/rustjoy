# Install

## Python

```bash
pip install rustjoy
```

rustjoy needs Python 3.10 or newer. There are wheels for Linux (x86-64 and
arm64), macOS (arm64 and x86-64) and Windows (x86-64). On other systems,
pip builds the package from the source distribution: this needs a Rust
compiler.

The package has type information (`py.typed`), so mypy and other type
checkers can check your pipelines.

## Rust

```bash
cargo add rustjoy
```

The crate is on [crates.io](https://crates.io/crates/rustjoy), with its API
on [docs.rs](https://docs.rs/rustjoy). It has no dependencies.

## The `rustjoy` command

`pip install rustjoy` also installs the `rustjoy` command. `python -m rustjoy`
is the same command, but it starts Python first.

Or download a binary for Linux, macOS or Windows from the
[releases page](https://github.com/nuclidahq/rustjoy/releases), or install
it with Cargo (these two also have `prustpro`):

```bash
cargo install rustjoy
rustjoy < input
```

With [cargo-binstall](https://github.com/cargo-bins/cargo-binstall), Cargo
installs the release binaries and does not compile:

```bash
cargo binstall rustjoy
```

On Linux, the program has the C library in it, which makes a short run faster
and smaller. This needs the archive `libc.a` when Cargo compiles it: on Debian
and Ubuntu it comes with the compiler, on Fedora and RHEL it is the package
`glibc-static`. Without it, the program uses the shared C library.

To build it from the source:

```bash
git clone https://github.com/nuclidahq/rustjoy
cd rustjoy
cargo build --release
./target/release/rustjoy < input
```

See {doc}`cli`.

## Build the package from the source

```bash
git clone https://github.com/nuclidahq/rustjoy
cd rustjoy/python
pip install maturin
maturin develop --release   # in a virtualenv
python -m pytest tests
```

## The same results on every platform

The default build calls the system libm for `exp`, `log`, `pow` and the
other math functions, as NJOY2016 built with gfortran does. On Linux x86-64
the results are then byte for byte the same as NJOY2016's, but on macOS or
Windows a different libm can change the last bit of some results.

Build with the `pure-libm` feature to use the pure-Rust `libm` crate in its
place. The results are then the same on every platform, but they are not
always byte for byte the same as NJOY2016's (2 of the 16 example decks give
different bytes in some tapes):

```bash
cargo build --release --features pure-libm                  # the program
cd python && maturin develop --release --features pure-libm  # the package
python -c "import rustjoy; print(rustjoy.PURE_LIBM)"         # True
```

The wheels on PyPI and the release binaries use the default build.
