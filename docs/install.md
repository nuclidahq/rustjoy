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

Download a binary for Linux, macOS or Windows from the
[releases page](https://github.com/nuclidahq/rustjoy/releases), or install
it with Cargo (this also installs `prustpro`):

```bash
cargo install rustjoy
rustjoy < input
```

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
