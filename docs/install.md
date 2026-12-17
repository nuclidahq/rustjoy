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

```toml
[dependencies]
rustjoy = { git = "https://github.com/nuclidahq/rustjoy" }
```

The crate has no dependencies.

## The `rustjoy` command

`pip install rustjoy` installs the command too, as `rustjoy` and as
`python -m rustjoy`. To build it from the source instead:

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
