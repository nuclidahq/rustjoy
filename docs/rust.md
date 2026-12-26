# Rust

The Rust crate has the same API in `rustjoy::flow`. The names of the
types, the operations and the settings are the same as in Python.

```rust
use rustjoy::flow::*;

fn main() -> rustjoy::flow::Result<()> {
    let sn119 = Evaluation::from_file("n-050_Sn_119-ENDF8.0.endf")?;
    let pipeline = Reconstruct::default() | Broaden::new([293.6]) | Heating::new([Kerma::Damage]);
    let pendf = pipeline.run(&sn119)?;
    pendf.to_file("sn119.pendf")?;
    Ok(())
}
```

| Python | Rust |
| --- | --- |
| `Broaden(temperatures=[293.6])` | `Broaden::new([293.6])` |
| `Broaden(temperatures=[293.6], tolerance=0.002)` | `Broaden { tolerance: 0.002, ..Broaden::new([293.6]) }` |
| `Reconstruct()` | `Reconstruct::default()` |
| `a \| b` | `a \| b` (a `Chain`), or `pipe!(a, b, c)` |
| `data \| pipeline` or `pipeline(data)` | `pipeline.run(&data)?` |
| `pipeline.run(data, hooks=[h], threads=4)` | `Runner::new().hook(&mut h).threads(4).run(&pipeline, &data)?` |
| `pipeline.run_all(data)` | `Runner::new().keep(true)`, then `kept()` |
| `pipeline.check(data)` | `pipeline.check(&data)?` |
| `Tap(function=f)` | `Tap::new(f)` |
| `hooks.progress()`, `hooks.log()`, `hooks.write_each(d)` | `Progress::new(w)`, `Log::new(w)`, `WriteEach::new(d)` |
| `SettingError`, `PipelineError`, ... | `FlowError::Setting`, `FlowError::Pipeline`, ... |

## The panic setting

The crate needs `panic = "unwind"`, the default of Cargo. An NJOY or PREPRO
error, and a stop by a `CancelToken`, unwind from the module to the library
call, which returns an `Err`. With `panic = "abort"` they would stop the
whole process with no message, so the crate does not compile with that
setting.

## Checks at compile time

`a | b` compiles only when `b` takes the data that `a` gives. These do not
compile:

```rust
let _ = Reconstruct::default() | DtfTables::claw(1, 30);           // DtfTables needs Groupwise
let _ = Reconstruct::default().run(&pointwise);                     // Reconstruct needs an Evaluation
```

The settings and the order rules are checked before the first module
runs, as in Python ({doc}`guide/pipelines`).

## Pipelines made at run time

When the operations are known only at run time (for example from a file), use
`Pipeline`, which holds `Arc<dyn DynOperation>` and checks the kinds when you
add an operation:

```rust
let mut p = Pipeline::new();
p = p.then(Arc::new(Reconstruct::default()))?;
p = p.then(Arc::new(Broaden::new([296.0])))?;
let out: AnyData = p.run(&AnyData::from(h2))?;
```

## Hooks

A hook is any `FnMut(&OperationEvent)`, or a type that implements `Hook` (it
can stop the run with an error):

```rust
let mut print = |e: &OperationEvent| {
    if let Phase::End = e.phase {
        println!("{} done in {:.2} s", e.operation.describe(), e.seconds);
    }
};
let gendf = Runner::new().hook(&mut print).run(&pipeline, &h2)?;
```

## File formats

`from_file`, `from_bytes`, `to_file` and `to_bytes` use the format
registry (`rustjoy::flow::format`). To add a format, implement `Format`
(`name`, `extensions`, `detect`, `supports`, `read`, `write`) and call
`format::register`.

## The NJOY functions

`rustjoy::api` has one function for each NJOY module, with the NJOY card
values (`api::reconr(&endf, &ReconrOpts::new(mat, err), &options)`). The
operations call these functions.

The full Rust reference is in the crate documentation:

```bash
cargo doc --open
```
