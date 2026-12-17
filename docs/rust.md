# Rust

The Rust crate has the same API in `rustjoy::flow`. The names of the
types, the steps and the settings are the same as in Python.

```rust
use rustjoy::flow::*;

fn main() -> rustjoy::flow::Result<()> {
    let sn119 = Evaluation::from_file("n-050_Sn_119-ENDF8.0.endf")?;
    let steps = Reconstruct::default() | Broaden::new([293.6]) | Heating::new([Kerma::Damage]);
    let pendf = steps.run(&sn119)?;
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
| `data \| steps` or `steps(data)` | `steps.run(&data)?` |
| `steps.run(data, hooks=[h], threads=4)` | `Runner::new().hook(&mut h).threads(4).run(&steps, &data)?` |
| `steps.run_all(data)` | `Runner::new().keep(true)`, then `kept()` |
| `steps.check(data)` | `steps.check(&data)?` |
| `Tap(function=f)` | `Tap::new(f)` |
| `hooks.progress()`, `hooks.log()`, `hooks.write_each(d)` | `Progress::new(w)`, `Log::new(w)`, `WriteEach::new(d)` |
| `SettingError`, `PipelineError`, ... | `FlowError::Setting`, `FlowError::Pipeline`, ... |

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

When the steps are known only at run time (for example from a file), use
`Pipeline`, which holds `Arc<dyn DynStep>` and checks the kinds when you
add a step:

```rust
let mut p = Pipeline::new();
p = p.then(Arc::new(Reconstruct::default()))?;
p = p.then(Arc::new(Broaden::new([296.0])))?;
let out: AnyData = p.run(&AnyData::from(h2))?;
```

## Hooks

A hook is any `FnMut(&StepEvent)`, or a type that implements `Hook` (it
can stop the run with an error):

```rust
let mut print = |e: &StepEvent| {
    if let Phase::End = e.phase {
        println!("{} done in {:.2} s", e.step.describe(), e.seconds);
    }
};
let gendf = Runner::new().hook(&mut print).run(&steps, &h2)?;
```

## File formats

`from_file`, `from_bytes`, `to_file` and `to_bytes` use the format
registry (`rustjoy::flow::format`). To add a format, implement `Format`
(`name`, `extensions`, `detect`, `supports`, `read`, `write`) and call
`format::register`.

## The NJOY functions

`rustjoy::api` has one function for each NJOY module, with the NJOY card
values (`api::reconr(&endf, &ReconrOpts::new(mat, err), &options)`). The
steps call these functions.

## NJOY input decks

`rustjoy::deck` runs NJOY input decks in memory: the tapes go in and come
out as data, by file name (`tape20`, ...), with no files on disk.

* `deck::run_module(name, cards, tapes, &options)` runs one module, with
  the cards that follow its name in a deck.
* `deck::run_deck(cards, tapes, &options)` runs a whole deck, up to `stop`,
  as the `rustjoy` command does.

Both give the tapes written, the listing and the terminal output, or an
`NjoyError` that names the module that stopped:

```rust
use rustjoy::deck::{run_deck, Options};
use rustjoy::tape::{Mode, Tape};

let endf = Tape::from_file("n-001_H_002.endf", Mode::Text)?;
let cards = std::fs::read_to_string("input")?;
let out = run_deck(&cards, [("tape20".to_string(), endf)], &Options::default())?;
out.tapes["tape21"].to_file("tape21")?;
```

The full Rust reference is in the crate documentation:

```bash
cargo doc --open
```
