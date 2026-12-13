# rustjoy

NJOY2016 modules (a Rust port) as Python functions: tapes in, tapes out,
no files. The output is byte for byte the same as NJOY2016.

```bash
pip install rustjoy
```

```python
import rustjoy
endf  = rustjoy.to_binary(rustjoy.Tape.from_file("n-050_Sn_119-ENDF8.0.endf"))
pendf = rustjoy.reconr(endf, mat=5046, err=0.001)
pendf = rustjoy.broadr(endf, pendf, mat=5046, temperatures=[293.6], errthn=0.001)
pendf, plot = rustjoy.heatr(endf, pendf, mat=5046, partial_kermas=[302, 402], plot=True)
rustjoy.to_text(pendf).to_file("tape35")
print(pendf.listing)
```

Functions: `to_binary`, `to_text`, `select_materials`, `reconr`,
`broadr`, `unresr`, `heatr`, `gaspr`, `thermr`, `purr`, `leapr`, `mixr`,
`resxsr`, `gaminr`, `groupr`, `dtfr` and `powr` (see `rustjoy.pyi`).
An error in a module raises `rustjoy.NjoyError` (with `module`, `message`,
`exit_code`, `listing`, `terminal` and `tapes`).

A module runs without the GIL, so Python threads can run modules at the
same time.

Source, documentation and the `rustjoy` and `prustpro` commands:
<https://github.com/nuclidahq/rustjoy>

License: MIT AND BSD-3-Clause (NJOY2016).
