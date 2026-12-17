# The `rustjoy` command

`rustjoy` is a drop-in replacement for the `njoy` program for the ported
modules. It reads the input deck from standard input, writes the listing
to `output` and reads and writes `tapeNN` files, as NJOY2016 does:

```bash
rustjoy < input
```

The command comes with the Python package (`pip install rustjoy`, see
{doc}`install`), as `rustjoy` and as `python -m rustjoy`. Programs that run
NJOY by its deck can run it instead, for example OpenMC:
`openmc.data.njoy.make_ace("n-001_H_002.endf", njoy_exec="rustjoy")`.

The modules are MODER, RECONR, BROADR, HEATR, THERMR, UNRESR, GASPR, PURR,
LEAPR, MIXR, RESXSR, DTFR, GAMINR, GROUPR, POWR, ERRORR, COVR, PLOTR,
VIEWR and ACER. Another module name
stops the run with `illegal module name`; run those modules with the
Fortran `njoy` on the same tapes.

The output (the exit status, standard output, the listing and each tape)
is byte for byte the same as NJOY2016 (commit `ab27c64`, version 2016.80,
gfortran on Linux x86-64). The
[README](https://github.com/nuclidahq/rustjoy#readme) tells how this is
checked, with the results for each module.

`NJOY_THREADS=n` sets the number of threads (default: the number of CPUs).
The output is the same for each number.

`rustjoy --version` prints which rustjoy it is and the NJOY2016 version it
ports, for example `rustjoy 0.5.0 (NJOY2016 2016.80, commit ab27c64)`. A
run itself prints the NJOY2016 banner, so that its output stays the same as
NJOY2016's.

The [`examples/`](https://github.com/nuclidahq/rustjoy/tree/main/examples)
folder has 12 input decks with their ENDF files.
