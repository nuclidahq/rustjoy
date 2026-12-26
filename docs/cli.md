# The `rustjoy` command

`rustjoy` is a drop-in replacement for the `njoy` program for the ported
modules. It reads the input deck from standard input, writes the listing
to `output` and reads and writes `tapeNN` files, as NJOY2016 does:

```bash
rustjoy < input
```

The command comes with the Python package (`pip install rustjoy`), with Cargo
and in the release binaries (see {doc}`install`). `python -m rustjoy` is the
same command.

Programs that run NJOY by its deck can run `rustjoy` in its place, for example
OpenMC:

```python
import openmc.data

openmc.data.njoy.make_ace("n-026_Fe_056.endf", njoy_exec="rustjoy")
```

The modules are MODER, RECONR, BROADR, HEATR, THERMR, UNRESR, GASPR, PURR,
LEAPR, MIXR, RESXSR, MATXSR, WIMSR, DTFR, GAMINR, GROUPR, POWR, ERRORR, COVR,
PLOTR, VIEWR and ACER. Another module name
stops the run with `illegal module name`; run those modules with the
Fortran `njoy` on the same tapes.

The output (the exit status, standard output, the listing and each tape)
is byte for byte the same as NJOY2016 (commit `ab27c64`, version 2016.80,
gfortran on Linux x86-64). The
[README](https://github.com/nuclidahq/rustjoy#readme) tells how this is
checked, with the results for each module.

`NJOY_THREADS=n` sets the number of threads (default: the number of CPUs).
The output is the same for each number.

`rustjoy --version` (or `-V`) prints the version of rustjoy and of the
NJOY2016 it ports.

The [`examples/`](https://github.com/nuclidahq/rustjoy/tree/main/examples)
folder has 17 input decks with their ENDF files.
