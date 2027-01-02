# Validation of the examples

Each input deck in `examples/` has the SHA-256 checksum of each file that
NJOY2016 writes for it (`examples/NAME/reference.txt`). There are 20 decks.
They use all the modules: RECONR, BROADR, HEATR, THERMR, UNRESR, PURR,
GASPR, GROUPR, GAMINR, ERRORR, COVR, MIXR, RESXSR, MATXSR, WIMSR, CCCCR, LEAPR,
ACER, DTFR, POWR, PLOTR, VIEWR and MODER.

Two test suites compare with these checksums:

* `tests/examples.rs` runs each deck with the `rustjoy` command. Every
  file is the same as the NJOY2016 file, with the listing and the standard
  output.
* `python/tests/examples/` has one Python file for each deck
  (`test_NAME.py` for `examples/NAME/input`). Each file does the work of
  its deck with the
  Python operations (`Evaluation | Reconstruct() | ...`) and compares the
  files. The modules that do not have an operation yet (ERRORR, COVR, PLOTR,
  VIEWR, ACER, MATXSR, WIMSR, CCCCR, POWR) run with the functions of {mod}`rustjoy.njoy`. So does
  DTFR in the `photon-gaminr` deck, which writes two materials in one
  table.

Binary tapes are compared with the bytes that NJOY2016 fills from memory
that it did not set (part of the tape label and of the MF1/MT451 text)
masked. The reference files are from Linux x86-64, so the comparison runs
there only.

## Where an operation is not the same as NJOY

The operations give the same data as NJOY2016. Some files are not byte for byte
the same, because NJOY does something that depends on the deck and not on
the data. The tests compare these files in a different way:

* **Line numbers.** When RECONR or MIXR write text, NJOY does not start
  the line numbers again in each section. The operations (and MODER) do. The
  test compares the binary tapes of the operation and of the
  {func}`rustjoy.njoy.reconr` function, then the text of the function.
* **More than one material in one module run.** An operation does one material.
  The test joins the tapes of the materials.
* **GAMINR state.** NJOY keeps some values from one material to the next
  in a GAMINR run. In the `photon-gaminr` deck, the U-92 incoherent
  scattering (MT504) values depend on the H-1 run before them (by about
  0.4%). An operation does one material, so it gives the U-92 values from a
  clean start.
* **VIEWR state.** NJOY VIEWR keeps the PostScript dash state from one run
  to the next in a deck. The second plot of `h2-viewr` (tape38) is not
  compared.

## NJOY2016 errors that the operations correct

The `rustjoy` command and the {mod}`rustjoy.njoy` functions keep these, so
that they stay the same as NJOY2016. The operations correct them:

* **MIXR tape label.** MIXR writes a tape end record in place of the tape
  label. MODER cannot read a binary tape that starts with it. The
  {func}`rustjoy.mix` function writes a tape label.
* **GAMINR binary output.** A binary GAMINR tape has no title word in
  MF1/MT451 (NTW is 0). MODER then reads the group bounds one word off,
  and writes 1.0E+12 in place of the first bound when it writes text. The
  {class}`rustjoy.operations.PhotonGroupAverage` operation writes a tape that has the title
  word, so its text is correct. NJOY writes memory that it did not set in
  that title word; the operation writes zero.
