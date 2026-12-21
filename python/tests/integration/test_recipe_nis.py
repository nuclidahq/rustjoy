"""Recipes on real evaluations: each operation gives the bytes of the
function, and the NIS recipe gives the bytes of the NIS pipeline (operation
by operation, with NJOY in a parallel Python thread).

The evaluations are the NJOY2016 test resources: set ``NJOY2016_RESOURCES``
to the folder (default: ``../data/NJOY2016/tests/resources`` next to the
repository). The tests skip if a file is not there. With ``NIS_DIR`` set to
a NIS checkout (with ``processing/nisdata``), the NIS tests also use the NIS
1102-group bounds and its MT5 function (``add_residual_production_text``);
without it they use the 175-group structure of GROUPIE and no MT5 operation.

The end-to-end test runs the UKAEA input decks of NIS with the Fortran
programs, and compares the output with the recipe. It needs:
``NIS_DECKS_DIR`` (a NIS checkout whose ``processing/nisdata/pipeline.py``
runs the decks), ``NJOY2016_EXE`` (the Fortran NJOY2016 program),
``PREPRO_BIN`` (a folder with the PREPRO programs ``linear``, ``recent``,
``sigma1``, ``sixpak``, ``merger``, ``activate``, ``fixup``, ``dictin`` and
``groupie``) and ``NIS_DIR`` (for the MT5 function). Without them, it skips.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Callable, Optional

import pytest

import rustjoy as rj
import rustjoy.prustpro as pp
from rustjoy import Evaluation, Pointwise
from rustjoy.njoy import Tape
from rustjoy.operations import (
    ALL,
    Activate,
    Broaden,
    Dictin,
    Fixup,
    GasProduction,
    Groupie,
    Heating,
    Keep,
    Linear,
    Merger,
    Recent,
    Reconstruct,
    Select,
    Sigma1,
    Sixpak,
    Operation,
    Unresolved,
)

HERE = Path(__file__).resolve()
RESOURCES = Path(os.environ.get("NJOY2016_RESOURCES", HERE.parents[4] / "data" / "NJOY2016" / "tests" / "resources"))
NIS_DIR = os.environ.get("NIS_DIR")
NIS_DECKS_DIR = os.environ.get("NIS_DECKS_DIR")
NJOY2016_EXE = os.environ.get("NJOY2016_EXE")
PREPRO_BIN = os.environ.get("PREPRO_BIN")

FILES = {
    "Ni63": ("n-028_Ni_063-ENDF8.0.endf", 2834),
    "Ar37": ("n-018_Ar_37-tendl2023.endf", 1828),
}

# The NIS settings (nisdata/decks.py, UKAEA settings for rustjoy 0.5).
T = 293.6
XS = 1.0e-10
TOLERANCES = [(0.0, 1.0e-4), (1.0, 1.0e-4), (2.0, 1.0e-3), (2.0e8, 1.0e-3)]
ALL_MATERIALS = [(1, 9999)]
MERGE_PREPRO = [(0, 1, 1, 0, 99, 999), (0, 1, 1, 0, 99, 999)]
MERGE_NJOY = [(1, 1, 1, 9999, 99, 220), (1, 1, 222, 9999, 99, 999)]
MERGE_BOTH = [(0, 1, 1, 0, 99, 999), (0, 3, 203, 0, 3, 447)]
MERGE_SELECT = [(1, 1, 1, 9999, 2, 999), (1, 3, 1, 9999, 3, 2), (1, 3, 4, 9999, 3, 999), (1, 4, 1, 9999, 99, 999)]
MERGE_FINAL = [(0, 1, 1, 0, 3, 999), (0, 8, 1, 0, 8, 999), (0, 10, 1, 0, 10, 999), (0, 33, 1, 0, 33, 999),
               (0, 40, 1, 0, 40, 999)]


def path(name: str) -> Path:
    p = RESOURCES / FILES[name][0]
    if not p.exists():
        pytest.skip(f"no {p} (set NJOY2016_RESOURCES)")
    return p


def nis() -> Optional[Any]:
    if not NIS_DIR:
        return None
    sys.path.insert(0, str(Path(NIS_DIR) / "processing"))
    import nisdata.mt5 as mt5  # type: ignore[import-not-found]

    return mt5


def group_bounds() -> Optional[list[float]]:
    if not NIS_DIR:
        return None
    return [float(v) for v in (Path(NIS_DIR) / "processing" / "nisdata" / "ukaea1102.txt").read_text().split()]


def njoy(mat: int) -> rj.Pipeline[Any, Any]:
    return (Reconstruct(tolerance=0.001, label=f"pendf for material {mat}")
            | Broaden(temperatures=[T], tolerance=0.001)
            | Unresolved(temperatures=[T], sigma_zeros=[1e10])
            | Heating(kerma=["elastic", "nonelastic", "inelastic", "fission", "disappearance", "proton", "alpha"],
                      local_photons=True, listing="checks")
            | Heating(kerma=["photon", "kinematic", "damage", "elastic-damage", "inelastic-damage",
                             "disappearance-damage"], local_photons=True, listing="checks")
            | GasProduction())


def group() -> rj.Pipeline[Any, Any]:
    bounds = group_bounds()
    groupie = (Groupie(group_bounds=bounds, band_method=0, weight_spectrum=-1, extend_low=True,
                       library_id="Groupie UKAEA-1102 groups", ranges=[(1, 1, 1, 9999, 99, 999)])
               if bounds else Groupie(band_method=0, weight_spectrum=-1, ranges=[(1, 1, 1, 9999, 99, 999)]))
    return (Fixup(reconstruct_mode=1, delete_out_of_order=False, delete_duplicates=False, create_missing=False)
            | Dictin() | groupie)


def mt5_function() -> Optional[Callable[[Any, Any], Any]]:
    """The NIS MT5 function on two tapes: (the tape to change, the tape with the MT5 data)."""
    mt5 = nis()
    if mt5 is None:
        return None

    def add(tape: Any, source: Any) -> Pointwise:
        text, _ = mt5.add_residual_production_text(tape.to_bytes().decode(), source.to_bytes().decode())
        return Pointwise.from_bytes(text.encode())

    return add


def nis_05(file: Path, mat: int) -> bytes:
    """The NIS pipeline, operation by operation with the functions (NIS
    processing/nisdata/pipeline.py)."""
    with ThreadPoolExecutor(1) as pool:
        fut = pool.submit(lambda: njoy(mat).run(Evaluation.from_file(file), threads=1))
        t = Tape.from_file(str(file))
        linear = pp.linear(t, tolerance=1e-4, minimum_cross_section=XS)
        recent = pp.recent(linear, tolerance_table=TOLERANCES, minimum_cross_section=XS, ranges=ALL_MATERIALS)
        sigma1 = pp.sigma1(recent, temperature=T, tolerance_table=TOLERANCES, minimum_cross_section=XS)
        iso = pp.linearize_mf9(sigma1, tolerance=1e-2, minimum_cross_section=XS)
        merged = pp.merger([sigma1] + ([iso] if iso else []), label="", tape_number=0, requests=MERGE_PREPRO)
        activated = pp.activate(merged)
        pendf = fut.result().tape
    m1 = pp.merger([pendf], label="", tape_number=0, requests=MERGE_NJOY)
    m2 = pp.merger([activated, m1], label="", tape_number=0, requests=MERGE_BOTH)
    m3 = pp.merger([m2], label="", tape_number=0, requests=MERGE_SELECT)
    m4 = pp.merger([m3], label="", tape_number=0, requests=MERGE_FINAL)
    add = mt5_function()
    final = add(m4, sigma1) if add else Pointwise.from_bytes(m4.to_bytes())
    return group().run(final).to_bytes()  # type: ignore[no-any-return]


def nis_recipe(mat: int) -> rj.Pipeline[Any, Any]:
    """The NIS processing as one recipe. The MT5 operation reads the MT5 data of
    its own input, so it comes before MERGE_FINAL (which removes MF6)."""
    pointwise = (Linear(tolerance=1e-4, minimum_cross_section=XS)
                 | Recent(tolerance_table=TOLERANCES, minimum_cross_section=XS, ranges=ALL)
                 | Sigma1(temperature=T, tolerance_table=TOLERANCES, minimum_cross_section=XS))
    activated = (Keep() & Sixpak(minimum_cross_section=XS)) | Merger(MERGE_PREPRO, label="", tape_number=0) | Activate()
    heating = njoy(mat) | Select(MERGE_NJOY, label="", tape_number=0)
    add = mt5_function()
    mt5: list[Any] = [Operation(lambda t: add(t, t), name="add_mt5")] if add else []
    operations: list[Any] = [Merger(MERGE_BOTH, label="", tape_number=0), Select(MERGE_SELECT, label="", tape_number=0),
                        *mt5, Select(MERGE_FINAL, label="", tape_number=0)]
    p: rj.Pipeline[Any, Any] = ((pointwise | activated) & heating).pipeline()
    for s in operations:
        p = p | s
    return p | group()


@pytest.mark.parametrize("name", ["Ni63", "Ar37"])
@pytest.mark.parametrize("threads", [1, 4])
def test_the_nis_recipe_gives_the_bytes_of_the_nis_05_pipeline(name: str, threads: int) -> None:
    file, mat = path(name), FILES[name][1]
    expected = nis_05(file, mat)
    out = nis_recipe(mat).run(Evaluation.from_file(file), threads=threads)
    assert out.to_bytes() == expected


def b(x: Any) -> bytes:
    return x.to_bytes()  # type: ignore[no-any-return]


@pytest.mark.parametrize("name", ["Ni63", "Ar37"])
def test_each_operation_gives_the_bytes_of_the_05_function(name: str) -> None:
    file = path(name)
    e = Evaluation.from_file(file)
    t = Tape.from_file(str(file))

    lin = pp.linear(t, tolerance=1e-4, minimum_cross_section=XS)
    assert b(Linear(tolerance=1e-4, minimum_cross_section=XS).run(e)) == b(lin)
    assert b(Linear(ranges=ALL).run(e)) == b(pp.linear(t, ranges=[(1, 1, 1, 9999, 99, 999)]))

    rec = pp.recent(lin, tolerance_table=TOLERANCES, minimum_cross_section=XS, ranges=ALL_MATERIALS)
    lin_pw = Pointwise.from_bytes(b(lin))
    assert b(Recent(tolerance_table=TOLERANCES, minimum_cross_section=XS, ranges=ALL).run(lin_pw)) == b(rec)
    assert b(Recent().run(lin_pw)) == b(pp.recent(lin))

    s1 = pp.sigma1(rec, temperature=T, tolerance_table=TOLERANCES, minimum_cross_section=XS)
    rec_pw = Pointwise.from_bytes(b(rec))
    assert b(Sigma1(temperature=T, tolerance_table=TOLERANCES, minimum_cross_section=XS).run(rec_pw)) == b(s1)
    s1r = pp.sigma1(rec, temperature=T, tolerance_table=TOLERANCES, minimum_cross_section=XS, ranges=ALL_MATERIALS)
    assert b(Sigma1(temperature=T, tolerance_table=TOLERANCES, minimum_cross_section=XS, ranges=ALL).run(rec_pw)) == b(s1r)

    s1_pw = Pointwise.from_bytes(b(s1))
    iso = pp.linearize_mf9(s1, tolerance=1e-2, minimum_cross_section=XS)
    six = Sixpak(minimum_cross_section=XS).run(s1_pw)
    assert (six is None) == (iso is None)
    if iso is not None:
        assert b(six) == b(iso)

    m = pp.merger([s1] + ([iso] if iso else []), label="", tape_number=0, requests=MERGE_PREPRO)
    got = ((Keep() & Sixpak(minimum_cross_section=XS)) | Merger(MERGE_PREPRO, label="", tape_number=0)).run(s1_pw)
    assert b(got) == b(m)
    assert b(Select(MERGE_SELECT).run(s1_pw)) == b(pp.merger([s1], requests=MERGE_SELECT))

    act = pp.activate(m)
    m_pw = Pointwise.from_bytes(b(m))
    assert b(Activate().run(m_pw)) == b(act)
    act_pw = Pointwise.from_bytes(b(act))
    fix = pp.fixup(act, reconstruct_mode=1, delete_out_of_order=False, delete_duplicates=False, create_missing=False)
    assert b(Fixup(reconstruct_mode=1, delete_out_of_order=False, delete_duplicates=False,
                   create_missing=False).run(act_pw)) == b(fix)
    assert b(Dictin().run(Pointwise.from_bytes(b(fix)))) == b(pp.dictin(fix))
    gr = pp.groupie(pp.dictin(fix), band_method=0, weight_spectrum=-1, ranges=[(1, 1, 1, 9999, 99, 999)])["tape"]
    assert b(Groupie(band_method=0, weight_spectrum=-1, ranges=[(1, 1, 1, 9999, 99, 999)]).run(
        Pointwise.from_bytes(b(pp.dictin(fix))))) == b(gr)

    # The NJOY operations: the recipe gives the bytes of the function pipeline.
    mat = FILES[name][1]
    assert b((njoy(mat) & Keep()).run(e, threads=2)[0]) == b(njoy(mat).run(e))


def test_the_mt5_operation_before_merge_final_gives_the_same_bytes_when_it_adds_products() -> None:
    """The NIS pipeline adds MF10/MT5 after MERGE_FINAL, from the SIGMA1
    tape. The recipe adds it before MERGE_FINAL, from its own input (the
    MT5 data there is the SIGMA1 data). With MF10/MT5 taken out (so that
    the function adds it), the two orders give the same bytes."""
    add = mt5_function()
    if add is None:
        pytest.skip("set NIS_DIR")
    file, mat = path("Ni63"), FILES["Ni63"][1]
    e = Evaluation.from_file(file)
    t = Tape.from_file(str(file))
    s1 = pp.sigma1(pp.recent(pp.linear(t, tolerance=1e-4, minimum_cross_section=XS), tolerance_table=TOLERANCES,
                             minimum_cross_section=XS, ranges=ALL_MATERIALS),
                   temperature=T, tolerance_table=TOLERANCES, minimum_cross_section=XS)
    m3 = pp.merger([s1], label="", tape_number=0, requests=MERGE_SELECT).to_bytes().decode()
    m3 = "".join(x for x in m3.splitlines(keepends=True) if x[70:75] != "10  5")
    m3t = Tape.from_bytes(m3.encode())
    m4 = pp.merger([m3t], label="", tape_number=0, requests=MERGE_FINAL)
    old = group().run(add(m4, s1)).to_bytes()
    new = (Operation(lambda x: add(x, x), name="add_mt5") | Select(MERGE_FINAL, label="", tape_number=0) | group()).run(
        Pointwise.from_bytes(m3.encode()))
    assert b"10  5" in add(m4, s1).to_bytes()
    assert new.to_bytes() == old
    del e, mat


# The deck pipeline of NIS, in its own Python process (its package is also
# called nisdata). SIXPAK reads the range line with the format
# (I6,2X,I3,I6,2X,I3): "1    1  9999  999" with no leading spaces is MT 999
# to 999, and SIXPAK then makes no MF9 data. The deck means MAT 1-9999 and
# MT 1-999, so this script uses that line until the NIS deck has it.
DECKS_SCRIPT = """
import json, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from nisdata import decks, pipeline
if decks.sixpak("X").splitlines()[1] == "1    1  9999  999":
    decks.sixpak = lambda source: source + "\\n     1    1  9999  999\\n"
tools = pipeline.Tools(njoy=Path(sys.argv[4]), prepro_dir=Path(sys.argv[5]))
tools.check()
r = pipeline.process_file(Path(sys.argv[2]), Path(sys.argv[3]), tools, work_root=Path(sys.argv[3]), force=True)
print(json.dumps({"ok": r.ok, "error": r.error, "output": str(r.output)}))
"""


@pytest.mark.parametrize("name", ["Ni63", "Ar37"])
def test_the_nis_recipe_gives_the_bytes_of_the_fortran_decks(name: str, tmp_path: Path) -> None:
    """End to end: the UKAEA input decks of NIS, run with Fortran NJOY2016
    and PREPRO, against the NIS recipe (1 thread)."""
    if not (NIS_DECKS_DIR and NJOY2016_EXE and PREPRO_BIN and NIS_DIR):
        pytest.skip("set NIS_DECKS_DIR, NJOY2016_EXE, PREPRO_BIN and NIS_DIR")
    file, mat = path(name), FILES[name][1]
    run = subprocess.run(
        [sys.executable, "-I", "-c", DECKS_SCRIPT, str(Path(NIS_DECKS_DIR) / "processing"), str(file), str(tmp_path),
         NJOY2016_EXE, PREPRO_BIN],
        capture_output=True, text=True, check=True,
    )
    result = json.loads(run.stdout.strip().splitlines()[-1])
    assert result["ok"], result["error"]
    decks = Path(result["output"]).read_bytes()
    assert nis_recipe(mat).run(Evaluation.from_file(file), threads=1).to_bytes() == decks


def test_the_full_recipe_of_the_guide_runs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The example "A full recipe" of docs/guide/recipes.md runs as it is."""
    guide = (HERE.parents[3] / "docs" / "guide" / "recipes.md").read_text()
    m = re.search(r"<!-- example: full-recipe -->\n```python\n(.*?)```", guide, re.S)
    assert m, "no full-recipe example in recipes.md"
    shutil.copy(path("Ni63"), tmp_path / "n-028_Ni_063.endf")
    monkeypatch.chdir(tmp_path)
    exec(compile(m.group(1), "recipes.md", "exec"), {})
    assert (tmp_path / "ni63-groups.endf").stat().st_size > 0
