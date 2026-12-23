"""Unit tests of the data types and formats, on small fake tapes made in
memory. No ENDF file and no NJOY module."""

from __future__ import annotations

import pytest
from fake_tapes import FE56, H2, PHOTON, library, tape_of

import rustjoy as rj
from rustjoy import DataError, Evaluation, FormatError, Library, Pointwise


def test_an_evaluation_has_its_material() -> None:
    e = H2.evaluation()
    assert (e.name, e.mat, e.za, e.kind) == ("H2", 128, 1002.0, "neutron")
    assert e.sections == [(1, 451), (3, 1), (3, 2)]
    assert H2.but(nsub=PHOTON).evaluation().kind == "photon"


def test_an_evaluation_has_one_material_and_one_block() -> None:
    with pytest.raises(DataError, match="use a Library"):
        Evaluation.from_bytes(tape_of([H2, FE56]))
    with pytest.raises(DataError, match="2 blocks"):
        H2.but(temperatures=(0.0, 300.0)).evaluation()
    with pytest.raises(DataError, match="no material"):
        Evaluation.from_bytes(tape_of([]))


def test_a_library_knows_its_materials() -> None:
    lib = library([H2, FE56])
    assert lib.names == ["H2", "Fe56"]
    assert len(lib) == 2
    assert "fe56" in lib and "H2" in lib and 2631 in lib
    assert "U235" not in lib and 9228 not in lib


def test_a_library_has_one_block_for_each_material() -> None:
    with pytest.raises(DataError, match="read it as Pointwise"):
        library([H2.but(temperatures=(300.0, 600.0))])


def test_a_library_names_what_is_missing() -> None:
    lib = library([H2, FE56])
    with pytest.raises(KeyError, match="H2, Fe56"):
        lib["U235"]
    with pytest.raises(KeyError):
        lib[9228]
    with pytest.raises(IndexError):
        lib.at(2)


def test_pointwise_has_each_temperature() -> None:
    p = H2.but(temperatures=(300.0, 600.0)).pointwise()
    assert p.temperatures == [300.0, 600.0]
    assert p.evaluation is None
    assert p.history == []


def test_has_section() -> None:
    e = H2.evaluation()
    assert e.has_section(mf=3, mt=2) and not e.has_section(mf=10, mt=5)
    p = H2.but(temperatures=(300.0, 600.0)).pointwise()
    assert p.sections == [(1, 451), (3, 1), (3, 2)]
    assert p.has_section(3, 2) and not p.has_section(10, 5)


def test_pointwise_with_its_evaluation() -> None:
    p = H2.pointwise()
    assert p.with_evaluation(H2.evaluation()).evaluation is not None
    with pytest.raises(DataError, match="MAT 2631"):
        p.with_evaluation(FE56.evaluation())


def test_text_bytes_go_back_the_same() -> None:
    assert H2.evaluation().to_bytes() == H2.bytes()
    assert H2.pointwise().to_bytes(format="endf") == H2.bytes()


def test_formats() -> None:
    assert {"endf", "njoy-binary"} <= set(rj.formats())
    with pytest.raises(FormatError, match="no-such-format"):
        H2.evaluation().to_bytes(format="no-such-format")
    with pytest.raises(FormatError):
        Pointwise.from_bytes(H2.bytes(), format="no-such-format")


def test_errors_are_value_errors() -> None:
    assert issubclass(DataError, ValueError) and issubclass(FormatError, ValueError)
    assert isinstance(library([H2]), Library)
