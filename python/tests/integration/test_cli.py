"""The ``rustjoy`` command of the package (``rustjoy._cli``).

* ``python -m rustjoy`` runs a deck as the ``rustjoy`` program does: the
  tapes are those of NJOY2016 (``examples/h2-reconr/reference.txt``).
* An NJOY error gives exit status 77, with the message in the terminal
  output and ``STOP 77`` on standard error, as NJOY2016 writes them.
* ``--version`` names rustjoy and the NJOY2016 that it ports.
* The package declares the ``rustjoy`` console script.
"""

from __future__ import annotations

import hashlib
import platform
import shutil
import subprocess
import sys
from importlib.metadata import entry_points
from pathlib import Path

import pytest

import rustjoy

EXAMPLES = Path(__file__).parent.parent.parent.parent / "examples"
LINUX_X86_64 = platform.system() == "Linux" and platform.machine() in ("x86_64", "AMD64")


def command(args: list[str], cwd: Path, deck: str = "") -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-m", "rustjoy", *args], cwd=cwd, input=deck, capture_output=True, text=True
    )


def reference(name: str) -> dict[str, str]:
    sums = {}
    for line in (EXAMPLES / name / "reference.txt").read_text().splitlines():
        parts = line.split()
        if len(parts) == 3 and not line.startswith("#"):
            sums[parts[2]] = parts[0]
    return sums


@pytest.mark.skipif(not LINUX_X86_64, reason="reference tapes from Linux x86-64")
def test_a_deck_gives_the_njoy2016_tapes(tmp_path: Path) -> None:
    shutil.copy(EXAMPLES / "h2-reconr" / "tape20", tmp_path / "tape20")
    deck = (EXAMPLES / "h2-reconr" / "input").read_text()
    run = command([], tmp_path, deck)
    assert run.returncode == 0, run.stderr
    assert " reconr..." in run.stdout
    assert (tmp_path / "output").is_file()
    tape100 = hashlib.sha256((tmp_path / "tape100").read_bytes()).hexdigest()
    assert tape100 == reference("h2-reconr")["tape100"]


def test_an_njoy_error_gives_status_77(tmp_path: Path) -> None:
    shutil.copy(EXAMPLES / "h2-reconr" / "tape20", tmp_path / "tape20")
    run = command([], tmp_path, "reconr\n20 100\n'x' /\n9999 /\n0.001 /\n0 /\nstop\n")
    assert run.returncode == 77
    assert "***error in " in run.stdout
    assert run.stderr.strip() == "STOP 77"


def test_version(tmp_path: Path) -> None:
    run = command(["--version"], tmp_path)
    assert run.returncode == 0
    assert run.stdout == f"rustjoy {rustjoy.__version__} (NJOY2016 {rustjoy.NJOY_VERSION}, commit {rustjoy.NJOY_COMMIT})\n"
    assert list(tmp_path.iterdir()) == []


def test_the_console_script_is_declared() -> None:
    scripts = entry_points(group="console_scripts")
    assert [e.value for e in scripts if e.name == "rustjoy"] == ["rustjoy._cli:main"]
