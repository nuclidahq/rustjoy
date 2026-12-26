"""The ``rustjoy`` command that pip installs with the package."""

from __future__ import annotations

import hashlib
import platform
import shutil
import signal
import subprocess
import sys
import sysconfig
from pathlib import Path

import pytest

import rustjoy

EXAMPLE = Path(__file__).resolve().parents[3] / "examples" / "h2-reconr"
LINUX_X86_64 = platform.system() == "Linux" and platform.machine() in ("x86_64", "AMD64")

SCRIPT = [str(Path(sysconfig.get_path("scripts")) / ("rustjoy.exe" if platform.system() == "Windows" else "rustjoy"))]
MODULE = [sys.executable, "-m", "rustjoy"]


def check_tape100(folder: Path) -> None:
    """The run wrote its files; on Linux x86-64, the tape is that of NJOY2016."""
    assert (folder / "output").stat().st_size > 0
    tape = (folder / "tape100").read_bytes()
    assert tape
    if LINUX_X86_64 and not rustjoy.PURE_LIBM:
        lines = (EXAMPLE / "reference.txt").read_text().splitlines()
        sums = {x[2]: x[0] for x in map(str.split, lines) if len(x) == 3 and x[0] != "#"}
        assert hashlib.sha256(tape).hexdigest() == sums["tape100"]


@pytest.mark.parametrize("command", [SCRIPT, MODULE], ids=["script", "module"])
def test_a_deck_runs(command: list[str], tmp_path: Path) -> None:
    shutil.copy(EXAMPLE / "tape20", tmp_path)
    deck = (EXAMPLE / "input").read_bytes()
    run = subprocess.run(command, cwd=tmp_path, input=deck, capture_output=True, timeout=120)
    assert run.returncode == 0, run.stderr
    assert b" reconr..." in run.stdout
    # the last line of the terminal output is there: nothing stays in a buffer
    assert run.stdout.rstrip().endswith(b"*" * 77)
    check_tape100(tmp_path)


def test_a_deck_runs_while_standard_input_stays_open(tmp_path: Path) -> None:
    """``openmc.data.njoy.run`` does not close the pipe that it writes to."""
    shutil.copy(EXAMPLE / "tape20", tmp_path)
    with subprocess.Popen(SCRIPT, cwd=tmp_path, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL) as run:
        assert run.stdin is not None
        run.stdin.write((EXAMPLE / "input").read_bytes())
        run.stdin.flush()
        try:
            assert run.wait(timeout=120) == 0
        finally:
            run.kill()
    check_tape100(tmp_path)


@pytest.mark.skipif(platform.system() == "Windows", reason="POSIX signals")
@pytest.mark.parametrize(
    "action, status", [(signal.SIG_DFL, -signal.SIGINT), (signal.SIG_IGN, 0)], ids=["default", "ignored"]
)
def test_ctrl_c(action: signal.Handlers, status: int, tmp_path: Path) -> None:
    """Ctrl-C stops the run at once, as it stops the Cargo program. When the
    process starts with Ctrl-C ignored (``rustjoy < input &`` in a script),
    the run continues to its end."""
    shutil.copy(EXAMPLE / "tape20", tmp_path)
    with subprocess.Popen(
        SCRIPT,
        cwd=tmp_path,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        preexec_fn=lambda: signal.signal(signal.SIGINT, action),
    ) as run:
        assert run.stdin is not None and run.stdout is not None
        try:
            # the first line of the banner: the run waits for its deck
            run.stdout.readline()
            run.send_signal(signal.SIGINT)
            if action == signal.SIG_IGN:
                run.stdin.write((EXAMPLE / "input").read_bytes())
                run.stdin.flush()
            assert run.wait(timeout=30) == status
        finally:
            run.kill()


def test_an_njoy_error_has_the_status_of_njoy(tmp_path: Path) -> None:
    shutil.copy(EXAMPLE / "tape20", tmp_path)
    deck = b"reconr\n20 100\n'x' /\n9999 /\n0.001 /\n0 /\nstop\n"
    run = subprocess.run(SCRIPT, cwd=tmp_path, input=deck, capture_output=True, timeout=120)
    assert run.returncode == 77
    assert b"***error in " in run.stdout
    assert run.stderr.split() == [b"STOP", b"77"]


def test_the_end_of_the_deck_before_stop(tmp_path: Path) -> None:
    run = subprocess.run(SCRIPT, cwd=tmp_path, input=b"", capture_output=True, timeout=120)
    assert run.returncode == 2
    assert b"End of file" in run.stderr


def test_version(tmp_path: Path) -> None:
    run = subprocess.run([*SCRIPT, "--version"], cwd=tmp_path, capture_output=True, text=True, timeout=120)
    assert run.returncode == 0
    assert run.stdout.startswith(f"rustjoy {rustjoy.__version__} (NJOY2016 ")
    assert not list(tmp_path.iterdir())
