#!/usr/bin/env python3
"""Check the two limits of rustjoy on this machine: for each module call of
the example decks, it must be faster than NJOY2016 and must use less memory.
In time, 0.5 ms more is accepted: the start of rustjoy takes that much longer,
which is seen only in calls of a few milliseconds.

Usage: limits.py NJOY RUSTJOY WORK_DIR [example ...]

NJOY is the optimised build (cmake -DCMAKE_BUILD_TYPE=Release). WORK_DIR is a
new directory; nothing in it is deleted.

Each deck in examples/ is cut into its module calls, and each call is one run
of each program from the same tapes, so that a slow module cannot hide behind
a fast one. The two programs run in turns, on one processor and one thread:
a slow period of the machine is the same for both. The time is the best run.
A call clearly in the limit needs few runs; a close one runs again
until it is clear, up to LIMITS_SECONDS (default 10, about 2 minutes for all).
A call that is over a limit after that is measured again from the start, up to
two times: noise does not give the same result three times. For the memory, the
largest run of rustjoy is compared with the smallest one of NJOY2016, but 1 run
of 100 can be an outlier.

The exit status is 1 if a call is slower or needs more memory. The results do
not depend on stored times, so the check works on any machine, but nothing
else may run on it.
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from split_check import blocks  # noqa: E402

EXAMPLES = os.path.join(HERE, "..", "examples")
# a call is clear if rustjoy needs less than this part of the time limit
CLEAR = 0.9
FEWEST = 5
LONG = 3
# seconds that rustjoy can need more than NJOY2016, for its start
START = 0.0005
# times that a call over a limit is measured
TRIES = 3


class Program:
    """One of the two programs, with its own directory and its results."""

    def __init__(self, name, path, top):
        self.name, self.path, self.dir = name, path, os.path.join(top, name)
        os.makedirs(self.dir)
        self.clear()

    def clear(self):
        self.times, self.memory, self.status = [], [], set()

    def run(self, measure, start, deck, cpu):
        # the tapes as they are before the call; what an earlier run made is
        # emptied, not deleted
        for f in os.listdir(self.dir):
            os.truncate(os.path.join(self.dir, f), 0)
        for f in os.listdir(start):
            shutil.copyfile(os.path.join(start, f), os.path.join(self.dir, f))
        r = subprocess.run([measure, deck, self.path, str(cpu)], cwd=self.dir, capture_output=True, text=True, check=True)
        t, m, s = r.stdout.split()
        self.times.append(float(t))
        self.memory.append(int(m))
        self.status.add(int(s))


def peak(programs):
    """The largest memory of rustjoy and the smallest of NJOY2016, without 1% of
    the runs."""
    a, b = (sorted(p.memory) for p in programs)
    return a[len(a) // 100], b[-1 - len(b) // 100]


def call(programs, measure, start, deck, cpu, seconds):
    """Measure one module call. Returns what is wrong with it ('' if nothing)."""
    for _ in range(TRIES):
        for p in programs:
            p.clear()
        wrong = once(programs, measure, start, deck, cpu, seconds)
        if not wrong or wrong.startswith("exit"):
            break
    return wrong


def once(programs, measure, start, deck, cpu, seconds):
    njoy, rust = programs
    turn = 0
    while True:
        for p in programs if turn % 2 == 0 else programs[::-1]:
            p.run(measure, start, deck, cpu)
        turn += 1
        if njoy.status != rust.status or len(rust.status) != 1:
            return f"exit status {sorted(rust.status)}, NJOY2016 {sorted(njoy.status)}"
        spent = sum(njoy.times) + sum(rust.times)
        clear = min(rust.times) < CLEAR * (min(njoy.times) + START)
        # (a long call has less scatter)
        if clear and (turn >= FEWEST or turn > 1 and spent > LONG):
            break
        if turn >= FEWEST and spent > seconds:
            break
    wrong = []
    if min(rust.times) >= min(njoy.times) + START:
        wrong.append("SLOWER")
    smallest, largest = peak(programs)
    if largest >= smallest:
        wrong.append("MORE MEMORY")
    return ", ".join(wrong)


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    njoy, rust, work = map(os.path.abspath, sys.argv[1:4])
    os.makedirs(work)
    measure = os.path.join(work, "measure")
    subprocess.run([os.environ.get("CC", "cc"), "-O2", "-o", measure, os.path.join(HERE, "measure.c")], check=True)
    os.environ["NJOY_THREADS"] = "1"
    seconds = float(os.environ.get("LIMITS_SECONDS", "10"))
    cpu = max(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else -1
    names = sys.argv[4:] or sorted(d for d in os.listdir(EXAMPLES) if os.path.exists(os.path.join(EXAMPLES, d, "input")))
    calls = []
    print(f"{'module call':32}{'NJOY2016':>18}{'rustjoy':>18}{'time':>7}{'memory':>8}{'runs':>6}")
    for name in names:
        example = os.path.join(EXAMPLES, name)
        with open(os.path.join(example, "input"), encoding="latin1") as f:
            deck = [b for b in blocks(f.read()) if b[0] != "--"]
        start = os.path.join(work, name, "0")
        os.makedirs(start)
        for f in os.listdir(example):
            if f.startswith("tape"):
                shutil.copyfile(os.path.join(example, f), os.path.join(start, f))
        for k, (module, cards) in enumerate(deck, 1):
            top = os.path.join(work, name, f"{k}-{module}")
            programs = [Program("njoy", njoy, top), Program("rustjoy", rust, top)]
            cards_file = os.path.join(top, "input")
            with open(cards_file, "w", encoding="latin1") as f:
                f.write(cards + "stop\n")
            wrong = call(programs, measure, start, cards_file, cpu, seconds)
            a, b = programs
            smallest, largest = peak(programs)
            t, m = min(b.times) / min(a.times), largest / smallest
            calls.append((module, t, m, wrong))
            print(
                f"{name + ' ' + str(k) + ' ' + module:32}"
                f"{1e3 * min(a.times):8.2f} ms{smallest / 1024:4.0f} MB{1e3 * min(b.times):8.2f} ms{largest / 1024:4.0f} MB"
                f"{t:7.2f}{m:8.2f}{len(b.times):6}  {wrong}",
                flush=True,
            )
            # the next call starts from these tapes (not the listing)
            start = os.path.join(top, "after")
            os.makedirs(start)
            for f in os.listdir(b.dir):
                if f != "output":
                    shutil.copyfile(os.path.join(b.dir, f), os.path.join(start, f))
    bad = [c for c in calls if c[3]]
    slower = sum(c[1] >= 1 for c in calls)
    print(
        f"{len(calls)} calls of {len({c[0] for c in calls})} modules, {len(bad)} over a limit, "
        f"{slower} slower than NJOY2016; "
        f"largest part of NJOY2016: time {max(c[1] for c in calls):.2f}, memory {max(c[2] for c in calls):.2f}"
    )
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
