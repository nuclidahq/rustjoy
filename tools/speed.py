#!/usr/bin/env python3
"""Time every corpus case with NJOY2016 and with rustjoy, one run at a time.

Usage: speed.py NJOY RUST_BIN OUT.jsonl CORPUS_DIR [CORPUS_DIR ...]

NJOY is normally the optimised build (cmake -DCMAKE_BUILD_TYPE=Release). The
modules before the timed call run with rustjoy, or with NJOY if rustjoy does
not have one of them (the tapes are the same).
Each case runs with NJOY, with rustjoy on 1 thread and with rustjoy on
SPEED_THREADS threads (default 4), in turns, so that a slow period of the
machine is the same for all. The time is the best run. A short case runs more
often; a case where rustjoy is less than 1.25x faster is measured again.
Nothing else must run on the machine.

A case that is in OUT.jsonl already is not run again.
SPEED_CASES=name,name limits the cases.
"""
import json
import os
import subprocess
import sys
import tempfile
import time


def run(binary, d, inp, threads):
    env = dict(os.environ, NJOY_THREADS=str(threads))
    with open(os.path.join(d, inp), "rb") as i:
        t = time.perf_counter()
        r = subprocess.run([binary], stdin=i, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, cwd=d, env=env)
        return r.returncode, time.perf_counter() - t


def measure(njoy, rust, case, threads):
    with tempfile.TemporaryDirectory() as top:
        pre = os.path.join(top, "pre")
        os.mkdir(pre)
        tapes = os.path.join(case, "tapes")
        for f in os.listdir(tapes):
            os.symlink(os.path.realpath(os.path.join(tapes, f)), os.path.join(pre, f))
        for f in ("pre.input", "run.input"):
            with open(os.path.join(case, f), "rb") as a, open(os.path.join(pre, f), "wb") as b:
                b.write(a.read())
        # a deck with a module that rustjoy does not have (WIMSR, CCCCR) needs NJOY
        if run(rust, pre, "pre.input", threads)[0] != 0 and run(njoy, pre, "pre.input", 1)[0] != 0:
            return None
        if os.path.exists(os.path.join(pre, "output")):
            os.rename(os.path.join(pre, "output"), os.path.join(pre, "pre_output.txt"))
        who = {"njoy": (njoy, 1), "rust1": (rust, 1), "rustn": (rust, threads)}
        best, codes, n = {}, {}, 0

        def turn():
            for k, (binary, th) in who.items():
                with tempfile.TemporaryDirectory(dir=top) as d:
                    for f in os.listdir(pre):
                        os.symlink(os.path.join(pre, f), os.path.join(d, f))
                    codes[k], t = run(binary, d, "run.input", th)
                    best[k] = min(best.get(k, t), t)

        while True:
            turn()
            n += 1
            t = best["njoy"]
            want = 5 if t < 1 else 3 if t < 5 else 1 if t > 20 else 2
            if best["njoy"] < 1.25 * max(best["rust1"], best["rustn"]):
                want = 25 if t < 0.1 else 11 if t < 1 else 6
            # a run that only starts and stops: the scatter is larger than the difference
            if t < 0.02 and best["njoy"] < 1.05 * max(best["rust1"], best["rustn"]):
                want = 150
            if n >= want:
                break
        return {**{k: round(v, 5) for k, v in best.items()}, "runs": n, "codes": codes}


def main():
    njoy, rust, out = [os.path.abspath(x) for x in sys.argv[1:4]]
    threads = int(os.environ.get("SPEED_THREADS", "4"))
    only = os.environ.get("SPEED_CASES")
    done = set()
    if os.path.exists(out):
        with open(out) as f:
            done = {(r["corpus"], r["case"]) for r in map(json.loads, f)}
    for corpus in sys.argv[4:]:
        name = os.path.basename(os.path.abspath(corpus))
        for c in sorted(os.listdir(corpus)):
            if (name, c) in done or (only and c not in only.split(",")):
                continue
            r = measure(njoy, rust, os.path.abspath(os.path.join(corpus, c)), threads)
            with open(out, "a") as f:
                f.write(json.dumps({"corpus": name, "case": c, **(r or {"setup": "failed"})}) + "\n")


if __name__ == "__main__":
    main()
