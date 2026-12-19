#!/usr/bin/env python3
"""Run the equivalence corpora with one program on any operating system, and
compare the results between operating systems. Used by the "pure-libm
platforms" workflow to show that a --features pure-libm build gives the same
bytes on Linux, macOS and Windows.

  platform_digest.py pack CORPORA_DIR NJOY2016_DIR ARCHIVE
      Pack the corpora that tools/corpus_module.sh made (on Linux) into a tar
      file that any system can unpack. Symbolic links become entries of
      links.json in each case: a link into NJOY2016 or into the corpora is
      copied when the case runs (as compare.py copies the tapes); a relative
      link (a file that pre.input makes) stays a link. A link into this
      repository (examples/endf) is copied from the checkout that runs.

  platform_digest.py run PROGRAM ARCHIVE NJOY2016_DIR WORK_DIR DIGEST_JSON
      Run every case of ARCHIVE as compare.py runs it (pre.input, then
      run.input with the same program) and write the SHA-256 of each output,
      after the masks of compare.py, to DIGEST_JSON. The case directories are
      deleted after each case.

  platform_digest.py compare DIGEST_JSON...
      Compare digest files from different systems. Exit status 1 if any case
      differs.

The masks, the files that are compared and the way a case runs are those of
tools/compare.py (imported from it).
"""
import hashlib
import io
import json
import os
import shutil
import sys
import tarfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import mask_tape, mask_text, run, snapshot  # noqa: E402

LINKS = "links.json"
REPO = os.path.realpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))


def pack(corpora, njoy, archive):
    corpora, njoy = os.path.abspath(corpora), os.path.realpath(njoy)
    real_corpora = os.path.realpath(corpora)
    sets = sorted(d for d in os.listdir(corpora)
                  if not d.startswith(".") and os.path.isdir(os.path.join(corpora, d)))
    links = {}  # case dir (relative to corpora) -> {name: spec}

    def spec(path):
        t = os.readlink(path)
        if not os.path.isabs(t):
            return "rel:" + t
        rt = os.path.realpath(path)
        if not os.path.exists(rt):
            sys.exit("dangling link %s -> %s" % (path, t))
        for root, tag in ((njoy, "njoy:"), (real_corpora, "corpus:"), (REPO, "repo:")):
            if rt.startswith(root + os.sep):
                return tag + os.path.relpath(rt, root).replace(os.sep, "/")
        sys.exit("link %s -> %s points outside NJOY2016, the corpora and this repository" % (path, t))

    with tarfile.open(archive, "w:gz") as tar:
        for top in sorted(os.listdir(corpora)):
            for d, dirs, files in os.walk(os.path.join(corpora, top)):
                dirs.sort()
                rel = os.path.relpath(d, corpora).replace(os.sep, "/")
                tar.add(d, arcname=rel, recursive=False)  # keeps empty dirs
                for f in sorted(files + [x for x in dirs if os.path.islink(os.path.join(d, x))]):
                    p = os.path.join(d, f)
                    if os.path.islink(p):
                        links.setdefault(rel, {})[f] = spec(p)
                    else:
                        tar.add(p, arcname=rel + "/" + f, recursive=False)
        data = json.dumps({"sets": sets, "links": links}, indent=1, sort_keys=True).encode()
        ti = tarfile.TarInfo(LINKS)
        ti.size = len(data)
        tar.addfile(ti, io.BytesIO(data))
    print("packed %d sets, %d links: %s" % (len(sets), sum(len(v) for v in links.values()), " ".join(sets)))


def sha(b):
    return hashlib.sha256(b).hexdigest()


def place(src_root, rel_dir, dst, links, njoy):
    """Copy the directory rel_dir of the unpacked corpora to dst, with its links
    resolved as compare.py resolves them (copytree without symlinks=True, then
    relative links again as links)."""
    src = os.path.join(src_root, rel_dir)
    os.makedirs(dst)
    for f in sorted(os.listdir(src)) if os.path.isdir(src) else []:
        if os.path.isfile(os.path.join(src, f)):
            shutil.copy(os.path.join(src, f), os.path.join(dst, f))
    for f, s in sorted(links.get(rel_dir.replace(os.sep, "/"), {}).items()):
        kind, _, t = s.partition(":")
        q = os.path.join(dst, f)
        if kind == "rel":
            os.symlink(t, q)
        else:
            root = {"njoy": njoy, "corpus": src_root, "repo": REPO}[kind]
            shutil.copy(os.path.join(root, *t.split("/")), q)


def run_case(program, root, set_name, case, links, njoy, work, timeout):
    base = os.path.join(work, case)
    pre = os.path.join(base, "pre")
    place(root, set_name + "/" + case + "/tapes", pre, links, njoy)
    shutil.copy(os.path.join(root, set_name, case, "pre.input"), pre)
    shutil.copy(os.path.join(root, set_name, case, "run.input"), pre)
    try:
        rc, _, _, _ = run(program, pre, "pre.input", timeout)
    except Exception as e:  # timeout
        return {"status": "error", "error": "setup " + type(e).__name__}
    if rc != 0:
        return {"status": "setup-failed", "setup_rc": rc}
    if os.path.exists(os.path.join(pre, "output")):
        os.rename(os.path.join(pre, "output"), os.path.join(pre, "pre_output.txt"))
    d = os.path.join(base, "run")
    os.makedirs(d)
    for f in os.listdir(pre):
        os.symlink(os.path.join(pre, f), os.path.join(d, f))
    snap0 = snapshot(d)
    try:
        rc, out, _, _ = run(program, d, "run.input", timeout)
    except Exception as e:  # timeout
        return {"status": "error", "error": type(e).__name__}
    files = {}
    for f, v in sorted(snapshot(d).items()):
        if snap0.get(f) == v:
            continue
        b = open(os.path.join(d, f), "rb").read()
        files[f] = sha(mask_text(b) if f == "output" else mask_tape(b))
    files["<stdout>"] = sha(mask_text(out))
    return {"status": "ran", "rc": rc, "files": files}


def rmtree(p):
    def onerr(func, path, _):
        os.chmod(path, 0o700)
        func(path)
    shutil.rmtree(p, onerror=onerr)


def run_all(program, archive, njoy, work, out):
    program, njoy, work = os.path.abspath(program), os.path.abspath(njoy), os.path.abspath(work)
    timeout = int(os.environ.get("CASE_TIMEOUT", "1800"))
    root = os.path.join(work, "corpora")
    os.makedirs(root)
    with tarfile.open(archive) as tar:
        try:
            tar.extractall(root, filter="data")
        except TypeError:  # Python before 3.12
            tar.extractall(root)
    meta = json.load(open(os.path.join(root, LINKS)))
    links = meta["links"]
    result = {}
    for s in meta["sets"]:
        result[s] = {}
        sw = os.path.join(work, "cases", s)
        os.makedirs(sw)
        for c in sorted(os.listdir(os.path.join(root, s))):
            r = run_case(program, root, s, c, links, njoy, sw, timeout)
            result[s][c] = r
            print("%-12s %-24s %s %s" % (s, c, r["status"], r.get("rc", "")), flush=True)
            rmtree(os.path.join(sw, c))
    json.dump(result, open(out, "w"), indent=1, sort_keys=True)
    n = sum(len(v) for v in result.values())
    nf = sum(1 for v in result.values() for r in v.values() if r["status"] != "ran")
    print("%d cases, %d did not run (setup failed or error)" % (n, nf))


def compare(paths):
    runs = {p: json.load(open(p)) for p in paths}
    ref = paths[0]
    bad = 0
    total = 0
    lines = []
    for s in sorted(set().union(*[set(r) for r in runs.values()])):
        cases = sorted(set().union(*[set(r.get(s, {})) for r in runs.values()]))
        nd = 0
        for c in cases:
            total += 1
            got = {p: runs[p].get(s, {}).get(c) for p in paths}
            if any(g != got[ref] for g in got.values()):
                nd += 1
                bad += 1
                diff = []
                for p, g in got.items():
                    if g == got[ref]:
                        continue
                    if g is None or got[ref] is None or g.get("status") != got[ref].get("status"):
                        diff.append("%s: %s" % (os.path.basename(p), None if g is None else g.get("status")))
                    else:
                        fs = sorted(f for f in set(g.get("files", {})) | set(got[ref].get("files", {}))
                                    if g.get("files", {}).get(f) != got[ref].get("files", {}).get(f))
                        diff.append("%s: %s" % (os.path.basename(p), " ".join(fs) or "rc"))
                print("DIFFERS %s %s (against %s): %s" % (s, c, os.path.basename(ref), "; ".join(diff)))
        lines.append("| %s | %d | %d |" % (s, len(cases), nd))
    nf = {os.path.basename(p): sum(1 for v in r.values() for x in v.values() if x["status"] != "ran")
          for p, r in runs.items()}
    summary = ["Compared: " + ", ".join(os.path.basename(p) for p in paths), "",
               "| Set | Cases | Differ |", "| --- | --- | --- |"] + lines + [
               "", "Cases that did not run (the same on every system, or listed above): %s" % nf,
               "", "**%d of %d cases differ between systems.**" % (bad, total)]
    print("\n".join(summary))
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as f:
            f.write("\n".join(summary) + "\n")
    return 1 if bad else 0


def main():
    a = sys.argv[1:]
    if a[:1] == ["pack"] and len(a) == 4:
        pack(*a[1:])
    elif a[:1] == ["run"] and len(a) == 6:
        run_all(*a[1:])
    elif a[:1] == ["compare"] and len(a) >= 3:
        sys.exit(compare(a[1:]))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
