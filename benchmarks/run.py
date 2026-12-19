"""Time one scan at a time in fresh directories. See README.md for setup."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
BACKENDS = ("cpu", "cublas", "fused", "fp16")
TOOLS = BACKENDS + ("yamtk", "moods", "lightmotif", "fimo")


def command(mode, fasta, count):
    if mode in BACKENDS:
        args = ["blamm", "scan"]
        if mode != "cpu":
            args.append("-c")
        args += ["-rc", "-pt", "1e-4"]
        args += ["--count", "-o", "hits.tsv"] if count else ["-o", "hits.gff3"]
        return args + [fasta.with_name("core.jaspar"), fasta]
    if count:
        raise ValueError("Count-only comparisons are restricted to BLAMM")
    if mode == "yamtk":
        return ["yamtk", "scan", "-j", "24", "-N", "1000000000", "-p", "1",
                "-t", "1e-4", "-m", fasta.with_suffix(".meme"), "-s", fasta,
                "-o", "hits.tsv"]
    if mode == "fimo":
        return [sys.executable, HERE / "fimo.py", fasta]
    return [sys.executable, HERE / "libraries.py", mode, fasta]


def tree_pss(pid):
    # Shared tables belong to several forked workers. Summing RSS would
    # count them repeatedly. Include all child processes in each sample.
    base = Path("/proc") / str(pid)
    try:
        children = set()
        for thread in (base / "task").iterdir():
            children.update((thread / "children").read_text().split())
        with (base / "smaps_rollup").open() as rollup:
            pss = next(int(s.split()[1]) for s in rollup if s.startswith("Pss:"))
        return pss + sum(tree_pss(child) for child in children)
    except (FileNotFoundError, ProcessLookupError, StopIteration):
        return 0


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate(wd, mode, count, stats):
    log = (wd / "log").read_text()
    if mode in BACKENDS:
        assert "Loaded 2633 motifs" in log
        if "height" in stats:
            assert f"MATRIX_S_H_CPU = {stats['height']};" in log
        else:
            assert "default values" in log
        n = int(re.search(r"(?:Counted|Wrote) (\d+) matches", log).group(1))
        cuts = wd / "PWMthresholds.txt"
        assert len(cuts.read_text().splitlines()) == 5266
        stats["cutoffs"] = sha(cuts)
        if count:
            out = wd / "hits.tsv"
            rows = out.read_text().splitlines()[1:]
            assert len(rows) == len(set(r.split()[1] for r in rows)) == 2633
            assert sum(int(r.split()[-1]) for r in rows) == n
            assert all(sum(map(int, r.split()[2:4])) == int(r.split()[4]) for r in rows)
            stats.update(counts=sha(out), matches=n, size=out.stat().st_size)
            return []
        files, headers = [wd / "hits.gff3"], 1
    elif mode == "yamtk":
        files, headers = [wd / "hits.tsv"], 3
        with files[0].open() as stream:
            assert "MotifCount=2633 " in (stream.readline() + stream.readline())
    else:
        files = sorted(wd.glob("part-*.tsv"))
        assert files
        headers = 0
        if mode == "fimo":
            assert len(files) == 24
            headers = 24
            ids = [line.split()[2] for path in wd.glob("fimo-*.log")
                   for line in path.read_text().splitlines() if line.startswith("Using motif ")]
            assert len(ids) == len(set(ids)) == 5266
        else:
            assert "Prepared 2633 motifs" in log
    hits = sum(int(subprocess.check_output(["wc", "-l", path]).split()[0])
               for path in files) - headers
    if mode in BACKENDS:
        assert hits == n
    elif mode in ("lightmotif", "moods"):
        assert f"Matches {hits}\n" in log
    assert hits > 0
    stats.update(matches=hits, size=sum(path.stat().st_size for path in files))
    return files


def run(fasta, mode, count, discard, height):
    kind = ("count" if count else "gff") if mode in BACKENDS else "hits"
    suffix = f"-h{height}" if height else ""
    wd = Path("runs") / f"{fasta.stem}-{mode}-{kind}{suffix}"
    wd.mkdir(parents=True)
    if height:
        (wd / "settings.cfg").write_text(f"MATRIX_S_H_CPU {height}\n")
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", MKL_THREADING_LAYER="GNU")
    if mode in BACKENDS:
        env["BLAMM_CUDA_BACKEND"] = mode
    args = command(mode, fasta, count)
    print(time.asctime(), wd, flush=True)
    multiple = mode in ("lightmotif", "moods", "fimo")
    peak = 0
    with (wd / "log").open("w") as log:
        proc = subprocess.Popen(["/usr/bin/time", "-o", "usage", "-f", "%e %M %U %S", *args],
                                cwd=wd, stdout=log, stderr=subprocess.STDOUT, env=env)
        if multiple:
            while proc.poll() is None:
                peak = max(peak, tree_pss(proc.pid))
                time.sleep(1)
        if proc.wait():
            raise RuntimeError(f"Scan failed, see {wd}/log")
    wall, rss, user, system = (wd / "usage").read_text().split()
    stats = dict(ref=fasta.stem, mode=mode, kind=kind, wall=float(wall),
                 user=float(user), sys=float(system))
    if height:
        stats["height"] = height
    if multiple:
        stats["pss_kib"] = peak
    else:
        stats["rss_kib"] = int(rss)
    files = validate(wd, mode, count, stats)
    print(time.asctime(), stats, flush=True)
    (wd / "stats.json").write_text(json.dumps(stats) + "\n")
    if discard:
        for path in files:
            path.unlink()
    os.sync()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fasta", type=Path)
    parser.add_argument("tools", nargs="+", choices=TOOLS)
    parser.add_argument("--count", action="store_true")
    parser.add_argument("--height", type=int, help="Override the CPU matrix height")
    parser.add_argument("--discard-hits", action="store_true",
                        help="Remove this run's per-hit output after counting rows")
    args = parser.parse_args()
    if args.height is not None and (args.tools != ["cpu"] or args.height <= 0):
        parser.error("--height requires a positive value and a CPU-only run")
    for tool in args.tools:
        run(args.fasta.absolute(), tool, args.count, args.discard_hits, args.height)
