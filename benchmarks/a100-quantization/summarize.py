"""Validate the A100 replay against the archived worker and H100 results."""

import csv
import hashlib
from pathlib import Path
import re


def table(filename):
    with open(filename) as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def summarize(path, references, candidate_totals):
    ref, trial, rep = path.name.split("-")
    log = (path / "log").read_text()
    usage = (path / "usage").read_text().split()
    counts = re.findall(r"CANDIDATES (\d+)", log)
    if (len(usage) != 4 or len(counts) != 3 or "GPU 0: fused FP16" not in log
            or "Using 3 scan worker" not in log):
        raise ValueError(f"{path}: unexpected timing or GPU worker log")

    matches = int(re.search(r"Counted (\d+) matches", log)[1])
    candidates = sum(map(int, counts))
    if (ref, trial) in candidate_totals and candidates != candidate_totals[ref, trial]:
        raise ValueError(f"{path}: candidate total differs from H100")

    expected = references[ref]
    if matches != int(expected["matches"]):
        raise ValueError(f"{path}: incorrect match total")
    hashes = []
    for name, field in [("PWMthresholds.txt", "thresholds_sha256"), ("hits.tsv", "counts_sha256")]:
        digest = hashlib.sha256((path / name).read_bytes()).hexdigest()
        if digest != expected[field]:
            raise ValueError(f"{path / name}: incorrect SHA-256 digest")
        hashes.append(digest)

    extra = round(100 * (candidates / matches - 1), 3)
    return [ref, trial, rep, *usage, matches, candidates, extra, *hashes]


def main():
    references = {
        row["reference"]: row for row in table("reference.tsv")
        if row["gpu"] == "H100" and row["code"] == "branch" and row["backend"] == "fp16"
        and row["workers"] == "3" and row["fast_count"] == "1"
    }
    candidate_totals = {
        (row["reference"], row["trial"]): int(row["candidates"])
        for row in table("hopper.tsv") if row["candidates"] != "-"
    }
    rows = []
    for ref in ("chr1", "hg38"):
        for trial in ("fp16", "half", "sm80", "u8"):
            for rep in (1, 2):
                if (ref, trial, rep) == ("hg38", "u8", 2):
                    continue
                path = Path("runs") / f"{ref}-{trial}-{rep}"
                if not (path / "validated").is_file():
                    raise ValueError(f"{path}: missing validated trial")
                rows.append(summarize(path, references, candidate_totals))

    with open("results.tsv", "w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow("reference trial rep wall_s user_s sys_s rss_kib matches candidates "
                        "extra_pct thresholds_sha256 counts_sha256".split())
        writer.writerows(rows)
    print(f"Verified {len(rows)} runs")


if __name__ == "__main__":
    main()
