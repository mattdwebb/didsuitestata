"""Compare a newly executed official R CDH oracle with licensed Stata evidence."""
import argparse
import csv
import math
from pathlib import Path

from upstream_compatibility import key, verify, write_json


def compare_live(root, evidence, official, output):
    # The saved Stata estimates must still correspond to the current source.
    verify(root, evidence)
    output.mkdir(parents=True, exist_ok=True)
    with (evidence / "actual.csv").open(newline="") as stream:
        stata = {key(row): float(row["actual"]) for row in csv.DictReader(stream)
                 if row["family"] == "cdh"}
    values, groups, seen = {}, {}, set()
    with official.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 162 or any(row["status"] != "PASS" for row in rows):
        raise ValueError("Official oracle is incomplete or contains failed estimates")
    for row in rows:
        group = (row["design"], int(row["adjusted"]), int(row["effects"]))
        deletion = int(row["deletion"])
        observation = (*group, deletion)
        if observation in seen:
            raise ValueError(f"Duplicate official observation: {observation}")
        seen.add(observation)
        for metric in ("estimate", "native_se"):
            values[("cdh", *group, deletion, metric)] = float(row[metric])
        if deletion:
            groups.setdefault(group, []).append(float(row["estimate"]))
    for group, deleted in groups.items():
        if len(deleted) != 8:
            raise ValueError(f"Incomplete deletion vector: {group}")
        mean = sum(deleted) / 8
        values[("cdh", *group, 0, "jackknife_se")] = math.sqrt(
            7 / 8 * sum((value - mean) ** 2 for value in deleted))
    if values.keys() != stata.keys():
        raise ValueError("Official and Stata numerical comparison keys differ")
    diff = []
    for case in sorted(stata):
        gap = abs(stata[case] - values[case])
        diff.append(dict(zip(("family", "design", "adjusted", "effects", "deletion", "metric"), case),
                         stata=stata[case], official=values[case], absolute_gap=gap,
                         tolerance=1e-8, status="PASS" if math.isfinite(gap) and gap <= 1e-8 else "MISMATCH"))
    with (output / "numerical-diff.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(diff[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(diff)
    failures = sum(row["status"] != "PASS" for row in diff)
    result = {"values": len(diff), "failures": failures,
              "maximum_absolute_gap": max(row["absolute_gap"] for row in diff),
              "status": "MISMATCH" if failures else "PASS",
              "stata_execution": "source-bound retained licensed run",
              "official_execution": "fresh official R CDH; exact revision recorded by workflow",
              "live_stata_in_this_check": False}
    write_json(output / "numerical-status.json", result)
    if failures:
        raise ValueError(f"{failures} numerical differences; inspect {output / 'numerical-diff.csv'}")
    print(f"PASS: {len(diff)} latest official R / licensed Stata numerical comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("official", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    compare_live(args.repo, args.repo / "validation/upstream", args.official, args.output)
