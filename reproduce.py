"""Run the trajectory analysis and check the regenerated aggregate tables."""
import argparse
import csv
import math
import shutil
import tempfile
from itertools import zip_longest
from pathlib import Path

from core.analyze import analyze

ROOT = Path(__file__).resolve().parent
FILES = ("entry_counts", "entry_order", "event_timing", "extra_delay",
         "sensitivity", "summaries", "table_vi")


def same(a, b):
    if a == b:
        return True
    if "." not in a or "." not in b:
        return False
    try:
        return math.isclose(float(a), float(b), rel_tol=0, abs_tol=1e-9)
    except ValueError:
        return False


def verify(actual, expected):
    """Compare every field and report the first difference."""
    total = 0
    for stem in FILES:
        name = stem + ".csv"
        with (actual / name).open(encoding="utf-8", newline="") as run, \
             (expected / name).open(encoding="utf-8", newline="") as ref:
            for i, (a, b) in enumerate(zip_longest(csv.reader(run), csv.reader(ref)), 1):
                if a is None or b is None or len(a) != len(b):
                    raise ValueError(f"{name} row {i}: row or column count differs")
                for j, (x, y) in enumerate(zip(a, b), 1):
                    if not same(x, y):
                        raise ValueError(f"{name} row {i}, column {j}: got {x}, expected {y}")
                total += i > 1
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true",
                        help="Validate in a temporary directory and discard the computed tables.")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        results = Path(tmp)
        analyze(ROOT / "data/trajectories.csv", results)
        n = verify(results, ROOT / "expected")
        print(f"Verified {n} rows across {len(FILES)} aggregate tables.")
        print("Rule    Events   Confirmed before entry   Confirmed at/after entry")
        with (results / "entry_order.csv").open(encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f):
                print("{rule:<6} {events:>6} {confirm_pre:>24} {confirm_post:>26}".format(**row))
        if not args.check_only:
            out = ROOT / "results/core"
            out.mkdir(exist_ok=True, parents=True)
            for stem in FILES:
                name = stem + ".csv"
                shutil.copyfile(results / name, out / name)
            print("Saved verified tables in results/core/.")


if __name__ == "__main__":
    main()
