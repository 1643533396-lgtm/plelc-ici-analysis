"""Run from a local numeric analysis file. Only aggregate tables are written."""

import argparse
from pathlib import Path
import platform
import numpy as np
import pandas as pd
import scipy
import lifelines
from cohort import read
from models import Analysis
from prediction import validate


def main():
    p = argparse.ArgumentParser()
    p.add_argument("input", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--bootstrap", type=int, default=400)
    p.add_argument("--seed", type=int, default=20260101)
    args = p.parse_args()
    if args.bootstrap < 1:
        p.error("bootstrap must be positive")
    g = read(args.input)
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    versions = [
        platform.python_version(),
        np.__version__,
        pd.__version__,
        scipy.__version__,
        lifelines.__version__,
    ]
    (out / "versions.txt").write_text(
        "Python numpy pandas scipy lifelines\n"
        + " ".join(versions)
        + f"\nseed={args.seed} B={args.bootstrap}\n"
    )
    Analysis(g).run(out)
    from landmark import report
    report(g, out)
    validate(g, args.bootstrap, args.seed, out)
    from summaries import summarize

    summarize(g, out)
    print("Finished. Inspect diagnostics.csv before interpreting estimates.")


if __name__ == "__main__":
    main()
