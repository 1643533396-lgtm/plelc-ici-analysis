"""Summaries of separately adjudicated treatment records, not free-text extraction."""

import sys
from pathlib import Path
import pandas as pd


def tabulate(courses, post, out):
    a = pd.read_csv(courses)
    b = pd.read_csv(post)
    rows = []
    for g, fields in [
        (
            a,
            dict(
                agent=11, stop=9, irae=4, dermatitis=2, thyroid=2, hepatitis=2, lung=2, colitis=2, severe_dermatitis=2, severe_thyroid=2, severe_hepatitis=2, severe_lung=2, severe_colitis=2
            ),
        ),
        (b, dict(status=3, chemotherapy=2, immunotherapy=2, radiotherapy=2, surgery=2)),
    ]:
        if set(g) != set(fields) | ({"days"} if g is a else set()) or g.empty:
            raise ValueError("See DATA.md for allowed fields")
        for k, n in fields.items():
            if not g[k].isin(range(n)).all():
                raise ValueError(k)
            for v in range(n):
                rows.append([k, str(v), int((g[k] == v).sum()), len(g)])
    if b.loc[b.status != 2, list(b.columns.difference(["status"]))].to_numpy().any():
        raise ValueError(
            "Unresolved or untreated records cannot have confirmed treatment flags"
        )
    if (
        a.loc[a.irae < 2, ["dermatitis", "thyroid", "hepatitis", "lung", "colitis"]]
        .to_numpy()
        .any()
    ):
        raise ValueError("Check immune attribution")
    for organ in ("dermatitis", "thyroid", "hepatitis", "lung", "colitis"):
        flag = a["severe_" + organ].eq(1)
        if (flag & (a[organ].eq(0) | a.irae.ne(3))).any():
            raise ValueError("Inconsistent high-grade event: " + organ)
    if ((a.days < 0) | (a.days.notna() & (a.days % 1 != 0))).any():
        raise ValueError("Invalid dose interval")
    rows.extend(
        [
            ["stop", "ended", a.stop.between(2, 7).sum(), len(a)],
            ["stop", "ended_or_interrupted", a.stop.ge(2).sum(), len(a)],
            ["stop", "ae_including_interruption", a.stop.isin([2, 8]).sum(), len(a)],
            ["stop", "ended_unknown_reason", a.stop.eq(6).sum(), len(a)],
            ["irae", "documented", a.irae.ge(2).sum(), len(a)],
        ]
    )
    result = pd.DataFrame(rows, columns=["field", "code", "count", "denominator"])
    result["percent"] = 100 * result["count"] / result.denominator
    out.mkdir(parents=True, exist_ok=False)
    result.to_csv(out / "treatment.csv", index=False)
    (a.days + 1).rename("inclusive_days").describe().to_csv(out / "duration_days.csv")


if __name__ == "__main__":
    tabulate(*map(Path, sys.argv[1:]))
