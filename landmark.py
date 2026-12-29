"""Secondary landmark estimate from the paired post-treatment assessment."""
import pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

YEAR = 365.25


def classify(g, day=42):
    a = g.loc[g.time > day].copy()
    a["time"] -= day
    a["started"] = a.delay.le(day)
    return a


def report(g, out):
    g.groupby("path").agg(n=("event", "size"), events=("event", "sum"),
                          favorable=("fav", "sum")).to_csv(out / "pathways.csv")
    a = classify(g)
    yes, no = a[a.started], a[~a.started]
    if yes.empty or no.empty:
        raise ValueError("Day-42 comparison needs both groups")
    p = logrank_test(yes.time, no.time, yes.event, no.event).p_value
    fig, ax = plt.subplots(figsize=(7.2, 5))
    rows = []
    for j, (x, label, color) in enumerate([
        (yes, "ICI initiated by landmark", "#2166AC"),
        (no, "No ICI initiated by landmark", "#C94440"),
    ]):
        km = KaplanMeierFitter().fit(x.time / YEAR, x.event, label=label)
        km.plot_survival_function(ax=ax, color=color, ci_alpha=0.13, show_censors=True)
        ax.text(-0.03, -0.22 - j * 0.07, label, ha="right", color=color,
                transform=ax.transAxes, fontsize=8)
        for year in range(5):
            n = int((x.time >= year * YEAR).sum())
            ax.text(year, -0.22 - j * 0.07, str(n), ha="center",
                    transform=ax.get_xaxis_transform(), fontsize=8)
            if year in (2, 3):
                values = [km.predict(year), *km.confidence_interval_.loc[:year].iloc[-1]]
                rows.append([label, len(x), x.event.sum(), year, n,
                             *(values if n else [None]*3), p])
    ax.set(xlim=(0, 4), ylim=(0, 1.02), xticks=range(5),
           xlabel="Time (years)", ylabel="Progression-free survival",
           title="Day-42 landmark after post-treatment assessment")
    ax.text(0.04, 0.09, f"Log-rank P = {p:.3g}", transform=ax.transAxes)
    ax.text(-0.03, -0.15, "Number at risk", ha="right", transform=ax.transAxes)
    ax.legend(fontsize=8)
    fig.savefig(out / "landmark42.pdf", bbox_inches="tight")
    plt.close(fig)
    pd.DataFrame(rows, columns="group n events year at_risk PFS lower95 upper95 logrank_p".split()).to_csv(
        out / "landmark42.csv", index=False)
