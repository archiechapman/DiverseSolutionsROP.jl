#!/usr/bin/env python3
"""Fig. 1 rebuilt: exact menu-size staircase for the DC ROP, eps = 0, K = 30.

The published figure sampled d at multiples of 10/20 and capped the menu at
K = 8, so both its plateau height and its step *locations* were artefacts. This
plots the measured staircase instead.

n(d) can only change at integer d -- the deflation cut's left-hand side is a sum
of binaries and their complements, hence integer-valued, so `>= 53.5` and
`>= 54` cut off exactly the same solutions. stepsearch.py exploits that to
bisect out every breakpoint exactly; each is witnessed by two runs one unit
apart.

Only the frontier is drawn: the first d attaining each distinct count, i.e. the
staircase corners. Redundant interior points (d = 58 repeating n = 15, or
d = 90..94 repeating n = 2) carry no information once the function is known to
be a step function, and are omitted.

Reads ../results; writes the PDF and PNG beside this script.
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = Path(__file__).parent
R = OUT.parent / "results"
K_NEW = 30
XLO, XHI = 48, 100

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.linewidth": 0.6, "lines.linewidth": 1.0, "grid.linewidth": 0.4,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
})


def read_runs():
    rows = []
    for p in sorted(R.glob("ksweep118_d*_summary.csv")):
        with open(p) as fh:
            rec = next(csv.DictReader(fh))
        rows.append((int(float(rec["d"])), int(rec["n"]), rec["status"].strip()))
    return sorted(rows)


runs = read_runs()

# ── frontier: first d attaining each distinct count ──────────────────────────
# Censored runs (status != exhausted) report n as a lower bound, not a count, so
# they cannot sit on the frontier. They are represented by their *tightest*
# bound -- the largest censored d -- since that is the most informative one.
exhausted = [(d, n) for d, n, s in runs if s == "exhausted"]
cens = [(d, n) for d, n, s in runs if s != "exhausted"]

frontier, seen = [], set()
for d, n in exhausted:
    if n not in seen:
        seen.add(n)
        frontier.append((d, n))

cens_pt = max(cens)[0] if cens else None      # d = 52
cens_n = max(cens)[1] if cens else None

print(f"{len(runs)} runs; {len(frontier)} frontier points")
for d, n in frontier:
    print(f"   d={d:3d}  n={n:2d}")

fig, ax = plt.subplots(figsize=(6.4, 3.8))

# K = 30 ceiling: retained because the censored point sits on it and it is what
# makes that point a bound rather than a count. (The K = 8 ceiling is gone with
# its trace.)
ax.axhline(K_NEW, color="0.6", ls=":", lw=0.9, zorder=1)
ax.text(XHI - 0.8, K_NEW + 0.7, "$K=30$ budget", ha="right", fontsize=7.5,
        color="0.45")

# Staircase through the frontier, extended left across the censored plateau.
sd = [XLO] + ([cens_pt] if cens_pt else []) + [d for d, _ in frontier]
sn = ([cens_n] if cens_n else [frontier[0][1]]) * (1 + (1 if cens_pt else 0)) \
     + [n for _, n in frontier]
ax.step(sd, sn, where="post", color="C0", lw=1.2, zorder=3)

ax.plot([d for d, _ in frontier], [n for _, n in frontier], "s",
        ms=4.6, color="C0", mec="k", mew=0.5, zorder=5)
if cens_pt:
    ax.plot([cens_pt], [cens_n], "^", ms=6.5, mfc="white", mec="C0", mew=1.1,
            zorder=5)

# ── labels: the breakpoint locations, which are the finding ──────────────────
# Alternating vertical offsets: the frontier is dense (12 corners in d=53..68)
# and same-side labels would overlap.
for i, (d, n) in enumerate(frontier):
    off = (3.8, 3.8) if i % 2 == 0 else (-11.5, -9.0)
    ax.annotate(f"{d}", xy=(d, n), xytext=off,
                textcoords="offset points", fontsize=6.5, color="C0")
if cens_pt:
    ax.annotate(f"$\\geq{cens_n}$ for $d\\leq{cens_pt}$", xy=(cens_pt, cens_n),
                xytext=(4, 6), textcoords="offset points", fontsize=7,
                color="0.35", ha="left")

ax.set_xlabel("Required separation $d$ (component-periods)")
ax.set_ylabel("Exactly-optimal schedules")
ax.set_xlim(XLO, XHI)
ax.set_ylim(0, 33)
ax.set_xticks([50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100])
ax.grid(alpha=0.3, ls=":")

ax.legend(handles=[
    Line2D([], [], color="C0", marker="s", ls="-", ms=4.6, mec="k", mew=0.5,
           label="Search exhausted — exact count, certified"),
    Line2D([], [], color="C0", marker="^", ls="none", ms=6.5, mfc="white",
           mew=1.1, label=f"Budget-censored — lower bound only"),
], loc="right", frameon=False, handletextpad=0.5, labelspacing=0.4)

pdf = OUT / "fig1_dsweep_K30.pdf"
fig.savefig(pdf)
fig.savefig(OUT / "fig1_dsweep_K30.png", dpi=200)
plt.close(fig)
print("wrote", pdf)
