#!/usr/bin/env python3
"""Fig. 3: load 23 at bus 28, the customer the certified menu is a choice about.

Rebuilt for the d = 60, eps = 0 menu (12 schedules, all exactly optimal,
certified complete), replacing the d = 10 version.

All twelve schedules fall into two profiles for this load, and which one obtains
is decided by a single repair: whether branch 33 (bus 25--27) takes the period-1
crew slot, or branch 41 (bus 23--32) takes it instead. Clusters are read from the
schedules rather than hardcoded, so the figure cannot disagree with the data.

Reads ../results; writes the PDF and PNG beside this script.
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).parent
R = OUT.parent / "results"
TAG = "case118_d60e0"
NPLAN = 12
LOAD = "23"
SEP_BRANCH = "33"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.8,
    "axes.linewidth": 0.6, "lines.linewidth": 1.1, "grid.linewidth": 0.4,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})


def branch_period(plan, bid):
    with open(R / f"schedule_{TAG}_plan{plan}.csv") as fh:
        for r in csv.DictReader(fh):
            if r["component"] == "z_branch" and r["id"] == bid:
                return int(r["period"])
    return None


def load_profile(plan):
    with open(R / f"perload_{TAG}_plan{plan}.csv") as fh:
        for r in csv.DictReader(fh):
            if r["load_id"] == LOAD:
                return [float(v) for k, v in r.items() if k.startswith("p")]
    return None


early = [i for i in range(1, NPLAN + 1) if branch_period(i, SEP_BRANCH) == 1]
late = [i for i in range(1, NPLAN + 1) if i not in early]

prof_early = load_profile(early[0])
prof_late = load_profile(late[0])

# The clusters must be internally identical for a two-curve figure to be honest.
for grp, ref in ((early, prof_early), (late, prof_late)):
    for pl in grp:
        assert load_profile(pl) == ref, f"plan {pl} differs within its cluster"

per = list(range(len(prof_early)))
full = max(prof_early)
held = prof_late[1]
print(f"branch {SEP_BRANCH} at p1: plans {early}")
print(f"branch 41 at p1        : plans {late}")
print(f"full = {full} p.u.; held at {held} = {100*held/full:.0f}%")

fig, ax = plt.subplots(figsize=(3.5, 2.5))

# Under step="post" the value at index i governs the interval [i, i+1), so a mask
# that is True only where the curves differ closes the polygon one point early
# and shades [1,2) instead of [1,3). Extend each True run by one index; the extra
# index has equal values, so it adds no spurious area.
raw = [a > b for a, b in zip(prof_early, prof_late)]
gap = [raw[i] or (i > 0 and raw[i - 1]) for i in range(len(raw))]
ax.fill_between(per, prof_late, prof_early, where=gap,
                step="post", color="C3", alpha=0.16, zorder=1)
ax.step(per, prof_early, where="post", color="C0", zorder=3,
        label=f"branch 33 at $p_1$ ({len(early)} plans)")
ax.step(per, prof_late, where="post", color="C3", ls="--", zorder=3,
        label=f"branch 41 at $p_1$ ({len(late)} plans)")

ax.text(1.15, 0.108, f"two extra periods\nat {100*held/full:.0f}% supply",
        fontsize=6.5, style="italic", color="C3")

ax.set_xlabel("Repair period")
ax.set_ylabel("Load 23 at bus 28 served (p.u.)")
ax.set_xlim(0, 5)
ax.set_ylim(-0.008, 0.20)
ax.grid(alpha=0.3, ls=":")
ax.legend(loc="lower right", frameon=False, handlelength=1.7,
          handletextpad=0.45, labelspacing=0.3)

pdf = OUT / "fig3_load23_d60e0.pdf"
fig.savefig(pdf)
fig.savefig(OUT / "fig3_load23_d60e0.png", dpi=300)
plt.close(fig)
print("wrote", pdf)
