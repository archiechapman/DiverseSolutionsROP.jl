#!/usr/bin/env python3
"""Fig. 2: the certified menu at d = 60, eps = 0, under DC and SOC redispatch.

Replaces the two-panel d = 10 figure. Both evaluations are drawn on ONE set of
axes, which is what makes the point visible: the DC trace runs through the
optimistic SOC cluster and never separates, while SOC splits the same twelve
schedules into two behaviours.

All twelve schedules are exactly optimal (quality spread 0.0000%), so the DC
objective -- and hence DC served load -- is identical across them by
construction. That is the structural reason a DC evaluation of DC-generated
schedules is information-free, and it holds only while the quality band is
slack; at eps = 1% the DC traces separate too.

Clusters are read from the schedules, not hardcoded: the separating decision is
whether branch 33 (bus 25-27, the corridor feeding bus 27 and thence bus 28)
takes the period-1 crew slot, or whether branch 41 (bus 23-32) takes it instead.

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
TAG = "case118_d60e0"
NPLAN = 12
SEP_BRANCH = "33"          # the component that takes (or yields) the period-1 slot
NPERIOD_SHOWN = 4

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7.5,
    "axes.linewidth": 0.6, "lines.linewidth": 1.1, "grid.linewidth": 0.4,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
})


def curves(name):
    with open(R / name) as fh:
        return [[float(x) for x in row] for row in csv.reader(fh)]


def branch33_period(plan):
    with open(R / f"schedule_{TAG}_plan{plan}.csv") as fh:
        for r in csv.DictReader(fh):
            if r["component"] == "z_branch" and r["id"] == SEP_BRANCH:
                return int(r["period"])
    return None


soc = curves(f"restoration_curves_{TAG}.csv")
dc = curves(f"restoration_curves_{TAG}_dcp.csv")
per = list(range(len(soc)))

early = [i for i in range(NPLAN) if branch33_period(i + 1) == 1]   # br33 gets p1
late = [i for i in range(NPLAN) if i not in early]

full = max(max(r) for r in soc)
ens = lambda col, tbl: sum(full - r[col] for r in tbl)
print(f"branch {SEP_BRANCH} in period 1: plans {[i+1 for i in early]}  "
      f"ENS {ens(early[0], soc):.4f}")
print(f"branch {SEP_BRANCH} deferred   : plans {[i+1 for i in late]}  "
      f"ENS {ens(late[0], soc):.4f}")
print(f"DC ENS (all plans): {ens(0, dc):.4f}")

fig, ax = plt.subplots(figsize=(3.5, 2.6))

# DC first, underneath: one visible trace, because all twelve coincide exactly.
for i in range(NPLAN):
    ax.plot(per, [r[i] for r in dc], color="0.35", ls=(0, (3.5, 2.5)), lw=1.3,
            zorder=5)

for i in late:
    ax.plot(per, [r[i] for r in soc], color="C3", ls="-", lw=1.0, alpha=0.9,
            zorder=3)
for i in early:
    ax.plot(per, [r[i] for r in soc], color="C0", ls="-", lw=1.0, alpha=0.9,
            zorder=3)

ax.annotate("", xy=(1, 38.9693), xytext=(1, 38.8635),
            arrowprops=dict(arrowstyle="<->", lw=0.7, color="k"))
# Plain "%" -- matplotlib renders mathtext, not LaTeX, so a backslash-escaped
# percent would be drawn literally.
ax.text(1.1, 38.30, "2.6% ENS,\n0.0% cost", fontsize=6.8)

ax.set_xlabel("Repair period")
ax.set_ylabel("Load served (p.u.)")
ax.set_xlim(0, NPERIOD_SHOWN)
ax.set_ylim(37.5, 43.0)
ax.set_xticks(range(NPERIOD_SHOWN + 1))
ax.grid(alpha=0.3, ls=":")

ax.legend(handles=[
    Line2D([], [], color="0.45", ls=(0, (4, 2)), lw=1.0,
           label="DC redispatch (all 12 coincide)"),
    Line2D([], [], color="C0", lw=1.0, label="SOC, branch 33 at $p_1$"),
    Line2D([], [], color="C3", lw=1.0, label="SOC, branch 41 at $p_1$"),
], loc="upper left", frameon=False, handlelength=1.8, handletextpad=0.5,
   labelspacing=0.3)

pdf = OUT / "fig2_curves_d60e0.pdf"
fig.savefig(pdf)
fig.savefig(OUT / "fig2_curves_d60e0.png", dpi=200)
plt.close(fig)
print("wrote", pdf)
