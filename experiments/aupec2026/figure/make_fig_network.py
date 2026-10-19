#!/usr/bin/env python3
"""Compact line diagram of the IEEE 118-bus case, annotated with the damage scenario.

Sized for an IEEE conference SINGLE COLUMN (3.5 in). Set PRESET = "wide" for a
6.6 in screen-reading version.

LAYOUT. PGLib ships no bus coordinates, so this is a schematic: topology is
exact, positions carry no meaning. A plain Kamada-Kawai embedding packs the
damaged sector too tightly to read, so it is used only as a starting point --
the Area 1 nodes are then pushed radially out from their own centroid, which
opens up the region under discussion without rearranging the rest. The graph is simple, so parallel circuits between
the same bus pair draw as one line.

Damage is read from the run artefacts rather than re-derived, so the figure
cannot drift from the experiments it illustrates.

Reads ../pglib_opf_case118_ieee.m and ../results; writes beside this script.
"""
import csv
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
from matplotlib.lines import Line2D

OUT = Path(__file__).parent
CASE = OUT.parent / "pglib_opf_case118_ieee.m"
TAU = OUT.parent / "results" / "ksweep118_d60_tau.csv"

AREA1 = set(range(1, 24)) | set(range(25, 33)) | {113, 114, 115, 117}
# Labels carry a type prefix -- b(us), g(enerator), l(ine) -- because bus 33 and
# line 33 are different components and the bare number is ambiguous.
#
# Per-node offsets: buses 23, 25 and 32 sit within a few points of each other
# after the Area 1 expansion, so a uniform offset puts each label on top of a
# neighbour's ring.
# Keep every offset small (<= 9 pt). Larger ones drift a label closer to a
# neighbouring ring than to its own node, which reads as a mislabel: b25 at
# -15 pt landed beside bus 23.
CORRIDOR = {23: (0, -8.5), 25: (0, -9), 27: (4, 4),
            28: (4, 4), 32: (2, 5)}

# Line labels get a leader rule back to the edge. Placement alone is not enough
# here: line 41 runs 23-32 straight past bus 25, so any label near that edge sits
# equally close to a bus label and reads as ambiguous. t is the fraction along
# the edge from the first bus; the leader removes the ambiguity outright.
LINE_LABELS = {33: (0.62, (10, -13)), 41: (0.78, (-9, 13))}
EXPAND = 1.55          # radial spread of the Area 1 sector; 1.0 = untouched

BLUE, RED, PALE = "C0", "C3", "#cfe0f3"

PRESET = "column"
P = {
    "column": dict(figsize=(3.5, 3.5), n_bus=4, n_a1=9, n_gen=13, n_dmggen=17,
                   n_corr=26, w_ok=0.3, w_bad=0.95, lw_thin=0.3, lw_a1=0.45,
                   lw_gen=0.5, lw_dmg=0.75, lw_corr=0.75, fs_bus=5.4, fs_br=5.2,
                   fs_leg=5.2, base=6, ms_leg=3.2),
    "wide":   dict(figsize=(6.6, 6.2), n_bus=18, n_a1=34, n_gen=50, n_dmggen=62,
                   n_corr=95, w_ok=0.7, w_bad=1.9, lw_thin=0.5, lw_a1=0.8,
                   lw_gen=0.9, lw_dmg=1.4, lw_corr=1.2, fs_bus=7.5, fs_br=7.0,
                   fs_leg=7.0, base=8, ms_leg=5.0),
}[PRESET]

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": P["base"], "legend.fontsize": P["fs_leg"],
    "mathtext.fontset": "stix",
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})


def block(name):
    m = re.search(rf"mpc\.{name}\s*=\s*\[(.*?)\n\s*\];", CASE.read_text(), re.S)
    rows = []
    for line in m.group(1).splitlines():
        line = line.split("%")[0].strip().rstrip(";").strip()
        if line:
            rows.append([float(x) for x in line.split()])
    return rows


def damaged():
    with open(TAU) as fh:
        header = next(csv.reader(fh))[1:]
    return ({int(h.split("_")[-1]) for h in header if h.startswith("z_branch")},
            {int(h.split("_")[-1]) for h in header if h.startswith("z_gen")})


buses, branches, gens = block("bus"), block("branch"), block("gen")
dmg_br, dmg_gen = damaged()

bus_ids = [int(b[0]) for b in buses]
gen_buses = {int(g[0]) for g in gens}
dmg_gen_buses = {int(gens[i - 1][0]) for i in dmg_gen}

G = nx.Graph()
G.add_nodes_from(bus_ids)
for k, br in enumerate(branches, start=1):
    G.add_edge(int(br[0]), int(br[1]), idx=k)

# Open up the damaged sector by pushing Area 1 radially out from its own
# centroid. A spring relaxation with the rest pinned was tried first and is
# wrong for this: it has no target scale, so Area 1 expanded about fourfold and
# squashed the untouched two-thirds into an unreadable blob. A fixed factor
# separates the crowded nodes by a known amount and leaves relative structure
# untouched.
pos = nx.kamada_kawai_layout(G)
a1 = [n for n in G if n in AREA1]
cx = sum(pos[n][0] for n in a1) / len(a1)
cy = sum(pos[n][1] for n in a1) / len(a1)
for n in a1:
    pos[n] = (cx + EXPAND * (pos[n][0] - cx), cy + EXPAND * (pos[n][1] - cy))

# Two outside-Area-1 generator buses land on top of bus 23 after the expansion:
# 72 sits 0.048 away, effectively on its ring, and 73 sits directly beneath it
# where the b23 label goes. Nudged apart by hand. Legitimate because the layout
# is schematic -- positions carry no meaning, only the edges do -- but it is a
# hand edit, so it is listed explicitly rather than hidden in a layout parameter.
NUDGE = {72: (-0.05, 0.05), 73: (0.06, -0.06)}
for n, (dx, dy) in NUDGE.items():
    pos[n] = (pos[n][0] + dx, pos[n][1] + dy)

fig, ax = plt.subplots(figsize=P["figsize"])

healthy = [(u, v) for u, v, d in G.edges(data=True) if d["idx"] not in dmg_br]
broken = [(u, v) for u, v, d in G.edges(data=True) if d["idx"] in dmg_br]
nx.draw_networkx_edges(G, pos, edgelist=healthy, edge_color="0.78",
                       width=P["w_ok"], ax=ax)
nx.draw_networkx_edges(G, pos, edgelist=broken, edge_color=RED,
                       width=P["w_bad"], ax=ax)

# Six node classes: bus / generator, each intact-outside, Area 1, or damaged.
out_bus = [n for n in G if n not in AREA1 and n not in gen_buses]
out_gen = [n for n in G if n not in AREA1 and n in gen_buses]
a1_bus = [n for n in G if n in AREA1 and n not in gen_buses]
a1_gen = [n for n in G if n in AREA1 and n in gen_buses and n not in dmg_gen_buses]

nx.draw_networkx_nodes(G, pos, nodelist=out_bus, node_size=P["n_bus"],
                       node_color="white", edgecolors="0.6",
                       linewidths=P["lw_thin"], ax=ax)
nx.draw_networkx_nodes(G, pos, nodelist=out_gen, node_size=P["n_gen"],
                       node_color="white", edgecolors="0.6",
                       linewidths=P["lw_thin"], node_shape="s", ax=ax)
nx.draw_networkx_nodes(G, pos, nodelist=a1_bus, node_size=P["n_a1"],
                       node_color=PALE, edgecolors=BLUE,
                       linewidths=P["lw_a1"], ax=ax)
nx.draw_networkx_nodes(G, pos, nodelist=a1_gen, node_size=P["n_gen"],
                       node_color=PALE, edgecolors=BLUE,
                       linewidths=P["lw_gen"], node_shape="s", ax=ax)
nx.draw_networkx_nodes(G, pos, nodelist=sorted(dmg_gen_buses),
                       node_size=P["n_dmggen"], node_color="white",
                       edgecolors=RED, linewidths=P["lw_dmg"],
                       node_shape="s", ax=ax)
nx.draw_networkx_nodes(G, pos, nodelist=list(CORRIDOR), node_size=P["n_corr"],
                       node_color="none", edgecolors="k",
                       linewidths=P["lw_corr"], ax=ax)

for n, off in CORRIDOR.items():
    ax.annotate(f"$b${n}", xy=pos[n], xytext=off, textcoords="offset points",
                fontsize=P["fs_bus"], fontweight="bold", zorder=6, ha="center",
                bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.08))

for idx, (t, off) in LINE_LABELS.items():
    u, v = int(branches[idx - 1][0]), int(branches[idx - 1][1])
    ax.annotate(f"$l${idx}",
                xy=(pos[u][0] + t * (pos[v][0] - pos[u][0]),
                    pos[u][1] + t * (pos[v][1] - pos[u][1])),
                xytext=off, textcoords="offset points", ha="center",
                fontsize=P["fs_br"], color=RED, fontweight="bold", zorder=7,
                bbox=dict(fc="white", ec="none", alpha=0.9, pad=0.08),
                arrowprops=dict(arrowstyle="-", lw=0.45, color=RED,
                                shrinkA=1.0, shrinkB=0.5))

m = P["ms_leg"]
handles = [
    Line2D([], [], marker="o", ls="none", mfc="white", mec="0.6", mew=0.6,
           ms=m * 0.8, label="Bus"),
    Line2D([], [], marker="s", ls="none", mfc="white", mec="0.6", mew=0.6,
           ms=m, label="Generator"),
    Line2D([], [], marker="o", ls="none", mfc=PALE, mec=BLUE, mew=0.8,
           ms=m * 0.9, label="Bus, Area 1"),
    Line2D([], [], marker="s", ls="none", mfc=PALE, mec=BLUE, mew=0.8,
           ms=m, label="Generator, Area 1"),
    Line2D([], [], marker="s", ls="none", mfc="white", mec=RED, mew=1.0,
           ms=m * 1.1, label=f"Generator, damaged ({len(dmg_gen)})"),
    Line2D([], [], marker="o", ls="none", mfc="none", mec="k", mew=0.9,
           ms=m * 1.3, label="Bus, corridor"),
    Line2D([], [], color="0.78", lw=0.9, label="Line"),
    Line2D([], [], color=RED, lw=1.5, label=f"Line, damaged ({len(dmg_br)})"),
]
ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.01),
          ncol=2, frameon=False, handletextpad=0.5, labelspacing=0.35,
          columnspacing=1.2, borderpad=0.1, handlelength=1.5)

ax.set_axis_off()
ax.margins(0.04)
stem = "fig_case118_network"
fig.savefig(OUT / f"{stem}.pdf")
fig.savefig(OUT / f"{stem}.png", dpi=400)
plt.close(fig)
print(f"[{PRESET}] {len(bus_ids)} buses, {len(branches)} branches, "
      f"{len(dmg_br)} damaged, {len(dmg_gen)} damaged gens; "
      f"Area 1 expanded x{EXPAND}")
print("wrote", OUT / f"{stem}.pdf")
