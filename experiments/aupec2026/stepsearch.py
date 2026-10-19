#!/usr/bin/env python3
"""Locate the exact d at which the certified menu size steps down.

The published Fig. 1 samples d at multiples of 10 and 20, so its staircase
treads are an artefact of the sampling grid, not measured breakpoints. This
finds the real ones.

WHY THE SEARCH IS FINITE.  The deflation cut is

    sum_{i: xk_i=0} x_i  +  sum_{i: xk_i=1} (1 - x_i)  >=  d

whose left-hand side is integer-valued at every integer-feasible x. So
`>= 53.5` and `>= 54` cut off exactly the same solutions: n(d) can only change
at integer d. The search space is the integers in [D_LO, D_HI], not the reals.

METHOD.  n(d) is (empirically) non-increasing in d. Given anchors lo < hi with
n(lo) > n(hi), a breakpoint lies in (lo, hi]; bisect until hi == lo + 1, which
pins it exactly. Intervals with n(lo) == n(hi) are declared flat and pruned --
this is where the monotonicity assumption does its work, and it is an
assumption: greedy deflation is not *proven* monotone, so a non-monotone
excursion strictly inside a flat interval would be missed. Every breakpoint the
search does report is exact, since it is witnessed by two runs one unit apart.

Bisection is depth-first per interval but breadth-first across them: each round
evaluates the midpoints of all live intervals at once, which is what keeps the
box busy.

CENSORING.  A run that stops on budget (status=budget) reports n = K_MAX as a
lower bound, not a count. Intervals with a censored endpoint are reported
separately: their step location is not established, and raising K is the only
fix.

Results are cached in results/ksweep118_d<d>_summary.csv, so re-running this
resumes rather than recomputing. Worker is ksweep118.jl (eps = 0, K = 30).

    python stepsearch.py
"""
import csv
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).parent
RES = HERE / "results"
K_MAX = 30
JOBS = 6

# Seed grid. The decade points give the upper range shape immediately and
# saturate the worker pool on round one; pure bisection would start with a
# single midpoint and leave five cores idle. 51..59 fill the gaps in the window
# already resolved to +-2.
FILL = [51, 53, 55, 57, 59]
GRID = [70, 80, 90, 100, 110, 120, 130, 140, 150]
# D_LO must sit one below the smallest exhausted d, or the first step is
# silently dropped: the report compares consecutive *known* anchors, so starting
# at the first exhausted point hides the step into it. 52 is censored (budget),
# which is what we want -- the step at d=53 then gets reported as unpinned in
# size rather than omitted.
D_LO, D_HI = 52, 150


def summary_path(d):
    return RES / f"ksweep118_d{d}_summary.csv"


def cached(d):
    p = summary_path(d)
    if not p.exists():
        return None
    try:
        with open(p) as fh:
            rec = next(csv.DictReader(fh))
        return int(rec["n"]), rec["status"].strip()
    except (StopIteration, KeyError, ValueError):
        return None


def run_one(d):
    if cached(d) is not None:
        return d
    log, err = HERE / f"ksweep_d{d}.log", HERE / f"ksweep_d{d}.err.log"
    with open(log, "w") as lo, open(err, "w") as le:
        rc = subprocess.run([r"julia", "--project=.", "ksweep118.jl", str(d)],
                            cwd=HERE, stdout=lo, stderr=le)
    if rc.returncode != 0 or cached(d) is None:
        print(f"  !! d={d} FAILED (rc={rc.returncode}); see {err.name}", flush=True)
    else:
        n, st = cached(d)
        print(f"  d={d:3d} -> n={n:2d} ({st})", flush=True)
    return d


def evaluate(ds):
    todo = sorted({d for d in ds if cached(d) is None})
    if not todo:
        return
    print(f"[batch] {len(todo)} runs: {todo}", flush=True)
    with ThreadPoolExecutor(max_workers=JOBS) as ex:
        list(ex.map(run_one, todo))


def n_of(d):
    c = cached(d)
    return None if c is None else c[0]


def censored(d):
    c = cached(d)
    return c is not None and c[1] != "exhausted"


def main():
    evaluate(FILL + GRID)

    anchors = sorted(d for d in range(D_LO, D_HI + 1) if cached(d) is not None)
    if not anchors:
        sys.exit("no anchors; did the seed batch fail?")

    # Live intervals: consecutive anchors whose counts differ.
    intervals = [(a, b) for a, b in zip(anchors, anchors[1:])
                 if n_of(a) != n_of(b) and b - a > 1]

    rnd = 0
    while intervals:
        rnd += 1
        mids = sorted({(lo + hi) // 2 for lo, hi in intervals})
        print(f"\n=== round {rnd}: {len(intervals)} live intervals ===", flush=True)
        evaluate(mids)

        nxt = []
        for lo, hi in intervals:
            mid = (lo + hi) // 2
            if n_of(mid) is None:
                print(f"  !! dropping ({lo},{hi}): midpoint {mid} unavailable", flush=True)
                continue
            for a, b in ((lo, mid), (mid, hi)):
                if b - a > 1 and n_of(a) != n_of(b):
                    nxt.append((a, b))
        intervals = nxt

    # ── report ───────────────────────────────────────────────────────────────
    known = sorted(d for d in range(D_LO, D_HI + 1) if cached(d) is not None)
    steps, unsure = [], []
    for a, b in zip(known, known[1:]):
        if n_of(a) == n_of(b):
            continue
        if b - a == 1:
            (unsure if (censored(a) or censored(b)) else steps).append(
                (b, n_of(a), n_of(b)))
        else:
            unsure.append((f"{a+1}..{b}", n_of(a), n_of(b)))

    print("\n" + "=" * 62)
    print("EXACT STEP LOCATIONS  (n drops to the new value AT this d)")
    print("=" * 62)
    for d, before, after in steps:
        print(f"  d = {d:3}   {before:2d} -> {after:2d}")
    if unsure:
        print("\nnot pinned (censored endpoint, or interval left unresolved):")
        for d, before, after in unsure:
            print(f"  d = {d}   {before} -> {after}")

    with open(RES / "stepsearch_summary.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["d", "n", "status"])
        for d in known:
            n, st = cached(d)
            w.writerow([d, n, st])
    print(f"\nwrote {RES / 'stepsearch_summary.csv'}  ({len(known)} evaluated d values)")


if __name__ == "__main__":
    main()
