#!/usr/bin/env python3
"""Recover the cost of the final solve -- the infeasibility certificate -- per run.

The generation loop breaks on INFEASIBLE before writing a plan row, so the
certificate's own solve time is not recorded anywhere directly. It is
recoverable by difference:

    t_certificate = t_total - t_base - sum(per-plan solve times)

where t_total is in the run's *_summary.csv, the per-plan times are in its
*_plans.csv, and t_base is the "base solve" line in its stderr log.

CAVEAT, and it is a large one: most of these runs shared the machine with up to
five siblings, and HiGHS is multi-threaded. Wall times are therefore NOT
comparable across runs with different concurrency, and are inflated relative to
a serial measurement. The `conc` column records what each run was up against.
Anything going into a paper should be re-measured serially.

    python proof_times.py
"""
import csv
import re
from pathlib import Path

HERE = Path(__file__).parent
RES = HERE / "results"

# Concurrency each run actually experienced, by provenance.
#   ksweep d=10..60   : launched 4-6 wide
#   ksweep stepsearch : 6 wide
#   epssweep batch    : 6 wide
#   epssweep rerun    : 2 wide
BASE_RE = re.compile(r"base solve.*?t = ([0-9.]+)", re.S)


def base_time(stem):
    """Prefer the serial re-run's log where one exists."""
    for name in (f"{stem}_rerun.err.log", f"{stem}.err.log"):
        p = HERE / name
        if p.exists():
            m = BASE_RE.search(p.read_text(errors="ignore"))
            if m:
                return float(m.group(1)), name.endswith("_rerun.err.log")
    return None, False


def plan_times(summary_path, n_expected):
    """Sum of per-plan solve times, or None if the files disagree.

    A run still in flight rewrites *_plans.csv while *_summary.csv still holds
    the PREVIOUS run's result. Differencing the two then yields a nonsense (often
    negative) certificate time, so require the row count to match the summary's n
    before trusting the pair.
    """
    p = Path(str(summary_path).replace("_summary.csv", "_plans.csv"))
    if not p.exists():
        return None
    with open(p) as fh:
        ts = [float(r["t_solve"]) for r in csv.DictReader(fh)]
    if len(ts) != n_expected:
        return None                      # stale/in-flight pair; do not difference
    return sum(ts)


def rows():
    out = []
    for sp in sorted(RES.glob("*_summary.csv")):
        if "stepsearch" in sp.name:
            continue
        with open(sp) as fh:
            rec = next(csv.DictReader(fh))
        d = float(rec["d"])
        eps = float(rec.get("eps", 0.0))
        # log stem: ksweep118_d60 -> ksweep_d60 ; epssweep118_d80_e200 -> epssweep_d80_e200
        stem = sp.name.replace("_summary.csv", "").replace("118", "", 1)
        tb, serial = base_time(stem)
        tp = plan_times(sp, int(rec["n"]))
        tt = float(rec["t_total"])
        cert = None if (tb is None or tp is None) else tt - tb - tp
        if cert is not None and cert < -1.0:
            cert = None              # inconsistent pair; refuse to report
        out.append(dict(d=d, eps=eps, n=int(rec["n"]), status=rec["status"].strip(),
                        t_total=tt, t_base=tb, t_plans=tp, t_cert=cert,
                        serial=serial))
    return out


def main():
    rs = rows()
    print(f"{'d':>5} {'eps%':>5} {'n':>3} {'status':<10} "
          f"{'t_total':>9} {'t_base':>7} {'t_plans':>9} {'t_cert':>9}  conc")
    for r in sorted(rs, key=lambda r: (r["eps"], r["d"])):
        c = "serial-ish" if r["serial"] else "6-wide"
        f = lambda v: "     n/a" if v is None else f"{v:9.1f}"
        print(f"{r['d']:5.0f} {100*r['eps']:5.2f} {r['n']:3d} {r['status']:<10} "
              f"{r['t_total']:9.1f} {(-1 if r['t_base'] is None else r['t_base']):7.1f} "
              f"{f(r['t_plans'])} {f(r['t_cert'])}  {c}")

    with open(RES / "proof_times.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["d", "eps", "n", "status", "t_total", "t_base", "t_plans",
                    "t_certificate", "low_contention"])
        for r in sorted(rs, key=lambda r: (r["eps"], r["d"])):
            w.writerow([r["d"], r["eps"], r["n"], r["status"], r["t_total"],
                        r["t_base"], r["t_plans"], r["t_cert"], r["serial"]])
    print(f"\nwrote {RES / 'proof_times.csv'}")


if __name__ == "__main__":
    main()
