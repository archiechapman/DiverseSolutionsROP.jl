# AUPEC 2026 experiments

Code behind A. C. Chapman and M. Glencross, "Generating alternative options for power system
restoration ordering," AUPEC 2026.

**Scenario.** IEEE 118-bus from PGLib-OPF v23.07, with 35% of branches and generators in Area 1
damaged (17 branches and 5 generators), T = 10 repair periods, seed 1. Plans are generated
with the DC ROP (HiGHS) and evaluated by SOC redispatch (Ipopt), with generator-less islands
de-energised.

## Setup

```sh
cd experiments/aupec2026
```

### Download the PGLib instance

This example uses `pglib_opf_case14_ieee` from [PGLib-OPF](https://github.com/power-grid-lib/pglib-opf), release v23.07.
Run the command for your system from the folder where you want to save the file.

#### Windows (PowerShell)

```powershell
curl.exe -L -f -o pglib_opf_case14_ieee.m https://raw.githubusercontent.com/power-grid-lib/pglib-opf/v23.07/pglib_opf_case14_ieee.m
```

#### macOS and Linux

```bash
curl -L -f -o pglib_opf_case14_ieee.m https://raw.githubusercontent.com/power-grid-lib/pglib-opf/v23.07/pglib_opf_case14_ieee.m
```


#### instantiate

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```
Use the v23.07 tag, not `master`. The results were produced against that file (md5 `411eccb351fb9b58f16b245a07dbdd97`). Outputs go to `results/`, and figure scripts read
from there.


## What produces what

| Paper item | Script(s) |
|---|---|
| Table I: menu size against d and ε, K = 30 | `ksweep118.jl <d>` (ε = 0); `epssweep118.jl <d> <eps>` (ε = 1%, 2%); batch drivers `run_epssweep.sh`, `rerun_serial.sh`; certificate solve times from `proof_times.py` |
| Fig. 1: the damaged 118-bus network | `figure/make_fig_network.py` |
| Fig. 2: exact menu size against d at ε = 0 | `stepsearch.py` (exact breakpoints), then `figure/make_fig1_standalone.py` |
| Table II: certified d = 60, ε = 0 menu | `menu_eval.jl 60 0.00 13` |
| Table II: certified d = 80, ε = 1% menu | `menu_eval.jl 80 0.01 6` (or `menu80.jl`) |
| Fig. 3: restoration trajectories, d = 60 | `figure/make_fig2_standalone.py` |
| Line 33 vs line 41: per-load analysis | `dc_perload_d60.jl`, `figure/make_fig3_standalone.py` |

`check_ksweep_equiv.jl` checks that `ksweep118.jl`'s checkpointing loop reproduces
`generate_menu` exactly. `run.jl` holds the shared machinery (scenarios, redispatch,
de-energisation) and, run on its own, a small smoke test.

Run times: a K = 30 sweep point takes up to a few hours, and certificates are unpredictable
(from 0.4 s to about 2,850 s). The drivers checkpoint per plan.
