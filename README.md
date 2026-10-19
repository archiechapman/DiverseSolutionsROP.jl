# DiverseSolutionsROP.jl

[DiverseSolutions.jl](https://github.com/archiechapman/DiverseSolutions.jl) adapter for the
**Restoration Ordering Problem** of
[PowerModelsRestoration.jl](https://github.com/lanl-ansi/PowerModelsRestoration.jl). It
generates menus of distinct, near-optimal repair schedules, and certifies when no further
distinct schedule exists.

```julia
using DiverseSolutions, DiverseSolutionsROP
using PowerModels, HiGHS

case = PowerModels.parse_file("test/data/case5_restoration.m")
p    = build_rop_problem(case, DCPPowerModel; count = 3)
menu = generate_menu(p, HammingMetric(); K = 5, d = 8.0, epsilon = 0.01,
                     optimizer = HiGHS.Optimizer)
menu.status    # :exhausted means certified: no further plan at distance ≥ d within 1%
```

## Feature space

One feature per damaged component: `τ_e`, the repair period in which `e` is energised. The
ROP's monotonicity constraints make `τ` linear in the indicator binaries. As a result, the
Hamming distance between two plans equals the total number of component-periods by which
their repair schedules differ.

## Notes on PowerModelsRestoration 0.9.0

The adapter handles these:
- `ref_extensions` (`ref_add_on_off_va_bounds!`, `ref_add_damaged_components!`) are
  mandatory for `build_rop`.
- `replicate_restoration_network(count = T)` returns `T + 1` networks. Network 0 is a
  pre-repair state pinned to all zeros, so it is excluded from the features.
- PMR 0.9.0 does not precompile on Julia ≥ 1.10 (it overwrites a PowerModels method). It
  loads and runs correctly; only load time is affected.

The experiment code (`experiments/aupec2026/run.jl`) also works around two redispatch issues.
SOC redispatch of a restoration schedule can be genuinely infeasible in periods that contain
generator-less islands, because restored-but-islanded lines inject charging that nothing can
absorb. The fix is to de-energise those islands in the data before each solve. Separately,
`build_restoration_redispatch` does not register `:w_vio` for WR-family models, hence
`build_redispatch_fixed`.

## Installation

Requires Julia ≥ 1.11. Not registered:

```julia
using Pkg
Pkg.add(url = "https://github.com/archiechapman/DiverseSolutionsROP.jl")
```

Tests: `Pkg.test("DiverseSolutionsROP")`.

## Reproducing the AUPEC 2026 paper

See `experiments/aupec2026/README.md`.

> A. C. Chapman and M. Glencross, "Generating alternative options for power system
> restoration ordering," in *Proc. Australasian Universities Power Engineering Conference
> (AUPEC)*, 2026.

## Licence

Code: BSD 3-Clause (`LICENSE`). Documentation, figures and other non-code content: CC BY 4.0
(`LICENSE-docs.md`). The test cases in `test/data/` come from PowerModelsRestoration.jl and
remain under its licence (`test/data/LICENSE-PowerModelsRestoration`). The PGLib-OPF 118-bus
case is not redistributed here; it is fetched from PGLib (CC BY 4.0).
