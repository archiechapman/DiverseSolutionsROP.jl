# ─────────────────────────────────────────────────────────────────────────────
# AUPEC 2026 experiments: shared machinery (scenarios, redispatch, helpers).
#
# "Your optimizer gives you one answer. Here are several that cost the same.
#  They are not the same."
#
# The paper's drivers include this file; run on its own it performs a small
# 5-bus and 118-bus smoke run.
#
# Run from this directory with its own environment:
#     julia --project=. run.jl
# ─────────────────────────────────────────────────────────────────────────────

using DiverseSolutions
using DiverseSolutionsROP
using PowerModels, PowerModelsRestoration
using HiGHS, Ipopt
using JuMP
using Random, Printf, DelimitedFiles

PowerModels.silence()

const OUT = joinpath(@__DIR__, "results")
mkpath(OUT)

# vendored PMR test cases; the 118-bus pglib case is fetched separately (see below)
const DATA = joinpath(@__DIR__, "..", "..", "test", "data")

const MIP = optimizer_with_attributes(HiGHS.Optimizer, "output_flag" => false)
const NLP = optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0, "sb" => "yes")

# ─────────────────────────────────────────────────────────────────────────────
# Damage scenarios
#
# PowerModelsRestoration's own scenarios (Rhodes et al., EPSR 2021, §V), reproduced:
#   5-bus   : all branches and generators damaged (buses intact)
#   118-bus : 35% of branches and generators in Area 1, 10 periods
#
# Components are marked with data["<type>"][i]["damaged"] = 1 — confirmed against
# PMR 0.9.0's variable definitions.
# ─────────────────────────────────────────────────────────────────────────────

const AREA1_118 = Set([1:23; 25:32; 113:115; 117])

"""Mark `frac` of the given component type as damaged, restricted to `pred`."""
function damage!(data, comptype::String, frac::Float64, rng; pred = _ -> true)
    ids = [k for (k, v) in data[comptype] if pred(v)]
    sort!(ids)
    n = max(1, round(Int, frac * length(ids)))
    for k in shuffle(rng, ids)[1:n]
        data[comptype][k]["damaged"] = 1
    end
    return n
end

function scenario_case5()
    data = PowerModels.parse_file(joinpath(DATA, "case5_restoration.m"))
    # all branches + all gens damaged, buses intact; frac=1.0 so no RNG involved
    rng = MersenneTwister(1)
    nb = damage!(data, "branch", 1.0, rng)
    ng = damage!(data, "gen",    1.0, rng)
    @info "case5 damage" branches = nb gens = ng
    return data
end

function scenario_case118(; seed = 1, frac = 0.35)
    file = joinpath(@__DIR__, "pglib_opf_case118_ieee.m")
    if !isfile(file)
        # Pinned to the v23.07 tag, NOT master: the published results are against
        # that file (md5 411eccb351fb9b58f16b245a07dbdd97), and master moves with
        # each PGLib release, which would silently change the case underneath a
        # reproduction attempt.
        @warn "118-bus case not found; skipping. Fetch it with:" file url =
            "https://raw.githubusercontent.com/power-grid-lib/pglib-opf/v23.07/pglib_opf_case118_ieee.m"
        return nothing
    end
    rng = MersenneTwister(seed)
    data = PowerModels.parse_file(file)
    in_area1_branch(b) = b["f_bus"] in AREA1_118 && b["t_bus"] in AREA1_118
    in_area1_gen(g)    = g["gen_bus"] in AREA1_118
    nb = damage!(data, "branch", frac, rng; pred = in_area1_branch)
    ng = damage!(data, "gen",    frac, rng; pred = in_area1_gen)
    @info "case118 damage" branches = nb gens = ng seed = seed
    return data
end

# ─────────────────────────────────────────────────────────────────────────────
# Outcome map: apply the ordering implied by τ, redispatch, read served load.
#
# The schedule must actually be baked into the multinetwork data before
# redispatching — run_restoration_redispatch has no indicator variables; it just
# dispatches each period as given. PMR ships the translation layer:
# apply_restoration_sequence!(data, repair_order) sets each component's status
# to inactive before its repair period and active from it onwards.
#
# Flow, verified end-to-end against PMR 0.9.0:
#     replicate_restoration_network → apply_restoration_sequence! →
#     run_restoration_redispatch → solution["nw"][n]["load"][i]["pd"]
#
# Their Table I is the reason to reach for SOC before AC: on 5-bus, SOC gives
# 2902.4 vs true 2902.5 in 2.11s, while AC gives 3953.9 (worse — local optimum)
# in 914.72s. SOC is the evaluation model throughout.
# ─────────────────────────────────────────────────────────────────────────────

_comp_type(sym::Symbol) = String(sym)[3:end]     # :z_gen → "gen"

"""
    repair_order_from_schedule(p, τ) -> Dict{String,Vector{Tuple{String,String}}}

Translate a τ vector into apply_restoration_sequence!'s input: repair-period
network id (string) → [(component type, id), ...]. Periods 1..T index into
`p.nw_ids`, which holds the repair-period networks only.
"""
function repair_order_from_schedule(p, τ)
    order = Dict{String,Vector{Tuple{String,String}}}()
    for ((sym, id), t) in restoration_schedule(p, τ)
        nwid = string(p.nw_ids[t])
        push!(get!(Vector{Tuple{String,String}}, order, nwid), (_comp_type(sym), string(id)))
    end
    return order
end

# PMR 0.9.0 bug: build_restoration_redispatch registers :vm_vio for every
# formulation, but the WR-family (SOC) soft voltage bounds and objective read
# :w_vio, and the function that registers it — variable_bus_voltage_magnitude_
# sqr_violation — is never called. KeyError(:w_vio) on any SOC redispatch.
# Pre-register it, then delegate to PMR's build. Upstream-able.
function build_redispatch_fixed(pm::PowerModels.AbstractWRModels)
    for n in PowerModels.nw_ids(pm)
        PowerModelsRestoration.variable_bus_voltage_magnitude_sqr_violation(pm, nw = n)
    end
    PowerModelsRestoration.build_restoration_redispatch(pm)
end
build_redispatch_fixed(pm::PowerModels.AbstractPowerModel) =
    PowerModelsRestoration.build_restoration_redispatch(pm)

function run_redispatch_fixed(data, model_type, optimizer)
    PowerModelsRestoration.clear_damage_indicator!(data)
    return PowerModels.solve_model(data, model_type, optimizer, build_redispatch_fixed;
               multinetwork = true,
               ref_extensions = [PowerModels.ref_add_on_off_va_bounds!,
                                 PowerModelsRestoration.ref_add_damaged_components!])
end

"""
    deenergize_deadislands!(nwdata) -> Int

De-energize connected components with no active generator (bus_type = 4, then
propagate). Returns the number of islands removed.

Semantics-preserving for the outcome map — a gen-less island serves zero load by
physics — and REQUIRED for reactive-aware redispatch: restored-but-islanded lines
carry charging that nothing in the island can absorb, and the WR forms cannot
de-energize a bus (hard w ≥ vmin² bound, and buspair wr lower bounds force
w_fr·w_to > 0 through the SOC cone even if w's bound is dropped). Clarabel
certifies such periods INFEASIBLE without this; OPTIMAL with it.
"""
function deenergize_deadislands!(nwdata::Dict{String,<:Any})
    cc = PowerModels.calc_connected_components(nwdata)
    ndead = 0
    for comp in cc
        has_gen = any(g -> g["gen_status"] == 1 && g["gen_bus"] in comp,
                      values(nwdata["gen"]))
        if !has_gen
            for b in comp
                nwdata["bus"]["$b"]["bus_type"] = 4
            end
            ndead += 1
        end
    end
    PowerModels.propagate_topology_status!(nwdata)
    return ndead
end

"""
    make_redispatch(base_case; model_type, optimizer)

Returns a closure `(p, τ) -> o` for `ROPProblem`'s outcome map. `o` is per-period served load,
so ℓ₂ distance between outcome vectors measures *how differently the plans actually behave*
rather than how differently they are written.
"""
function make_redispatch(base_case; model_type = SOCWRPowerModel, optimizer = NLP)
    return function (p, τ)
        rd_case = PowerModelsRestoration.replicate_restoration_network(
                      deepcopy(base_case), count = p.T)
        PowerModelsRestoration.apply_restoration_sequence!(
                      rd_case, repair_order_from_schedule(p, τ))
        for (_, nwdata) in rd_case["nw"]
            deenergize_deadislands!(nwdata)
        end
        res = run_redispatch_fixed(rd_case, model_type, optimizer)
        res["termination_status"] in (MOI.OPTIMAL, MOI.LOCALLY_SOLVED) ||
            @warn "redispatch terminated $(res["termination_status"])"
        return served_load_per_period(res)
    end
end

"""Per-period served load from a redispatch result (loads report pd in the solution)."""
function served_load_per_period(res)
    sol = res["solution"]
    nws = sort(collect(keys(sol["nw"])), by = x -> parse(Int, x))
    return [sum(l["pd"] for (_, l) in sol["nw"][n]["load"]; init = 0.0) for n in nws]
end

"""
    served_load_matrix(res, rd_case) -> (ids, buses, M)

Per-load decomposition of the restoration curve: `M[i, n]` is load `ids[i]`'s served pd in
the n-th period. Loads absent from a period's solution (de-energized islands, shed to
status 0) count as 0. This is the figure's raw material — the aggregate curve hides who
waits; this doesn't.
"""
function served_load_matrix(res, rd_case)
    sol = res["solution"]
    nws = sort(collect(keys(sol["nw"])), by = x -> parse(Int, x))
    ids = sort(collect(keys(rd_case["nw"][nws[1]]["load"])), by = x -> parse(Int, x))
    buses = [rd_case["nw"][nws[1]]["load"][i]["load_bus"] for i in ids]
    M = [(ld = sol["nw"][n]["load"]; haskey(ld, i) ? ld[i]["pd"] : 0.0)
         for i in ids, n in nws]
    return ids, buses, M
end

# ─────────────────────────────────────────────────────────────────────────────
# The d-sweep. Do this on 5-bus FIRST, where every plan is eyeballable.
#
# d too large  → infeasible at k=2 (looks like a bug; is not)
# d too small  → five near-identical plans (looks like a bug; is not)
#
# The certified-infeasibility boundary is itself the interesting number: it answers
# "how many meaningfully distinct near-optimal plans exist?" with a proof.
# ─────────────────────────────────────────────────────────────────────────────

function sweep_d(case, model_type, ds; K = 8, epsilon = 0.01, count = 3)
    rows = []
    for d in ds
        p = build_rop_problem(case, model_type; count = count)
        r = generate_menu(p, HammingMetric();
                          K = K, d = d, epsilon = epsilon,
                          optimizer = MIP, verbose = false)
        lo, hi, rel = quality_spread(r)
        push!(rows, (d = d,
                     n = length(r),
                     status = r.status,
                     surface = surface_diversity(r),
                     qrel = rel,
                     t_total = sum(r.times)))
        @printf("d=%5.1f  n=%d  %-10s  surface=%6.2f  qspread=%.4f  t=%.2fs\n",
                d, length(r), r.status, surface_diversity(r), rel, sum(r.times))
    end
    return rows
end

# ─────────────────────────────────────────────────────────────────────────────
# Evaluated menu: generate, redispatch each plan, write figure data.
# ─────────────────────────────────────────────────────────────────────────────

function evaluated_menu(case, tag; count, d, K = 5, epsilon = 0.01,
                        rd_model = SOCWRPowerModel, rd_opt = NLP)
    p = build_rop_problem(case, DCPPowerModel;
                          count = count,
                          redispatch = make_redispatch(case; model_type = rd_model,
                                                       optimizer = rd_opt))
    r = generate_menu(p, HammingMetric(); K = K, d = d, epsilon = epsilon,
                      optimizer = MIP)

    evaluate!(p, r)

    lo, hi, rel = quality_spread(r)
    @printf("\n[%s] plans          : %d  (%s)\n", tag, length(r), r.status)
    @printf("[%s] quality spread : %.4f%%  (ε = %.0f%%)\n", tag, 100 * rel, 100 * epsilon)
    @printf("[%s] surface div    : %.2f\n", tag, surface_diversity(r))
    @printf("[%s] behavioural div: %.4f   ← the one that matters\n", tag,
            behavioural_diversity(r))
    @printf("[%s] total time     : %.2fs\n", tag, sum(r.times))

    # Restoration curves: per-period served load, one column per plan.
    curves = hcat([e.o for e in r.menu]...)
    writedlm(joinpath(OUT, "restoration_curves_$(tag).csv"), curves, ',')

    # Schedules, for the "who waits longest" decomposition.
    for (i, e) in enumerate(r.menu)
        sched = restoration_schedule(p, e.τ)
        open(joinpath(OUT, "schedule_$(tag)_plan$(i).csv"), "w") do io
            println(io, "component,id,period")
            for ((sym, id), t) in sort(collect(sched), by = last)
                println(io, "$sym,$id,$t")
            end
        end
    end
    return r
end

# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

function main()
    # ── 5-bus: does the machine turn at all? ─────────────────────────────────
    @info "=== 5-bus, DC, d-sweep ==="
    c5 = scenario_case5()
    sweep_d(c5, DCPPowerModel, [1.0, 2.0, 4.0, 6.0, 8.0, 12.0])

    @info "=== 5-bus menu, evaluated under SOC redispatch ==="
    r5 = evaluated_menu(c5, "case5"; count = 3, d = 4.0)

    # ── 118-bus (needs pglib_opf_case118_ieee.m, see scenario_case118) ─────────
    c118 = scenario_case118(seed = 1)
    if c118 !== nothing
        @info "=== 118-bus, DC, d-sweep ==="
        rows = sweep_d(c118, DCPPowerModel, [2.0, 5.0, 10.0, 20.0, 40.0]; K = 8, count = 10)
        # permutedims, not ': adjoint(::Symbol) has no method, so 'x' on the keys row throws
        writedlm(joinpath(OUT, "sweep_118.csv"),
                 [permutedims(collect(keys(rows[1])));
                  reduce(vcat, permutedims(collect(values(r))) for r in rows)], ',')

        d_star = 10.0    # ← set from the sweep
        @info "=== 118-bus menu, d=$d_star ==="
        evaluated_menu(c118, "case118"; count = 10, d = d_star)
    end

    @info "wrote results" dir = OUT
    return r5
end

# ── What the data must support ───────────────────────────────────────────────
#
#   quality_spread(r)  ≤ ε          by construction; if not, the band is broken
#   behavioural_diversity(r) > 0    under SOC; exactly 0 under DC redispatch
#
# ─────────────────────────────────────────────────────────────────────────────

# run main() only when this file is the entry point, so drivers can
# include("run.jl") and call individual stages (e.g. to resume after a crash)
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
