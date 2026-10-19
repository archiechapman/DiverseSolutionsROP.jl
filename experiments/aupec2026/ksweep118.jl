# Budget-plateau check (2026-08-27).
#
# The d-sweep in sweep_118.csv reports n = 8 at every d ≤ 60, but 8 is the value
# of `sweep_d`'s K, not a property of the ROP: those runs stopped on budget, not
# infeasibility. So Fig. 1's left arm is flat at whatever K was set to, and the
# paper's "at least eight" is a chosen parameter rather than a finding.
#
# This driver raises the budget to K = 30 at ε = 0 (the strongest band: every
# plan EXACTLY optimal, not merely within 1%) and asks how far the plateau
# really goes. Either it exhausts — in which case the count is real and
# certified — or it does not, and the honest statement is "at least 30".
#
# One d per process, so the four points run in parallel:
#     julia --project=. ksweep118.jl 10
#
# The loop below mirrors DiverseSolutions.generate_menu exactly (same
# primitives, same order, same termination handling); it is inlined here only so
# that each plan can be checkpointed to disk as it is found. A run that dies at
# plan 25 still leaves 24 usable plans behind.
include(joinpath(@__DIR__, "run.jl"))
using Statistics

const D     = parse(Float64, ARGS[1])
const K_MAX = 30
const EPS   = 0.0
const TAG   = "ksweep118_d$(Int(D))"

# Generous per-solve cap: a hang costs us the run, not the night. The d = 80
# exhaustion proof took ~2.4 ks on its own in an earlier run, so anything under an
# hour per solve is still plausibly a live proof rather than a stall.
const MIP_TL = optimizer_with_attributes(HiGHS.Optimizer,
                                         "output_flag" => false,
                                         "time_limit"  => 3600.0)

mean_hamming(menu) =
    length(menu) < 2 ? 0.0 :
    mean(sum(abs, menu[i].x .- menu[j].x)
         for i in 1:length(menu) for j in (i + 1):length(menu))

function ksweep(d)
    c118 = scenario_case118(seed = 1)
    c118 === nothing && error("pglib_opf_case118_ieee.m missing")

    p     = build_rop_problem(c118, DCPPowerModel; count = 10)
    model = jump_model(p)
    x     = solution_vars(p)
    fm    = feature_map(p)
    set_optimizer(model, MIP_TL)

    plans_io = open(joinpath(OUT, "$(TAG)_plans.csv"), "w")
    println(plans_io, "k,q,t_solve,mean_hamming_so_far")
    flush(plans_io)

    @info "=== d=$d, K=$K_MAX, eps=$EPS ==="

    times = Float64[]
    t0 = time(); optimize!(model); push!(times, time() - t0)
    termination_status(model) == MOI.OPTIMAL ||
        error("base solve terminated $(termination_status(model))")
    z_star = objective_value(model)
    @info "base solve" z_star t = round(times[end], digits = 2)

    DiverseSolutions.add_quality_band!(p, z_star, EPS)

    menu   = MenuEntry[]
    status = :budget

    for k in 1:K_MAX
        t = time(); optimize!(model); push!(times, time() - t)
        st = termination_status(model)

        if st in (MOI.INFEASIBLE, MOI.INFEASIBLE_OR_UNBOUNDED)
            @info "CERTIFIED EXHAUSTION at k=$k: no further exactly-optimal plan " *
                  "at distance ≥ $d from the $(length(menu)) already found."
            status = :exhausted
            break
        elseif st != MOI.OPTIMAL
            @warn "solve $k terminated $st; stopping"
            status = (st == MOI.TIME_LIMIT ? :timeout : :error)
            break
        end

        xv = value.(x)
        push!(menu, MenuEntry(xv, fm(xv), objective_value(model)))

        mh = mean_hamming(menu)
        @printf(plans_io, "%d,%.10f,%.2f,%.4f\n", k, menu[end].q, times[end], mh)
        flush(plans_io)
        @info "plan $k" q = round(menu[end].q, digits = 4) t = round(times[end], digits = 2) mean_hamming = round(mh, digits = 2)

        DiverseSolutions.add_deflation_cut!(p, HammingMetric(), xv, menu[end].τ, d)
    end

    close(plans_io)

    r = GenerationResult(menu, z_star, status, times)
    lo, hi, rel = quality_spread(r)

    # τ matrix: one row per plan, one column per damaged component, entry = repair
    # period. Compact enough to keep all 30 plans in one file, and it is the whole
    # schedule — nothing is lost against the per-plan schedule CSVs run.jl writes.
    open(joinpath(OUT, "$(TAG)_tau.csv"), "w") do io
        println(io, "plan," * join(fm.names, ","))
        for (i, e) in enumerate(menu)
            println(io, i, ",", join(round.(Int, e.τ), ","))
        end
    end

    open(joinpath(OUT, "$(TAG)_summary.csv"), "w") do io
        println(io, "d,K_max,eps,n,status,surface,qrel,z_star,q_min,q_max,t_total")
        @printf(io, "%.1f,%d,%.1e,%d,%s,%.6f,%.6e,%.6f,%.6f,%.6f,%.2f\n",
                d, K_MAX, EPS, length(r), status, surface_diversity(r), rel,
                z_star, lo, hi, sum(times))
    end

    @printf("\n[d=%.0f] plans=%d  status=%s  surface=%.2f  qspread=%.3e  t=%.1fs\n",
            d, length(r), status, surface_diversity(r), rel, sum(times))
    println("ksweep118 d=$d done")
    return r
end

ksweep(D)
