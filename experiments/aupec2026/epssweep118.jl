# Quality-band sweep: how many EXACTLY-vs-NEARLY optimal schedules exist?
#
# Companion to ksweep118.jl, which fixes eps = 0. Here eps is an argument, so
# the eps = 0 / 1% / 2% columns of the paper's Table I can be compared at a
# common K. The published ε=1% numbers came from K = 8 runs and are censored
# below d = 80, which is what made the original table uninformative.
#
#     julia --project=. epssweep118.jl <d> <eps>
#     julia --project=. epssweep118.jl 80 0.01
#
# Output prefix is deliberately `epssweep118_`, NOT `ksweep118_`: stepsearch.py
# and figure/make_fig1_standalone.py glob `ksweep118_d*_summary.csv` and parse
# the d out of the filename. A shared prefix would make them silently read an
# eps>0 run as an eps=0 one.
#
# Loop mirrors DiverseSolutions.generate_menu exactly (see ksweep118.jl and
# check_ksweep_equiv.jl); inlined only to checkpoint each plan as it is found.
include(joinpath(@__DIR__, "run.jl"))
using Statistics

const D     = parse(Float64, ARGS[1])
const EPS   = parse(Float64, ARGS[2])
const K_MAX = 30
const TAG   = "epssweep118_d$(Int(D))_e$(round(Int, EPS * 10000))"

# Optional 3rd arg: per-solve time limit in seconds (default 1 h).
#
# NOTE ON CONTENTION. HiGHS is multi-threaded, so N of these in parallel on a
# 14-core box each get a fraction of the machine. The paper's serial d=80,
# eps=1% run certified in 2668 s total; the same solve did not finish in 3600 s
# when sharing with five siblings. Runtimes across differently-loaded batches
# are therefore NOT comparable, and a timeout means "ran out of wall clock",
# not "no proof exists". Re-run timed-out cells with fewer siblings.
const TL = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 3600.0
const MIP_TL = optimizer_with_attributes(HiGHS.Optimizer,
                                         "output_flag" => false,
                                         "time_limit"  => TL)

mean_hamming(menu) =
    length(menu) < 2 ? 0.0 :
    mean(sum(abs, menu[i].x .- menu[j].x)
         for i in 1:length(menu) for j in (i + 1):length(menu))

function epssweep(d, eps)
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

    @info "=== d=$d, eps=$eps, K=$K_MAX ==="

    times = Float64[]
    t0 = time(); optimize!(model); push!(times, time() - t0)
    termination_status(model) == MOI.OPTIMAL ||
        error("base solve terminated $(termination_status(model))")
    z_star = objective_value(model)
    @info "base solve" z_star t = round(times[end], digits = 2)

    DiverseSolutions.add_quality_band!(p, z_star, eps)

    menu   = MenuEntry[]
    status = :budget

    for k in 1:K_MAX
        t = time(); optimize!(model); push!(times, time() - t)
        st = termination_status(model)

        if st in (MOI.INFEASIBLE, MOI.INFEASIBLE_OR_UNBOUNDED)
            @info "CERTIFIED EXHAUSTION at k=$k: no further plan within " *
                  "$(100eps)% of optimal lies at distance >= $d from the " *
                  "$(length(menu)) already found."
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

        DiverseSolutions.add_deflation_cut!(p, HammingMetric(), xv, menu[end].τ, d)
    end

    close(plans_io)

    r = GenerationResult(menu, z_star, status, times)
    lo, hi, rel = quality_spread(r)

    open(joinpath(OUT, "$(TAG)_summary.csv"), "w") do io
        println(io, "d,eps,K_max,n,status,surface,qrel,z_star,q_min,q_max,t_total")
        @printf(io, "%.1f,%.4f,%d,%d,%s,%.6f,%.6e,%.6f,%.6f,%.6f,%.2f\n",
                d, eps, K_MAX, length(r), status, surface_diversity(r), rel,
                z_star, lo, hi, sum(times))
    end

    @printf("\n[d=%.0f eps=%.2f%%] plans=%d  status=%s  surface=%.2f  qspread=%.3e  t=%.1fs\n",
            d, 100eps, length(r), status, surface_diversity(r), rel, sum(times))
    println("epssweep118 d=$d eps=$eps done")
    return r
end

epssweep(D, EPS)
