# Generate a menu at (d, eps), certify it, and evaluate it under both SOC and DC
# redispatch, with a per-load decomposition. Generalises menu80.jl.
#
#     julia --project=. menu_eval.jl <d> <eps> <K> [tag]
#     julia --project=. menu_eval.jl 80 0.01 6      -> certified 5, band binds (0.61%)
#     julia --project=. menu_eval.jl 60 0.00 13     -> certified 12, band slack (0.00%)
#
# K must exceed the expected menu size by one: the loop needs a further solve
# after the last plan for the infeasibility certificate to be reached.
#
# Everything downstream is driven from ONE generation, so the SOC curves, the DC
# curves and the per-load matrices all describe the same schedules; any
# difference between the SOC and DC files is the evaluation model alone.
include(joinpath(@__DIR__, "run.jl"))
const PMRP = PowerModelsRestoration

const D_STAR = parse(Float64, ARGS[1])
const EPS    = parse(Float64, ARGS[2])
const K      = parse(Int,     ARGS[3])
const T      = 10
const TAG    = length(ARGS) >= 4 ? ARGS[4] :
               "case118_d$(Int(D_STAR))e$(round(Int, EPS * 10000))"

c118 = scenario_case118(seed = 1)
c118 === nothing && error("pglib_opf_case118_ieee.m missing")

p = build_rop_problem(c118, DCPPowerModel;
                      count = T,
                      redispatch = make_redispatch(c118; model_type = SOCWRPowerModel,
                                                   optimizer = NLP))
r = generate_menu(p, HammingMetric(); K = K, d = D_STAR, epsilon = EPS,
                  optimizer = MIP)

@info "menu" tag = TAG n = length(r) status = r.status
r.status == :exhausted ||
    @warn "menu did NOT certify exhaustion (status $(r.status)) -- a " *
          "'certified complete' claim does NOT hold for this run. Raise K."

evaluate!(p, r)

lo, hi, rel = quality_spread(r)
@printf("\n[%s] plans          : %d  (%s)\n", TAG, length(r), r.status)
@printf("[%s] quality spread : %.4f%%  (eps = %.2f%%)\n", TAG, 100rel, 100EPS)
@printf("[%s] surface div    : %.2f\n", TAG, surface_diversity(r))
@printf("[%s] behavioural div: %.4f\n", TAG, behavioural_diversity(r))
@printf("[%s] total time     : %.1fs\n", TAG, sum(r.times))

writedlm(joinpath(OUT, "restoration_curves_$(TAG).csv"),
         hcat([e.o for e in r.menu]...), ',')

for (i, e) in enumerate(r.menu)
    sched = restoration_schedule(p, e.τ)
    open(joinpath(OUT, "schedule_$(TAG)_plan$(i).csv"), "w") do io
        println(io, "component,id,period")
        for ((sym, id), t) in sort(collect(sched), by = last)
            println(io, "$sym,$id,$t")
        end
    end
end

rd_dc = make_redispatch(c118; model_type = DCPPowerModel, optimizer = MIP)
writedlm(joinpath(OUT, "restoration_curves_$(TAG)_dcp.csv"),
         hcat([rd_dc(p, e.τ) for e in r.menu]...), ',')

function perload(τ)
    rd = PMRP.replicate_restoration_network(deepcopy(c118), count = T)
    PMRP.apply_restoration_sequence!(rd, repair_order_from_schedule(p, τ))
    for (_, nwdata) in rd["nw"]
        deenergize_deadislands!(nwdata)
    end
    res = run_redispatch_fixed(deepcopy(rd), SOCWRPowerModel, NLP)
    st = res["termination_status"]
    st in (MOI.OPTIMAL, MOI.LOCALLY_SOLVED) || @warn "perload redispatch: $st"
    return served_load_matrix(res, rd)
end

mats = []
for (i, e) in enumerate(r.menu)
    ids, buses, M = perload(e.τ)
    push!(mats, (ids = ids, buses = buses, M = M))
    open(joinpath(OUT, "perload_$(TAG)_plan$i.csv"), "w") do io
        println(io, "load_id,bus," * join(("p$n" for n in 0:T), ","))
        for (k, id) in enumerate(ids)
            println(io, id, ",", buses[k], ",", join(round.(M[k, :], digits = 5), ","))
        end
    end
    println("plan $i: wrote per-load matrix ", size(M))
end

ids, buses = mats[1].ids, mats[1].buses
println("\nloads differing across the menu (summed over periods, > 1e-3 pu):")
for (k, id) in enumerate(ids)
    tot = sum(maximum(m.M[k, n] for m in mats) - minimum(m.M[k, n] for m in mats)
              for n in 1:(T + 1))
    tot > 1e-3 && println("  load $id @ bus $(buses[k]): ", round(tot, digits = 4), " pu")
end

full = maximum(maximum(e.o) for e in r.menu)
println("\nENS per plan (pu*periods, vs $(round(full, digits=3)) pu plateau):")
for (i, e) in enumerate(r.menu)
    println("  plan $i: ", round(sum(full .- e.o), digits = 4))
end
println("\nmenu_eval $TAG done")
