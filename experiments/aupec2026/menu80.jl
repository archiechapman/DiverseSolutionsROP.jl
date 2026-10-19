# The evaluated menu at d = 80, eps = 1% -- replacement for the d = 10 menu in
# the paper's "Equal cost, unequal consequences" section.
#
# WHY THE MOVE. At d = 10 the menu of five was a K = 5 BUDGET stop: five is where
# we stopped looking, not how many exist (at eps = 0 there are >= 30). At d = 80
# the menu of five is CERTIFIED COMPLETE -- generate_menu proves at k = 6 that no
# sixth schedule within 1% of optimal lies 80 or more component-periods from the
# five. The consequence claim then attaches to the whole near-optimal set at that
# separation rather than to an arbitrary prefix of it.
#
# K = 6, not 5, deliberately: the loop must be allowed one more solve than the
# menu size for the infeasibility certificate to be reached and recorded.
#
# Produces, from a SINGLE generation so the schedules are identical throughout:
#   restoration_curves_case118_d80.csv      per-period served load, SOC, 1 col/plan
#   restoration_curves_case118_d80_dcp.csv  the same schedules under DC redispatch
#   schedule_case118_d80_plan<i>.csv        the repair orders
#   perload_case118_d80_plan<i>.csv         per-load x per-period served, SOC
#
#     julia --project=. menu80.jl
include(joinpath(@__DIR__, "run.jl"))
const PMRP = PowerModelsRestoration

const D_STAR = 80.0
const EPS    = 0.01
const K      = 6
const T      = 10
const TAG    = "case118_d80"

c118 = scenario_case118(seed = 1)
c118 === nothing && error("pglib_opf_case118_ieee.m missing")

# ── generate, with the SOC outcome map attached ──────────────────────────────
p = build_rop_problem(c118, DCPPowerModel;
                      count = T,
                      redispatch = make_redispatch(c118; model_type = SOCWRPowerModel,
                                                   optimizer = NLP))
r = generate_menu(p, HammingMetric(); K = K, d = D_STAR, epsilon = EPS,
                  optimizer = MIP)

@info "menu" n = length(r) status = r.status
r.status == :exhausted ||
    @warn "menu did NOT certify exhaustion (status $(r.status)) -- the " *
          "'certified complete' claim does not hold for this run"

evaluate!(p, r)

lo, hi, rel = quality_spread(r)
@printf("\n[%s] plans          : %d  (%s)\n", TAG, length(r), r.status)
@printf("[%s] quality spread : %.4f%%  (eps = %.0f%%)\n", TAG, 100rel, 100EPS)
@printf("[%s] surface div    : %.2f\n", TAG, surface_diversity(r))
@printf("[%s] behavioural div: %.4f\n", TAG, behavioural_diversity(r))
@printf("[%s] total time     : %.1fs\n", TAG, sum(r.times))

# ── SOC curves + schedules ───────────────────────────────────────────────────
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

# ── the same schedules under DC redispatch ───────────────────────────────────
# The point of the section: a DC evaluation of DC-generated schedules is
# information-free. Driven from the SAME tau vectors, so any difference between
# the two files is the evaluation model and nothing else.
rd_dc = make_redispatch(c118; model_type = DCPPowerModel, optimizer = MIP)
writedlm(joinpath(OUT, "restoration_curves_$(TAG)_dcp.csv"),
         hcat([rd_dc(p, e.τ) for e in r.menu]...), ',')

# ── per-load decomposition under SOC: who waits ──────────────────────────────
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

# ── who waits, and by how much ───────────────────────────────────────────────
ids, buses = mats[1].ids, mats[1].buses
println("\nloads differing across the menu (any period, > 1e-3 pu):")
for (k, id) in enumerate(ids)
    tot = 0.0
    for n in 1:(T + 1)
        vals = [m.M[k, n] for m in mats]
        tot += maximum(vals) - minimum(vals)
    end
    tot > 1e-3 && println("  load $id @ bus $(buses[k]): summed cross-plan spread ",
                          round(tot, digits = 4), " pu")
end

full = maximum(maximum(e.o) for e in r.menu)
println("\nENS per plan (pu*periods, vs $(round(full, digits=3)) pu plateau):")
for (i, e) in enumerate(r.menu)
    println("  plan $i: ", round(sum(full .- e.o), digits = 4))
end
println("\nmenu80 done")
