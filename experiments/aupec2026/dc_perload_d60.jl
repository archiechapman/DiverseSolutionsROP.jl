# Why are the two clusters equivalent under DC?
#
# The aggregate DC curve is identical for all twelve schedules, but the ROP
# objective is a plain SUM of served load: it is indifferent to WHICH loads are
# served, only to how much. So "identical DC total" admits two very different
# explanations:
#
#   (a) DC serves bus 28 fully under both schedules -- the corridors really are
#       interchangeable in an active-power-only model; or
#   (b) DC serves a different mix of loads at the same total -- the objective
#       cannot see the distribution, so it is indifferent by construction.
#
# These have different implications for the paper, so decide it with the data.
# Compares one plan from each cluster, per load, under DC redispatch.
#
#     julia --project=. dc_perload_d60.jl
include(joinpath(@__DIR__, "run.jl"))
const PMRP = PowerModelsRestoration

const TAG = "case118_d60e0"
const T   = 10
const PLANS = [2, 1]        # 2 = branch 33 at p1 (low ENS); 1 = branch 41 at p1

c118 = scenario_case118(seed = 1)
c118 === nothing && error("case file missing")

function load_order(planfile)
    raw = readdlm(planfile, ',', skipstart = 1)
    order = Dict{String,Vector{Tuple{String,String}}}()
    for i in axes(raw, 1)
        push!(get!(Vector{Tuple{String,String}}, order, string(Int(raw[i, 3]))),
              (String(raw[i, 1])[3:end], string(Int(raw[i, 2]))))
    end
    return order
end

mats = Dict()
for plan in PLANS
    order = load_order(joinpath(OUT, "schedule_$(TAG)_plan$plan.csv"))
    rd = PMRP.replicate_restoration_network(deepcopy(c118), count = T)
    PMRP.apply_restoration_sequence!(rd, order)
    for (_, nwdata) in rd["nw"]
        deenergize_deadislands!(nwdata)
    end
    res = run_redispatch_fixed(deepcopy(rd), DCPPowerModel, MIP)
    st = res["termination_status"]
    st in (MOI.OPTIMAL, MOI.LOCALLY_SOLVED) || @warn "plan $plan DC redispatch: $st"
    ids, buses, M = served_load_matrix(res, rd)
    mats[plan] = (ids = ids, buses = buses, M = M)
    open(joinpath(OUT, "perload_$(TAG)_dcp_plan$plan.csv"), "w") do io
        println(io, "load_id,bus," * join(("p$n" for n in 0:T), ","))
        for (k, id) in enumerate(ids)
            println(io, id, ",", buses[k], ",", join(round.(M[k, :], digits = 5), ","))
        end
    end
    println("plan $plan: DC per-load matrix ", size(M), "  total p1 = ",
            round(sum(M[:, 2]), digits = 4))
end

a, b = mats[PLANS[1]], mats[PLANS[2]]
println("\nDC: loads differing between plan $(PLANS[1]) (br33@p1) and plan $(PLANS[2]) (br41@p1):")
ndiff = 0
for (k, id) in enumerate(a.ids)
    for n in 1:(T + 1)
        if abs(a.M[k, n] - b.M[k, n]) > 1e-4
            global ndiff += 1
            println("  load $id @ bus $(a.buses[k])  p$(n-1): ",
                    round(a.M[k, n], digits = 4), " vs ", round(b.M[k, n], digits = 4))
        end
    end
end
ndiff == 0 && println("  (none - DC serves every load identically under both)")

k23 = findfirst(==("23"), a.ids)
println("\nload 23 @ bus 28 under DC:")
println("  br33@p1: ", round.(a.M[k23, 1:5], digits = 4))
println("  br41@p1: ", round.(b.M[k23, 1:5], digits = 4))
println("\ndc_perload done")
