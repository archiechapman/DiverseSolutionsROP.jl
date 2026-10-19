using DiverseSolutionsROP
using DiverseSolutions
using PowerModels, PowerModelsRestoration
using JuMP, HiGHS, SparseArrays
using Test

import MathOptInterface as MOI

const PM  = PowerModels
const PMR = PowerModelsRestoration
PM.silence()

const DATA = joinpath(@__DIR__, "data")

# Independently recompute τ from the solved indicator values, WITHOUT going through the
# FeatureMap. It is the acceptance test for the adapter.
function tau_independent(p)
    nws = p.nw_ids
    T   = length(nws)
    map(p.items) do (sym, id)
        s = sum(round(Int, JuMP.value(PM.var(p.pm, nw, sym, id))) for nw in nws)
        float(T + 1 - s)
    end
end

@testset "DiverseSolutionsROP" begin

    case = PM.parse_file(joinpath(DATA, "case5_restoration.m"))
    p = build_rop_problem(case, DCPPowerModel; count = 3)

    @testset "adapter conforms to the interface" begin
        @test p isa DiversityProblem
        @test jump_model(p) === p.pm.model
        @test length(solution_vars(p)) == DiverseSolutions.nvars(feature_map(p))
        @test sense(p) == MOI.MAX_SENSE
    end

    @testset "feature map matches independently-computed τ" begin
        set_optimizer(jump_model(p), HiGHS.Optimizer)
        set_silent(jump_model(p))
        optimize!(jump_model(p))
        @test termination_status(jump_model(p)) == MOI.OPTIMAL

        xv = value.(solution_vars(p))
        τ_fm  = feature_map(p)(xv)
        τ_ind = tau_independent(p)
        @test τ_fm ≈ τ_ind atol = 1e-6
    end

    @testset "generate_menu produces distinct plans" begin
        p2 = build_rop_problem(case, DCPPowerModel; count = 3)
        r = generate_menu(p2, HammingMetric(); K = 3, d = 2.0, epsilon = 0.05,
                          optimizer = HiGHS.Optimizer, verbose = false)
        @test length(r) >= 2
        @test length(unique(round.(Int, e.x) for e in r.menu)) == length(r)
        for i in 1:length(r), j in (i+1):length(r)
            @test sum(abs, r[i].x .- r[j].x) >= 2 - 1e-6
        end
    end

    @testset "restoration_schedule is human-readable" begin
        p3 = build_rop_problem(case, DCPPowerModel; count = 3)
        set_optimizer(jump_model(p3), HiGHS.Optimizer); set_silent(jump_model(p3))
        optimize!(jump_model(p3))
        sched = restoration_schedule(p3, feature_map(p3)(value.(solution_vars(p3))))
        @test sched isa Dict
        @test all(1 <= t for t in values(sched))
    end
end
