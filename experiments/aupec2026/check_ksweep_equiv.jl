# Fidelity check for ksweep118.jl's inlined loop.
#
# ksweep118.jl re-implements generate_menu's loop so each plan can be
# checkpointed to disk. If that re-implementation drifts, every number it
# produces is incomparable with the paper's. This runs both on the cheap 5-bus
# case at identical settings and asserts the menus are identical.
#
#     julia --project=. check_ksweep_equiv.jl
include(joinpath(@__DIR__, "run.jl"))
using Statistics

const D_T   = 4.0
const K_T   = 6
const EPS_T = 0.0

c5 = scenario_case5()

# ── reference: the library's own loop ────────────────────────────────────────
p_ref = build_rop_problem(c5, DCPPowerModel; count = 3)
r_ref = generate_menu(p_ref, HammingMetric(); K = K_T, d = D_T, epsilon = EPS_T,
                      optimizer = MIP, verbose = false)

# ── candidate: the loop as inlined in ksweep118.jl ───────────────────────────
p = build_rop_problem(c5, DCPPowerModel; count = 3)
model, x, fm = jump_model(p), solution_vars(p), feature_map(p)
set_optimizer(model, MIP)

optimize!(model)
termination_status(model) == MOI.OPTIMAL || error("base solve failed")
z_star = objective_value(model)
DiverseSolutions.add_quality_band!(p, z_star, EPS_T)

menu, status = MenuEntry[], :budget
for k in 1:K_T
    optimize!(model)
    st = termination_status(model)
    if st in (MOI.INFEASIBLE, MOI.INFEASIBLE_OR_UNBOUNDED)
        global status = :exhausted
        break
    elseif st != MOI.OPTIMAL
        global status = :error
        break
    end
    xv = value.(x)
    push!(menu, MenuEntry(xv, fm(xv), objective_value(model)))
    DiverseSolutions.add_deflation_cut!(p, HammingMetric(), xv, menu[end].τ, D_T)
end

# ── compare ──────────────────────────────────────────────────────────────────
ok = true
same(a, b, what) = (a == b || (isa(a, Number) && isapprox(a, b; atol = 1e-9))) ?
    true : (global ok = false; println("  MISMATCH $what: $a vs $b"); false)

println("\n=== generate_menu vs inlined loop (case5, d=$D_T, K=$K_T, eps=$EPS_T) ===")
same(length(r_ref), length(menu), "menu length")
same(r_ref.status, status, "status")
same(r_ref.z_star, z_star, "z*")
for i in 1:min(length(r_ref), length(menu))
    same(round.(Int, r_ref[i].τ), round.(Int, menu[i].τ), "plan $i τ")
    same(round(r_ref[i].q, digits = 9), round(menu[i].q, digits = 9), "plan $i q")
end

println(ok ? "\nEQUIVALENT — ksweep118's loop reproduces generate_menu exactly." :
             "\nDIVERGENT — ksweep118 results are NOT comparable to the paper's.")
exit(ok ? 0 : 1)
