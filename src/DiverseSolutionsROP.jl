"""
    DiverseSolutionsROP

Adapter: PowerModelsRestoration's Restoration Ordering Problem → `DiversityProblem`.

Verified against PowerModels 0.21.6 / PowerModelsRestoration 0.9.0. Three properties of PMR
that are easy to get wrong, and that this adapter handles:

  1. `ref_extensions` are mandatory — `build_rop` does not add them and fails without them.
  2. `multinetwork` is not a valid `instantiate_model` kwarg; the flag is read from the data.
  3. `replicate_restoration_network(count=T)` yields `T+1` networks: a pre-repair network 0
     plus `T` repair periods. Network 0 is pinned to all-zeros and must NOT be a feature
     column, and the period count is `T`, not `T+1`. Getting this wrong silently shifts
     every τ by one period.
"""
module DiverseSolutionsROP

using DiverseSolutions
using JuMP
using SparseArrays

import PowerModels
import PowerModelsRestoration
import MathOptInterface as MOI

const PM  = PowerModels
const PMR = PowerModelsRestoration

# Indicator variable symbol → its PMR "damage" ref set, as present in a built ROP model. The ref set is PMR's own notion of "this component is a repair
# decision", so selecting on it cannot drift from the package. Every `id` in a damage ref set
# maps to a `VariableRef`; everything else in the `z_*` dict is a fixed constant.
const _INDICATOR_SETS = [(:z_gen,     :gen_damage),
                         (:z_branch,  :branch_damage),
                         (:z_bus,     :bus_damage),
                         (:z_storage, :storage_damage)]

# ref_extensions build_rop depends on. Not added internally; `instantiate_model` fails
# constructing z_bus without them.
const _ROP_REF_EXTENSIONS = [PM.ref_add_on_off_va_bounds!, PMR.ref_add_damaged_components!]

"""
    ROPProblem(pm; sets=_INDICATOR_SETS, redispatch=nothing)

Wraps a built PowerModels ROP model.

Feature space: one `τ` per damaged component, `τ_e` = the repair period in which `e` is
energized, `τ_e ∈ 1..T`.

Relies on the ROP's monotonicity constraints (`constraint_*_energized`: once activated, stays
activated), which make the repair period linear in the indicators,

    τ_e = T + 1 − Σ_n x_{e,n},

over the `T` **repair** periods. A consequence: Hamming distance on `x` equals ℓ₁ distance on
the repair periods τ.

`nw_ids` here are the repair-period networks only. `replicate_restoration_network(count=T)`
also emits a pre-repair network 0, pinned to all-zeros; it is excluded from the feature
columns because it is not a decision period.

`redispatch` is a callable `(rop_problem, τ) -> Vector{Float64}` supplying the outcome map.
Left `nothing` when only generating; `experiments/aupec2026/run.jl` attaches an SOC
redispatch for reporting.
"""
struct ROPProblem{M<:PM.AbstractPowerModel} <: DiversityProblem
    pm         :: M
    x          :: Vector{VariableRef}
    fm         :: FeatureMap
    T          :: Int
    nw_ids     :: Vector{Int}                       # REPAIR periods only, sorted; nw 0 dropped
    items      :: Vector{Tuple{Symbol,Int}}         # feature row → (component type, id)
    redispatch :: Union{Function,Nothing}
end

DiverseSolutions.jump_model(p::ROPProblem)   = p.pm.model
DiverseSolutions.solution_vars(p::ROPProblem) = p.x
DiverseSolutions.feature_map(p::ROPProblem)  = p.fm
DiverseSolutions.sense(::ROPProblem)         = MOI.MAX_SENSE   # objective_max_load_delivered
DiverseSolutions.quality(p::ROPProblem)      = objective_function(p.pm.model)

function DiverseSolutions.evaluate(p::ROPProblem, τ::AbstractVector)
    p.redispatch === nothing && error(
        "No outcome map attached. Construct with `redispatch = (p, τ) -> ...`. " *
        "For the ROP this should fix the component ordering implied by τ and run " *
        "`run_restoration_redispatch`, returning e.g. per-period served load.")
    return p.redispatch(p, τ)
end

"""
    ROPProblem(pm; kwargs...)

Introspects `pm`, collects the indicator variables in a stable order, and builds the feature
map.

Ordering contract: column `j` of `M` corresponds to `x[j]`. Both are built in one
pass here so they cannot drift apart.
"""
function ROPProblem(pm::PM.AbstractPowerModel;
                    sets::Vector{Tuple{Symbol,Symbol}} = _INDICATOR_SETS,
                    redispatch::Union{Function,Nothing} = nothing)

    all_nws = sort(collect(PM.nw_ids(pm)))
    length(all_nws) >= 2 ||
        error("ROP needs ≥2 networks; got $(length(all_nws)). Did replicate_restoration_network run?")

    # Drop the pre-repair network 0: it is the first network id and is pinned to all-zeros by
    # the cardinality constraint (repaired_total == 0). The remaining networks are the T repair
    # periods, indexed 1..T by position.
    nws = all_nws[2:end]
    T   = length(nws)

    # ── discover damaged items via PMR's own damage ref sets ─────────────────
    # Every id in a damage ref set is a VariableRef in every network; selecting on the ref set
    # is PMR's own definition of "repair decision" and cannot drift from it.
    items = Tuple{Symbol,Int}[]
    for (sym, dmgset) in sets
        haskey(PM.var(pm, nws[1]), sym) || continue
        for id in sort(collect(PM.ids(pm, nws[1], dmgset)))
            push!(items, (sym, id))
        end
    end
    isempty(items) && error(
        "No damaged indicators found for sets=$sets. Either nothing is damaged, or the ref " *
        "set names do not match this PowerModelsRestoration version.")

    m = length(items)
    n = m * T

    # ── flatten, and build M in the same pass ────────────────────────────────
    x = Vector{VariableRef}(undef, n)
    Mi, Mj, Mv = Int[], Int[], Float64[]

    col = 0
    for (e, (sym, id)) in enumerate(items)
        for nw in nws
            col += 1
            x[col] = PM.var(pm, nw, sym, id)
            push!(Mi, e); push!(Mj, col); push!(Mv, -1.0)            # τ_e = (T+1) − Σ x
        end
    end

    M  = sparse(Mi, Mj, Mv, m, n)
    b  = fill(float(T + 1), m)
    names = ["$(sym)_$(id)" for (sym, id) in items]

    fm = FeatureMap(M, b; names = names)
    return ROPProblem(pm, x, fm, T, nws, items, redispatch)
end

"""
    DiverseSolutions.build_rop_problem(case, model_type; count, redispatch, kwargs...)

Convenience: replicate → instantiate → wrap.

Deliberately uses `instantiate_model` rather than `run_rop`, because we need the `pm` object to
append cuts to, not just a result dict.

Note this adds a **method to the core's stub**, so users call
`DiverseSolutions.build_rop_problem(...)` (or plain `build_rop_problem` if they
`using DiverseSolutions`). Package extensions cannot export new names, so defining it fresh
here would make it unreachable.
"""
function DiverseSolutions.build_rop_problem(case::Dict{String,<:Any},
                                            model_type::Type{<:PM.AbstractPowerModel};
                                            count::Int = 3,
                                            redispatch::Union{Function,Nothing} = nothing,
                                            sets::Vector{Tuple{Symbol,Symbol}} = _INDICATOR_SETS,
                                            ref_extensions = _ROP_REF_EXTENSIONS,
                                            kwargs...)
    rcase = PMR.replicate_restoration_network(case, count = count)
    # No `multinetwork` kwarg: it is read from the data dict (set by replicate_...), and
    # passing it throws a MethodError. ref_extensions are mandatory.
    pm = PM.instantiate_model(rcase, model_type, PMR.build_rop;
                              ref_extensions = ref_extensions, kwargs...)
    return ROPProblem(pm; sets = sets, redispatch = redispatch)
end

"""
    DiverseSolutions.restoration_schedule(p, τ) -> Dict{Tuple{Symbol,Int},Int}

Human-readable: which component is restored in which period. For the figure.
"""
DiverseSolutions.restoration_schedule(p::ROPProblem, τ::AbstractVector) =
    Dict(p.items[e] => round(Int, τ[e]) for e in eachindex(τ))

end # module
