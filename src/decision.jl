# Qualitative press-perturbation management actions, `CLDDecisionProblem`,
# `EcologicalInterfaces` adapter verbs, and weak-dependency entry points for
# `DecisionAnalysis` (`ext/CausalLoopDiagramsDecisionAnalysisExt.jl`).
#
# A causal loop diagram read as a signed Jacobian `J` (entry `J[target, source]` for link
# `source -> target`, following `SignPattern`) predicts equilibrium shifts `Delta x = -J^-1 p`
# under sustained press perturbations `p` (Bender et al. 1984; Dambacher et al. 2003;
# Melbourne-Thomas et al. 2012). Drawing sign-consistent community matrices with a fixed
# per-draw layout from `rng` aligns common random numbers (CRN) across competing press and
# structural interventions.

# ==============================================================================
# 1. Management actions (<: EcologicalInterfaces.AbstractEcologicalAction)
# ==============================================================================

function _validate_cost(cost::Real)
    c = Float64(cost)
    (isfinite(c) && c >= 0.0) ||
        throw(ArgumentError("action cost must be finite and nonnegative, got $(cost)"))
    return c
end

"""
    PressAction(factor::Symbol, magnitude::Real = 1.0; cost = 0.0)
    PressAction(factor::Symbol, polarity::Polarity; magnitude = 1.0, cost = 0.0)
    PressAction(presses::AbstractVector{<:Pair{Symbol,<:Real}}; cost = 0.0)
    PressAction(presses::NamedTuple; cost = 0.0)

A sustained (press) perturbation applied to one or more factors of a
[`CausalLoopDiagram`](@ref), subtyping `EcologicalInterfaces.AbstractEcologicalAction`.

A positive magnitude represents a sustained input increasing a factor's growth rate (for
example habitat supplementation or stocking), whereas a negative magnitude represents a
sustained removal or suppression (for example harvesting, culling, or pathogen control).
When given a [`Polarity`](@ref), only definite polarities ([`POSITIVE`](@ref),
[`NEGATIVE`](@ref), [`NO_EFFECT`](@ref)) are accepted. `cost` records a nonnegative
management cost carried through to [`outcome`](@ref outcome(::CLDSimulation)).

```jldoctest
julia> a = PressAction(:V, 1.0; cost = 0.15)
PressAction(:V => 1.0, cost = 0.15)

julia> PressAction(:P, NEGATIVE; magnitude = 2.0)
PressAction(:P => -2.0)
```
"""
struct PressAction <: AbstractEcologicalAction
    presses::Vector{Pair{Symbol, Float64}}
    cost::Float64

    function PressAction(presses::AbstractVector{<:Pair{Symbol, <:Real}}; cost::Real = 0.0)
        isempty(presses) &&
            throw(ArgumentError("PressAction requires at least one factor => magnitude pair"))
        c = _validate_cost(cost)
        seen = Set{Symbol}()
        out = Pair{Symbol, Float64}[]
        sizehint!(out, length(presses))
        for p in presses
            f = first(p)
            m = Float64(last(p))
            isfinite(m) ||
                throw(ArgumentError("press magnitude for $(repr(f)) must be finite, got $(last(p))"))
            f in seen &&
                throw(ArgumentError("duplicate factor $(repr(f)) in PressAction"))
            push!(seen, f)
            push!(out, f => m)
        end
        return new(out, c)
    end
end

function PressAction(factor::Symbol, magnitude::Real = 1.0; cost::Real = 0.0)
    return PressAction([factor => Float64(magnitude)]; cost = cost)
end

function PressAction(factor::Symbol, p::Polarity; magnitude::Real = 1.0, cost::Real = 0.0)
    is_definite_sign(p) ||
        throw(
        ArgumentError(
            "PressAction polarity must be definite (POSITIVE, NEGATIVE or " *
                "NO_EFFECT); got $(polarity_name(p))"
        )
    )
    mag = abs(Float64(magnitude))
    isfinite(mag) ||
        throw(ArgumentError("press magnitude must be finite, got $(magnitude)"))
    signed = p == POSITIVE ? mag : (p == NEGATIVE ? -mag : 0.0)
    return PressAction([factor => signed]; cost = cost)
end

function PressAction(presses::NamedTuple; cost::Real = 0.0)
    return PressAction([Symbol(k) => Float64(v) for (k, v) in pairs(presses)]; cost = cost)
end

function Base.:(==)(a::PressAction, b::PressAction)
    return a.presses == b.presses && a.cost == b.cost
end

function Base.hash(a::PressAction, h::UInt)
    return hash(a.cost, hash(a.presses, hash(:PressAction, h)))
end

function Base.show(io::IO, a::PressAction)
    print(io, "PressAction(")
    if length(a.presses) == 1
        p = only(a.presses)
        print(io, repr(first(p)), " => ", last(p))
    else
        print(
            io, "[", join(["$(repr(first(p))) => $(last(p))" for p in a.presses], ", "),
            "]"
        )
    end
    a.cost == 0.0 || print(io, ", cost = ", a.cost)
    print(io, ")")
    return nothing
end

const _LINK_OPERATIONS = (:add, :remove, :set_polarity, :reverse)

"""
    LinkIntervention(source::Symbol, target::Symbol, operation::Symbol;
                     polarity = nothing, delay = false, cost = 0.0)
    LinkIntervention(source::Symbol, target::Symbol, polarity::Polarity;
                     delay = false, cost = 0.0)

A structural management intervention on the causal link `source -> target` of a
[`CausalLoopDiagram`](@ref), subtyping `EcologicalInterfaces.AbstractEcologicalAction`.

Supported `operation` values:

  - `:add`: add a new link `source -> target` with `polarity` (required) and `delay`,
    keeping any existing parallel links.
  - `:remove`: remove all links from `source` to `target` (preserving the factor set).
  - `:set_polarity`: replace any links from `source` to `target` with a single link of
    `polarity` (required), or add it if absent. The positional polarity constructor is a
    shorthand for this operation.
  - `:reverse`: negate the polarity (`-p`) of every existing link from `source` to `target`.

Both `source` and `target` must exist in the diagram when applied via
[`apply_action`](@ref apply_action(::CLDDecisionProblem, ::LinkIntervention)), otherwise
[`UnknownFactorError`](@ref) is thrown.

```jldoctest
julia> LinkIntervention(:V, :P, :remove; cost = 0.2)
LinkIntervention(:V -> :P, :remove, cost = 0.2)

julia> LinkIntervention(:V, :P, NEGATIVE)
LinkIntervention(:V -> :P, :set_polarity, -, delay = false)
```
"""
struct LinkIntervention <: AbstractEcologicalAction
    source::Symbol
    target::Symbol
    operation::Symbol
    polarity::Union{Nothing, Polarity}
    delay::Bool
    cost::Float64

    function LinkIntervention(
            source::Symbol, target::Symbol, operation::Symbol;
            polarity::Union{Nothing, Polarity} = nothing,
            delay::Bool = false, cost::Real = 0.0
        )
        operation in _LINK_OPERATIONS ||
            throw(
            ArgumentError(
                "LinkIntervention operation must be one of " *
                    "$(_LINK_OPERATIONS); got $(repr(operation))"
            )
        )
        if operation === :add || operation === :set_polarity
            polarity === nothing &&
                throw(
                ArgumentError(
                    "LinkIntervention operation $(repr(operation)) " *
                        "requires a `polarity` keyword argument"
                )
            )
        else
            polarity === nothing ||
                throw(
                ArgumentError(
                    "LinkIntervention operation $(repr(operation)) does " *
                        "not accept a `polarity` argument"
                )
            )
        end
        return new(source, target, operation, polarity, delay, _validate_cost(cost))
    end
end

function LinkIntervention(
        source::Symbol, target::Symbol, polarity::Polarity;
        delay::Bool = false, cost::Real = 0.0
    )
    return LinkIntervention(
        source, target, :set_polarity; polarity = polarity, delay = delay,
        cost = cost
    )
end

function Base.:(==)(a::LinkIntervention, b::LinkIntervention)
    return a.source == b.source && a.target == b.target && a.operation == b.operation &&
        a.polarity == b.polarity && a.delay == b.delay && a.cost == b.cost
end

function Base.hash(a::LinkIntervention, h::UInt)
    return hash(
        a.cost,
        hash(
            a.delay,
            hash(
                a.polarity,
                hash(
                    a.operation,
                    hash(a.target, hash(a.source, hash(:LinkIntervention, h)))
                )
            )
        )
    )
end

function Base.show(io::IO, a::LinkIntervention)
    print(
        io, "LinkIntervention(", repr(a.source), " -> ", repr(a.target), ", ",
        repr(a.operation)
    )
    if a.polarity !== nothing
        print(io, ", ", polarity_symbol(a.polarity), ", delay = ", a.delay)
    end
    a.cost == 0.0 || print(io, ", cost = ", a.cost)
    print(io, ")")
    return nothing
end

"""
    ResolveEdgeUncertainty(source::Symbol, target::Symbol, polarity::Polarity; cost = 0.0)

Resolve an uncertain (for example [`INDETERMINATE`](@ref), [`NONNEGATIVE`](@ref), or
[`NONPOSITIVE`](@ref)) causal link `source -> target` to a definite [`Polarity`](@ref)
([`POSITIVE`](@ref), [`NEGATIVE`](@ref), or [`NO_EFFECT`](@ref)), subtyping
`EcologicalInterfaces.AbstractEcologicalAction`.

Applying `ResolveEdgeUncertainty` via
[`apply_action`](@ref apply_action(::CLDDecisionProblem, ::ResolveEdgeUncertainty))
replaces the link `source -> target` with the definite sign `polarity` and removes any
prior numeric edge-weight override on that edge.

```jldoctest
julia> ResolveEdgeUncertainty(:V, :P, NEGATIVE; cost = 0.1)
ResolveEdgeUncertainty(:V -> :P, -, cost = 0.1)
```
"""
struct ResolveEdgeUncertainty <: AbstractEcologicalAction
    source::Symbol
    target::Symbol
    polarity::Polarity
    cost::Float64

    function ResolveEdgeUncertainty(
            source::Symbol, target::Symbol, polarity::Polarity;
            cost::Real = 0.0
        )
        is_definite_sign(polarity) ||
            throw(
            ArgumentError(
                "ResolveEdgeUncertainty requires a definite polarity " *
                    "(POSITIVE, NEGATIVE or NO_EFFECT); got " *
                    "$(polarity_name(polarity))"
            )
        )
        return new(source, target, polarity, _validate_cost(cost))
    end
end

function Base.:(==)(a::ResolveEdgeUncertainty, b::ResolveEdgeUncertainty)
    return a.source == b.source && a.target == b.target && a.polarity == b.polarity &&
        a.cost == b.cost
end

function Base.hash(a::ResolveEdgeUncertainty, h::UInt)
    return hash(
        a.cost,
        hash(
            a.polarity,
            hash(a.target, hash(a.source, hash(:ResolveEdgeUncertainty, h)))
        )
    )
end

function Base.show(io::IO, a::ResolveEdgeUncertainty)
    print(
        io, "ResolveEdgeUncertainty(", repr(a.source), " -> ", repr(a.target), ", ",
        polarity_symbol(a.polarity)
    )
    a.cost == 0.0 || print(io, ", cost = ", a.cost)
    print(io, ")")
    return nothing
end

"""
    CompositeCLDAction(actions; cost = 0.0)

Compose a sequence of `EcologicalInterfaces.AbstractEcologicalAction` interventions (for
example a [`LinkIntervention`](@ref) followed by a [`PressAction`](@ref)) applied left to
right. Any extra `cost` is added to the costs of the constituent actions.

```jldoctest
julia> act = CompositeCLDAction([LinkIntervention(:V, :P, :remove), PressAction(:V, 1.0)])
CompositeCLDAction(2 actions)
```
"""
struct CompositeCLDAction <: AbstractEcologicalAction
    actions::Vector{AbstractEcologicalAction}
    cost::Float64

    function CompositeCLDAction(
            actions::AbstractVector{<:AbstractEcologicalAction};
            cost::Real = 0.0
        )
        return new(AbstractEcologicalAction[a for a in actions], _validate_cost(cost))
    end
end

function CompositeCLDAction(
        actions::Tuple{Vararg{AbstractEcologicalAction}};
        cost::Real = 0.0
    )
    return CompositeCLDAction(AbstractEcologicalAction[actions...]; cost = cost)
end

function Base.:(==)(a::CompositeCLDAction, b::CompositeCLDAction)
    return a.actions == b.actions && a.cost == b.cost
end

function Base.hash(a::CompositeCLDAction, h::UInt)
    return hash(a.cost, hash(a.actions, hash(:CompositeCLDAction, h)))
end

function Base.show(io::IO, a::CompositeCLDAction)
    print(
        io, "CompositeCLDAction(", length(a.actions), " action",
        length(a.actions) == 1 ? "" : "s"
    )
    a.cost == 0.0 || print(io, ", cost = ", a.cost)
    print(io, ")")
    return nothing
end

# ==============================================================================
# 2. Structural helpers on CausalLoopDiagram (pure, preserving factor order)
# ==============================================================================

"""
    indeterminate_edges(cld::AbstractCausalLoopDiagram) -> Vector{Tuple{Symbol,Symbol}}

Return all ordered `(source, target)` factor pairs whose net [`link_polarity`](@ref) in
`cld` (after summing any parallel links) is [`INDETERMINATE`](@ref), in factor-id order.
"""
function indeterminate_edges(cld::AbstractCausalLoopDiagram)
    fnames = factor_names(cld)
    P = polarity_matrix(cld)
    n = length(fnames)
    out = Tuple{Symbol, Symbol}[]
    for i in 1:n, j in 1:n
        P[i, j] == INDETERMINATE && push!(out, (fnames[i], fnames[j]))
    end
    return out
end

function _copy_cld(cld::AbstractCausalLoopDiagram)
    out = CausalLoopDiagram()
    for f in factor_names(cld)
        add_factor!(out, f)
    end
    for row in link_table(cld)
        add_link!(out, row.source, row.target, row.polarity; delay = row.delay)
    end
    return out
end

function _require_edge_factors(cld::AbstractCausalLoopDiagram, src::Symbol, dst::Symbol)
    has_factor(cld, src) || throw(UnknownFactorError(src, factor_names(cld)))
    has_factor(cld, dst) || throw(UnknownFactorError(dst, factor_names(cld)))
    return nothing
end

function _add_edge_pure(
        cld::CausalLoopDiagram, src::Symbol, dst::Symbol, pol::Polarity;
        delay::Bool = false
    )
    _require_edge_factors(cld, src, dst)
    out = _copy_cld(cld)
    add_link!(out, src, dst, pol; delay = delay)
    return out
end

function _remove_edge_pure(cld::CausalLoopDiagram, src::Symbol, dst::Symbol)
    _require_edge_factors(cld, src, dst)
    out = CausalLoopDiagram()
    for f in factor_names(cld)
        add_factor!(out, f)
    end
    for row in link_table(cld)
        (row.source == src && row.target == dst) && continue
        add_link!(out, row.source, row.target, row.polarity; delay = row.delay)
    end
    return out
end

function _set_edge_polarity_pure(
        cld::CausalLoopDiagram, src::Symbol, dst::Symbol,
        pol::Polarity; delay::Union{Nothing, Bool} = nothing
    )
    _require_edge_factors(cld, src, dst)
    existing_delay = false
    out = CausalLoopDiagram()
    for f in factor_names(cld)
        add_factor!(out, f)
    end
    for row in link_table(cld)
        if row.source == src && row.target == dst
            existing_delay |= row.delay
            continue
        end
        add_link!(out, row.source, row.target, row.polarity; delay = row.delay)
    end
    dflag = delay === nothing ? existing_delay : delay
    add_link!(out, src, dst, pol; delay = dflag)
    return out
end

function _reverse_edge_pure(cld::CausalLoopDiagram, src::Symbol, dst::Symbol)
    _require_edge_factors(cld, src, dst)
    has_link(cld, src, dst) ||
        throw(
        ArgumentError(
            "cannot reverse link $(repr(src)) -> $(repr(dst)): no such " *
                "link exists in the diagram"
        )
    )
    out = CausalLoopDiagram()
    for f in factor_names(cld)
        add_factor!(out, f)
    end
    for row in link_table(cld)
        pol = (row.source == src && row.target == dst) ? -row.polarity : row.polarity
        add_link!(out, row.source, row.target, pol; delay = row.delay)
    end
    return out
end

function _parse_polarity_value(v)
    v isa Polarity && return v
    if v isa Symbol
        v === :positive && return POSITIVE
        v === :negative && return NEGATIVE
        v === :no_effect && return NO_EFFECT
        v === :indeterminate && return INDETERMINATE
        v === :nonnegative && return NONNEGATIVE
        v === :nonpositive && return NONPOSITIVE
        throw(ArgumentError("unknown polarity symbol $(repr(v))"))
    elseif v isa Real
        isfinite(v) || throw(ArgumentError("polarity value must be finite, got $(v)"))
        return v > 0 ? POSITIVE : (v < 0 ? NEGATIVE : NO_EFFECT)
    end
    return throw(ArgumentError("cannot interpret $(typeof(v)) as a Polarity or sign"))
end

function _normalize_targets(cld::CausalLoopDiagram, target, targets)
    target !== nothing && targets !== nothing &&
        throw(ArgumentError("specify at most one of `target` or `targets`"))
    fnames = factor_names(cld)
    out = Pair{Symbol, Float64}[]
    if target !== nothing
        t = Symbol(target)
        has_factor(cld, t) || throw(UnknownFactorError(t, fnames))
        push!(out, t => 1.0)
        return out
    elseif targets === nothing
        return [f => 1.0 for f in fnames]
    end

    if targets isa Symbol
        has_factor(cld, targets) || throw(UnknownFactorError(targets, fnames))
        push!(out, targets => 1.0)
    elseif targets isa NamedTuple || targets isa AbstractDict
        for (k, v) in pairs(targets)
            sym = Symbol(k)
            has_factor(cld, sym) || throw(UnknownFactorError(sym, fnames))
            w = Float64(v)
            isfinite(w) ||
                throw(ArgumentError("target weight for $(repr(sym)) must be finite"))
            push!(out, sym => w)
        end
    else
        for item in targets
            if item isa Pair
                sym = Symbol(first(item))
                w = Float64(last(item))
                has_factor(cld, sym) || throw(UnknownFactorError(sym, fnames))
                isfinite(w) ||
                    throw(ArgumentError("target weight for $(repr(sym)) must be finite"))
                push!(out, sym => w)
            else
                sym = Symbol(item)
                has_factor(cld, sym) || throw(UnknownFactorError(sym, fnames))
                push!(out, sym => 1.0)
            end
        end
    end
    isempty(out) && throw(ArgumentError("targets must contain at least one factor"))
    allunique(first.(out)) ||
        throw(ArgumentError("targets must not repeat factors: $(first.(out))"))
    return out
end

function _normalize_press(cld::CausalLoopDiagram, press)
    fnames = factor_names(cld)
    acc = OrderedDict{Symbol, Float64}()
    if press isa PressAction
        for (f, m) in press.presses
            has_factor(cld, f) || throw(UnknownFactorError(f, fnames))
            acc[f] = get(acc, f, 0.0) + m
        end
    elseif press isa NamedTuple || press isa AbstractDict
        for (k, v) in pairs(press)
            f = Symbol(k)
            has_factor(cld, f) || throw(UnknownFactorError(f, fnames))
            m = Float64(v)
            isfinite(m) ||
                throw(ArgumentError("press magnitude for $(repr(f)) must be finite"))
            acc[f] = get(acc, f, 0.0) + m
        end
    else
        for item in press
            item isa Pair ||
                throw(
                ArgumentError(
                    "press entries must be `factor => magnitude` pairs; " *
                        "got $(typeof(item))"
                )
            )
            f = Symbol(first(item))
            has_factor(cld, f) || throw(UnknownFactorError(f, fnames))
            m = Float64(last(item))
            isfinite(m) ||
                throw(ArgumentError("press magnitude for $(repr(f)) must be finite"))
            acc[f] = get(acc, f, 0.0) + m
        end
    end
    return Pair{Symbol, Float64}[f => m for (f, m) in acc]
end

function _normalize_edge_weights(cld::CausalLoopDiagram, ew)
    out = Dict{Tuple{Symbol, Symbol}, Float64}()
    for (k, v) in pairs(ew)
        (k isa Tuple{Symbol, Symbol}) ||
            throw(
            ArgumentError(
                "edge_weights keys must be `(source, target)` tuples of " *
                    "Symbols; got $(repr(k))"
            )
        )
        _require_edge_factors(cld, k[1], k[2])
        w = Float64(v)
        isfinite(w) ||
            throw(ArgumentError("edge weight for $(k) must be finite, got $(v)"))
        out[k] = w
    end
    return out
end

function _normalize_edge_param_map(cld::CausalLoopDiagram, mp)
    out = Dict{Symbol, Tuple{Symbol, Symbol}}()
    for (k, v) in pairs(mp)
        sym = Symbol(k)
        (v isa Tuple{Symbol, Symbol}) ||
            throw(
            ArgumentError(
                "edge parameter $(repr(sym)) must map to a " *
                    "`(source, target)` tuple of Symbols; got $(repr(v))"
            )
        )
        _require_edge_factors(cld, v[1], v[2])
        out[sym] = v
    end
    return out
end

# ==============================================================================
# 3. CLDDecisionProblem and CLDSimulation
# ==============================================================================

"""
    CLDDecisionProblem(cld::AbstractCausalLoopDiagram;
                       target = nothing, targets = nothing, press = Pair{Symbol,Float64}[],
                       samples = 500, self_regulation = :all_negative,
                       self_regulation_scale = 1.0, collapse = true, response_clip = 10.0,
                       edge_weights = Dict(), edge_sign_params = Dict(),
                       edge_weight_params = Dict(), edge_params = Dict(),
                       action_cost = 0.0)

Immutable qualitative-modelling decision scenario wrapping a [`CausalLoopDiagram`](@ref)
for press-perturbation and structural management analysis through `EcologicalInterfaces`
(`with_parameters`, `apply_action`, `simulate`, `outcome`) and `DecisionAnalysis`.

  - `target` / `targets`: conserved or managed target factor(s) and signed weights (default:
    equal weight `1.0` on every factor). Positive weight rewards an increase in that factor;
    negative weight rewards a decrease (for example pest or pathogen suppression).
  - `press`: baseline sustained press perturbation vector (default empty).
  - `samples`: number of sign-consistent Jacobian matrices drawn per [`simulate`](@ref) call
    (QPress-style Monte Carlo sampling with fixed-layout common random numbers).
  - `self_regulation`: `:all_negative` (default, adding negative self-regulation to factors
    without a drawn self-link, as in [`SignPattern`](@ref)) or `:as_drawn`.
  - `self_regulation_scale`: positive scale factor on implicit negative self-regulation
    entries (default `1.0`).
  - `collapse`: if `true` (default), collapses time lags via [`collapse_lags`](@ref) before
    qualitative equilibrium analysis.
  - `response_clip`: symmetric finite clip bound on raw equilibrium shift magnitudes
    `-J^-1 p` when computing `mean_response` and `median_response` (default `10.0`).
  - `edge_weights`: optional `Dict((source, target) => weight)` fixing specific signed
    Jacobian entries `J[target, source]`.
  - `edge_sign_params`, `edge_weight_params`, `edge_params`: mappings from parameter names
    in draws `θ` passed to [`with_parameters`](@ref) to `(source, target)` links. Entries in
    `edge_sign_params` resolve link polarities while leaving magnitudes to Monte Carlo
    sampling; entries in `edge_weight_params` set exact signed weights; entries in
    `edge_params` resolve signs for `Polarity`/`Symbol`/`Integer` values and set weights for
    floating-point values.
  - `action_cost`: accumulated nonnegative management cost (default `0.0`).
"""
struct CLDDecisionProblem
    diagram::CausalLoopDiagram
    targets::Vector{Pair{Symbol, Float64}}
    press::Vector{Pair{Symbol, Float64}}
    samples::Int
    self_regulation::Symbol
    self_regulation_scale::Float64
    collapse::Bool
    response_clip::Float64
    edge_weights::Dict{Tuple{Symbol, Symbol}, Float64}
    edge_sign_params::Dict{Symbol, Tuple{Symbol, Symbol}}
    edge_weight_params::Dict{Symbol, Tuple{Symbol, Symbol}}
    edge_params::Dict{Symbol, Tuple{Symbol, Symbol}}
    action_cost::Float64

    function CLDDecisionProblem(
            diagram::CausalLoopDiagram,
            targets::Vector{Pair{Symbol, Float64}},
            press::Vector{Pair{Symbol, Float64}}, samples::Int,
            self_regulation::Symbol, self_regulation_scale::Float64,
            collapse::Bool, response_clip::Float64,
            edge_weights::Dict{Tuple{Symbol, Symbol}, Float64},
            edge_sign_params::Dict{Symbol, Tuple{Symbol, Symbol}},
            edge_weight_params::Dict{Symbol, Tuple{Symbol, Symbol}},
            edge_params::Dict{Symbol, Tuple{Symbol, Symbol}},
            action_cost::Float64
        )
        nfactors(diagram) >= 1 ||
            throw(ArgumentError("CLDDecisionProblem requires a diagram with at least one factor"))
        samples >= 1 || throw(ArgumentError("samples must be at least 1, got $(samples)"))
        self_regulation in (:all_negative, :as_drawn) ||
            throw(
            ArgumentError(
                "self_regulation must be :all_negative or :as_drawn, got " *
                    "$(repr(self_regulation))"
            )
        )
        (isfinite(self_regulation_scale) && self_regulation_scale > 0.0) ||
            throw(
            ArgumentError(
                "self_regulation_scale must be positive and finite, got " *
                    "$(self_regulation_scale)"
            )
        )
        (isfinite(response_clip) && response_clip > 0.0) ||
            throw(
            ArgumentError(
                "response_clip must be positive and finite, got " *
                    "$(response_clip)"
            )
        )
        _validate_cost(action_cost)
        return new(
            diagram, targets, press, samples, self_regulation,
            self_regulation_scale, collapse, response_clip, edge_weights,
            edge_sign_params, edge_weight_params, edge_params, action_cost
        )
    end
end

function CLDDecisionProblem(
        cld::AbstractCausalLoopDiagram; target = nothing, targets = nothing,
        press = Pair{Symbol, Float64}[], samples::Integer = 500,
        self_regulation::Symbol = :all_negative,
        self_regulation_scale::Real = 1.0, collapse::Bool = true,
        response_clip::Real = 10.0,
        edge_weights = Dict{Tuple{Symbol, Symbol}, Float64}(),
        edge_sign_params = Dict{Symbol, Tuple{Symbol, Symbol}}(),
        edge_weight_params = Dict{Symbol, Tuple{Symbol, Symbol}}(),
        edge_params = Dict{Symbol, Tuple{Symbol, Symbol}}(),
        action_cost::Real = 0.0
    )
    d = collapse ? collapse_lags(cld) : _copy_cld(cld)
    nfactors(d) >= 1 ||
        throw(ArgumentError("CLDDecisionProblem requires a diagram with at least one factor"))
    tvec = _normalize_targets(d, target, targets)
    pvec = _normalize_press(d, press)
    ew = _normalize_edge_weights(d, edge_weights)
    esp = _normalize_edge_param_map(d, edge_sign_params)
    ewp = _normalize_edge_param_map(d, edge_weight_params)
    ep = _normalize_edge_param_map(d, edge_params)
    return CLDDecisionProblem(
        d, tvec, pvec, Int(samples), self_regulation,
        Float64(self_regulation_scale), collapse,
        Float64(response_clip), ew, esp, ewp, ep,
        _validate_cost(action_cost)
    )
end

function Base.show(io::IO, prob::CLDDecisionProblem)
    print(
        io, "CLDDecisionProblem(", nfactors(prob.diagram), " factors, ",
        nlinks(prob.diagram), " links, ", length(indeterminate_edges(prob.diagram)),
        " indeterminate, samples = ", prob.samples, ")"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", prob::CLDDecisionProblem)
    println(
        io, "CLDDecisionProblem with ", nfactors(prob.diagram), " factors and ",
        nlinks(prob.diagram), " links"
    )
    println(
        io, "  targets: ",
        join(["$(first(p)) => $(last(p))" for p in prob.targets], ", ")
    )
    if !isempty(prob.press)
        println(
            io, "  press: ",
            join(["$(first(p)) => $(last(p))" for p in prob.press], ", ")
        )
    end
    println(
        io, "  samples: ", prob.samples, ", self_regulation: ", prob.self_regulation,
        ", indeterminate_edges: ", length(indeterminate_edges(prob.diagram)),
        ", action_cost: ", prob.action_cost
    )
    return nothing
end

"""
    CLDSimulation

Result of simulating a [`CLDDecisionProblem`](@ref) via
[`simulate`](@ref simulate(::CLDDecisionProblem)).

Stores ensemble stability (`n_stable`, `stability`), target objective sign probabilities
(`positive_probability`, `negative_probability`, `zero_probability`, `net_response_sign`,
`determinacy`), clipped target response magnitudes (`mean_response`, `median_response`),
per-factor press summaries (`factor_names`, `factor_pos_prob`, `factor_neg_prob`,
`factor_mean_response`), structural counts (`indeterminate_links`, `n_links`), and
`action_cost`.
"""
struct CLDSimulation
    factor_names::Vector{Symbol}
    targets::Vector{Pair{Symbol, Float64}}
    press::Vector{Pair{Symbol, Float64}}
    samples::Int
    n_stable::Int
    stability::Float64
    positive_probability::Float64
    negative_probability::Float64
    zero_probability::Float64
    net_response_sign::Float64
    determinacy::Float64
    mean_response::Float64
    median_response::Float64
    factor_pos_prob::Vector{Float64}
    factor_neg_prob::Vector{Float64}
    factor_mean_response::Vector{Float64}
    indeterminate_links::Int
    n_links::Int
    action_cost::Float64
end

function Base.show(io::IO, s::CLDSimulation)
    print(
        io, "CLDSimulation(stable = ", s.n_stable, "/", s.samples, ", net_sign = ",
        round(s.net_response_sign; digits = 4), ", indeterminate = ",
        s.indeterminate_links, ")"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", s::CLDSimulation)
    println(
        io, "CLDSimulation (", s.n_stable, "/", s.samples, " stable, ",
        round(100 * s.stability; digits = 1), "%)"
    )
    println(
        io, "  net_response_sign: ", round(s.net_response_sign; digits = 4),
        " (P(+) = ", round(s.positive_probability; digits = 4), ", P(-) = ",
        round(s.negative_probability; digits = 4), ", determinacy = ",
        round(s.determinacy; digits = 4), ")"
    )
    println(
        io, "  mean_response: ", round(s.mean_response; digits = 4),
        ", median_response: ", round(s.median_response; digits = 4)
    )
    println(
        io, "  indeterminate_links: ", s.indeterminate_links, ", action_cost: ",
        s.action_cost
    )
    return nothing
end

# ==============================================================================
# 4. EcologicalInterfaces adapter verbs
# ==============================================================================

function _match_auto_edge_key(cld::CausalLoopDiagram, key::Symbol)
    s = String(key)
    for sep in ("_to_", "__")
        parts_str = split(s, sep)
        if length(parts_str) == 2
            src = Symbol(parts_str[1])
            dst = Symbol(parts_str[2])
            if has_factor(cld, src) && has_factor(cld, dst)
                return (src, dst)
            end
        end
    end
    return nothing
end

function _apply_edge_sign_override(
        d::CausalLoopDiagram,
        ew::Dict{Tuple{Symbol, Symbol}, Float64},
        edge::Tuple{Symbol, Symbol}, val
    )
    pol = _parse_polarity_value(val)
    d2 = _set_edge_polarity_pure(d, edge[1], edge[2], pol)
    delete!(ew, edge)
    return d2
end

function _apply_edge_weight_override(
        d::CausalLoopDiagram,
        ew::Dict{Tuple{Symbol, Symbol}, Float64},
        edge::Tuple{Symbol, Symbol}, val
    )
    w = Float64(val)
    isfinite(w) ||
        throw(ArgumentError("edge weight for $(edge) must be finite, got $(val)"))
    pol = w > 0.0 ? POSITIVE : (w < 0.0 ? NEGATIVE : NO_EFFECT)
    d2 = _set_edge_polarity_pure(d, edge[1], edge[2], pol)
    ew[edge] = w
    return d2
end

function _clone_problem(
        prob::CLDDecisionProblem; diagram = prob.diagram,
        targets = prob.targets, press = prob.press, samples = prob.samples,
        self_regulation = prob.self_regulation,
        self_regulation_scale = prob.self_regulation_scale,
        collapse = prob.collapse, response_clip = prob.response_clip,
        edge_weights = prob.edge_weights,
        edge_sign_params = prob.edge_sign_params,
        edge_weight_params = prob.edge_weight_params,
        edge_params = prob.edge_params, action_cost = prob.action_cost
    )
    return CLDDecisionProblem(
        diagram, copy(targets), copy(press), samples,
        self_regulation, self_regulation_scale, collapse,
        response_clip, copy(edge_weights), copy(edge_sign_params),
        copy(edge_weight_params), copy(edge_params), action_cost
    )
end

EcologicalInterfaces.with_parameters(prob::CLDDecisionProblem, ::Nothing) = prob

"""
    with_parameters(prob::CLDDecisionProblem, θ::NamedTuple) -> CLDDecisionProblem

Return a new [`CLDDecisionProblem`](@ref) with uncertain causal link polarities, signed
interaction weights, or simulation parameters updated from the draw `θ`. Does not mutate
`prob`.

Recognised keys in `θ`:

  - Any key registered in `prob.edge_sign_params` (sets the edge's [`Polarity`](@ref) while
    leaving its magnitude to Monte Carlo sampling).
  - Any key registered in `prob.edge_weight_params` (fixes `J[target, source]` to the
    numeric value and updates the diagram's link polarity to match its sign).
  - Any key registered in `prob.edge_params` (`Polarity`, `Symbol`, or `Integer` resolves
    the sign; floating-point values fix the signed weight).
  - `:Src_to_Dst` or `:Src__Dst` when both `:Src` and `:Dst` are factors of `prob.diagram`.
  - `:edge_signs` / `:edge_weights` mappings of `(source, target) => value`.
  - `:self_regulation` (`:all_negative`, `:as_drawn`, or a positive numeric scale),
    `:self_regulation_scale`, `:press_scale`, and `:samples`.
"""
function EcologicalInterfaces.with_parameters(prob::CLDDecisionProblem, θ::NamedTuple)
    isempty(θ) && return prob
    d = _copy_cld(prob.diagram)
    ew = copy(prob.edge_weights)
    press_vec = copy(prob.press)
    samples = prob.samples
    sr = prob.self_regulation
    sr_scale = prob.self_regulation_scale

    for (k, v) in pairs(θ)
        if haskey(prob.edge_sign_params, k)
            d = _apply_edge_sign_override(d, ew, prob.edge_sign_params[k], v)
        elseif haskey(prob.edge_weight_params, k)
            d = _apply_edge_weight_override(d, ew, prob.edge_weight_params[k], v)
        elseif haskey(prob.edge_params, k)
            edge = prob.edge_params[k]
            if v isa AbstractFloat
                d = _apply_edge_weight_override(d, ew, edge, v)
            else
                d = _apply_edge_sign_override(d, ew, edge, v)
            end
        elseif k === :edge_signs
            for (edge, sv) in pairs(v)
                d = _apply_edge_sign_override(d, ew, edge, sv)
            end
        elseif k === :edge_weights
            for (edge, wv) in pairs(v)
                d = _apply_edge_weight_override(d, ew, edge, wv)
            end
        elseif k === :self_regulation
            if v isa Symbol
                sr = v
            elseif v isa Real
                sr_scale = Float64(v)
            else
                throw(
                    ArgumentError(
                        "self_regulation parameter must be a Symbol or " *
                            "positive Real, got $(typeof(v))"
                    )
                )
            end
        elseif k === :self_regulation_scale
            sr_scale = Float64(v)
        elseif k === :press_scale
            ps = Float64(v)
            isfinite(ps) ||
                throw(ArgumentError("press_scale must be finite, got $(v)"))
            press_vec = Pair{Symbol, Float64}[f => m * ps for (f, m) in press_vec]
        elseif k === :samples
            samples = Int(v)
        else
            auto_edge = _match_auto_edge_key(d, k)
            if auto_edge !== nothing
                if v isa AbstractFloat
                    d = _apply_edge_weight_override(d, ew, auto_edge, v)
                else
                    d = _apply_edge_sign_override(d, ew, auto_edge, v)
                end
            else
                throw(ArgumentError("unknown CLDDecisionProblem parameter $(repr(k))"))
            end
        end
    end

    return _clone_problem(
        prob; diagram = d, press = press_vec, samples = samples,
        self_regulation = sr, self_regulation_scale = sr_scale,
        edge_weights = ew
    )
end

EcologicalInterfaces.apply_action(prob::CLDDecisionProblem, ::Nothing) = prob
EcologicalInterfaces.apply_action(prob::CLDDecisionProblem, ::NoIntervention) = prob

"""
    apply_action(prob::CLDDecisionProblem, action::PressAction) -> CLDDecisionProblem
    apply_action(prob::CLDDecisionProblem, action::LinkIntervention) -> CLDDecisionProblem
    apply_action(prob::CLDDecisionProblem, action::ResolveEdgeUncertainty) -> CLDDecisionProblem
    apply_action(prob::CLDDecisionProblem, action::CompositeCLDAction) -> CLDDecisionProblem

Return a new [`CLDDecisionProblem`](@ref) with management intervention `action` applied,
accumulating `action.cost` into `action_cost` without mutating `prob`.
`EcologicalInterfaces.no_intervention` leaves `prob` unchanged.
"""
function EcologicalInterfaces.apply_action(prob::CLDDecisionProblem, act::PressAction)
    fnames = factor_names(prob.diagram)
    acc = OrderedDict{Symbol, Float64}(f => m for (f, m) in prob.press)
    for (f, m) in act.presses
        has_factor(prob.diagram, f) || throw(UnknownFactorError(f, fnames))
        acc[f] = get(acc, f, 0.0) + m
    end
    press_vec = Pair{Symbol, Float64}[f => m for (f, m) in acc]
    return _clone_problem(prob; press = press_vec, action_cost = prob.action_cost + act.cost)
end

function EcologicalInterfaces.apply_action(prob::CLDDecisionProblem, act::LinkIntervention)
    edge = (act.source, act.target)
    ew = copy(prob.edge_weights)
    pol = act.polarity
    if act.operation === :add
        pol === nothing &&
            throw(ArgumentError("LinkIntervention operation :add requires a polarity"))
        d = _add_edge_pure(
            prob.diagram, act.source, act.target, pol;
            delay = act.delay
        )
        delete!(ew, edge)
    elseif act.operation === :remove
        d = _remove_edge_pure(prob.diagram, act.source, act.target)
        delete!(ew, edge)
    elseif act.operation === :set_polarity
        pol === nothing &&
            throw(ArgumentError("LinkIntervention operation :set_polarity requires a polarity"))
        d = _set_edge_polarity_pure(
            prob.diagram, act.source, act.target, pol;
            delay = act.delay
        )
        delete!(ew, edge)
    else # :reverse
        d = _reverse_edge_pure(prob.diagram, act.source, act.target)
        if haskey(ew, edge)
            ew[edge] = -ew[edge]
        end
    end
    return _clone_problem(
        prob; diagram = d, edge_weights = ew,
        action_cost = prob.action_cost + act.cost
    )
end

function EcologicalInterfaces.apply_action(
        prob::CLDDecisionProblem,
        act::ResolveEdgeUncertainty
    )
    d = _set_edge_polarity_pure(prob.diagram, act.source, act.target, act.polarity)
    ew = copy(prob.edge_weights)
    delete!(ew, (act.source, act.target))
    return _clone_problem(
        prob; diagram = d, edge_weights = ew,
        action_cost = prob.action_cost + act.cost
    )
end

function EcologicalInterfaces.apply_action(
        prob::CLDDecisionProblem,
        act::CompositeCLDAction
    )
    cur = prob
    for sub in act.actions
        cur = EcologicalInterfaces.apply_action(cur, sub)
    end
    return act.cost == 0.0 ? cur :
        _clone_problem(cur; action_cost = cur.action_cost + act.cost)
end

function EcologicalInterfaces.apply_action(prob::CLDDecisionProblem, action::NamedTuple)
    return EcologicalInterfaces.with_parameters(prob, action)
end

function _median_inplace!(xs::Vector{Float64})
    n = length(xs)
    n == 0 && return 0.0
    sort!(xs)
    mid = n ÷ 2
    return isodd(n) ? xs[mid + 1] : 0.5 * (xs[mid] + xs[mid + 1])
end

"""
    simulate(prob::CLDDecisionProblem; rng = Random.default_rng()) -> CLDSimulation

Execute QPress-style qualitative community-matrix simulation for `prob`.

For each of the `prob.samples` draws, the sampler draws a full `n × n` magnitude matrix and
a full `n × n` sign-selection matrix from `rng` before applying the diagram's sign pattern
and any fixed `edge_weights`. Because every Monte Carlo sample consumes the same random
stream layout regardless of which links are present, removed, reversed, or resolved, common
random numbers (CRN) remain aligned across competing actions evaluated with the same `rng`.

Stable matrices (every eigenvalue having negative real part) are solved for the equilibrium
press response `Δx = -J⁻¹ p`, and the weighted target objective `∑_t w_t Δx_t` is aggregated
across all stable draws.
"""
function EcologicalInterfaces.simulate(
        prob::CLDDecisionProblem;
        rng::AbstractRNG = Random.default_rng()
    )
    d = prob.diagram
    fnames = factor_names(d)
    n = length(fnames)
    idx = Dict{Symbol, Int}(f => i for (i, f) in enumerate(fnames))
    P = polarity_matrix(d)
    has_self = Bool[!isempty(_links_between(d, i, i)) for i in 1:n]

    fixed_mask = falses(n, n)
    fixed_val = zeros(Float64, n, n)
    for ((src, dst), w) in prob.edge_weights
        si = idx[src]
        di = idx[dst]
        fixed_mask[di, si] = true
        fixed_val[di, si] = w
    end

    press_vec = zeros(Float64, n)
    for (f, m) in prob.press
        press_vec[idx[f]] += m
    end
    has_press = any(!iszero, press_vec)

    target_weights = zeros(Float64, n)
    for (f, w) in prob.targets
        target_weights[idx[f]] += w
    end

    M = Matrix{Float64}(undef, n, n)
    U = Matrix{Float64}(undef, n, n)
    J = Matrix{Float64}(undef, n, n)
    zero_dx = zeros(Float64, n)

    nsamp = prob.samples
    clip = prob.response_clip
    sr_all_neg = prob.self_regulation === :all_negative
    sr_scale = prob.self_regulation_scale

    n_stable = 0
    pos_count = 0
    neg_count = 0
    obj_responses = Float64[]
    sizehint!(obj_responses, nsamp)
    factor_pos = zeros(Int, n)
    factor_neg = zeros(Int, n)
    factor_sum = zeros(Float64, n)

    @inbounds for _ in 1:nsamp
        Random.rand!(rng, M)
        Random.rand!(rng, U)
        for src in 1:n, dst in 1:n
            if fixed_mask[dst, src]
                J[dst, src] = fixed_val[dst, src]
            elseif dst == src && !has_self[dst] && sr_all_neg
                J[dst, dst] = -sr_scale * M[dst, dst]
            else
                p = P[src, dst]
                if p == POSITIVE
                    J[dst, src] = M[dst, src]
                elseif p == NEGATIVE
                    J[dst, src] = -M[dst, src]
                elseif p == NO_EFFECT
                    J[dst, src] = 0.0
                elseif p == INDETERMINATE
                    J[dst, src] = U[dst, src] < 0.5 ? -M[dst, src] : M[dst, src]
                elseif p == NONNEGATIVE
                    J[dst, src] = U[dst, src] < 0.5 ? 0.0 : M[dst, src]
                else # NONPOSITIVE
                    J[dst, src] = U[dst, src] < 0.5 ? 0.0 : -M[dst, src]
                end
            end
        end

        evs = eigvals(J)
        stable = true
        for ev in evs
            if !(real(ev) < 0.0)
                stable = false
                break
            end
        end
        stable || continue

        dx = if has_press
            F = lu(J; check = false)
            issuccess(F) || continue
            sol = -(F \ press_vec)
            all(isfinite, sol) || continue
            sol
        else
            zero_dx
        end

        n_stable += 1
        max_dx = 0.0
        if has_press
            for i in 1:n
                a = abs(dx[i])
                a > max_dx && (max_dx = a)
            end
        end
        tol = 1.0e-10 * max(1.0, max_dx)

        obj = 0.0
        for i in 1:n
            v = dx[i]
            v > tol && (factor_pos[i] += 1)
            v < -tol && (factor_neg[i] += 1)
            factor_sum[i] += clamp(v, -clip, clip)
            obj += target_weights[i] * v
        end
        obj > tol && (pos_count += 1)
        obj < -tol && (neg_count += 1)
        push!(obj_responses, clamp(obj, -clip, clip))
    end

    stability = n_stable / nsamp
    if n_stable > 0
        inv_s = 1.0 / n_stable
        pos_prob = pos_count * inv_s
        neg_prob = neg_count * inv_s
        zero_prob = (n_stable - pos_count - neg_count) * inv_s
        net_sign = pos_prob - neg_prob
        det = max(pos_prob, neg_prob, zero_prob)
        mean_resp = sum(obj_responses) * inv_s
        med_resp = _median_inplace!(obj_responses)
        f_pos = factor_pos .* inv_s
        f_neg = factor_neg .* inv_s
        f_mean = factor_sum .* inv_s
    else
        pos_prob = 0.0
        neg_prob = 0.0
        zero_prob = 0.0
        net_sign = 0.0
        det = 0.0
        mean_resp = 0.0
        med_resp = 0.0
        f_pos = zeros(Float64, n)
        f_neg = zeros(Float64, n)
        f_mean = zeros(Float64, n)
    end

    indet = count(==(INDETERMINATE), P)
    return CLDSimulation(
        fnames, copy(prob.targets), copy(prob.press), nsamp, n_stable,
        stability, pos_prob, neg_prob, zero_prob, net_sign, det, mean_resp,
        med_resp, f_pos, f_neg, f_mean, indet, nlinks(d), prob.action_cost
    )
end

"""
    outcome(sim::CLDSimulation) -> NamedTuple
    outcome(prob::CLDDecisionProblem, sim::CLDSimulation) -> NamedTuple

Extract a `NamedTuple` of finite `Float64` qualitative decision outcomes from a
[`CLDSimulation`](@ref):

  - `net_response_sign`: `positive_probability - negative_probability` in `[-1, 1]`.
  - `positive_probability`: fraction of stable draws with a positive weighted target shift.
  - `negative_probability`: fraction of stable draws with a negative weighted target shift.
  - `determinacy`: QPress sign determinacy `max(P(+), P(-), P(0))` among stable draws.
  - `stability`: quasi-sign-stability fraction `n_stable / samples` in `[0, 1]`.
  - `stable_response`: `stability * net_response_sign`, penalising destabilising actions.
  - `mean_response`: clipped mean weighted target response across stable draws.
  - `median_response`: clipped median weighted target response across stable draws.
  - `indeterminate_links`: count of [`INDETERMINATE`](@ref) entries in [`polarity_matrix`](@ref).
  - `action_cost`: accumulated nonnegative management cost.
  - `net_utility`: `stable_response - action_cost`.
"""
function EcologicalInterfaces.outcome(sim::CLDSimulation)
    stable_resp = sim.stability * sim.net_response_sign
    return (;
        net_response_sign = sim.net_response_sign,
        positive_probability = sim.positive_probability,
        negative_probability = sim.negative_probability, determinacy = sim.determinacy,
        stability = sim.stability, stable_response = stable_resp,
        mean_response = sim.mean_response, median_response = sim.median_response,
        indeterminate_links = Float64(sim.indeterminate_links),
        action_cost = sim.action_cost, net_utility = stable_resp - sim.action_cost,
    )
end

function EcologicalInterfaces.outcome(::CLDDecisionProblem, sim::CLDSimulation)
    return EcologicalInterfaces.outcome(sim)
end

# ==============================================================================
# 5. DecisionAnalysis weak-extension entry points (zero method piracy / overwrites)
# ==============================================================================

function _require_da_ext(fn::Symbol)
    ext = Base.get_extension(CausalLoopDiagrams, :CausalLoopDiagramsDecisionAnalysisExt)
    ext === nothing &&
        throw(
        ArgumentError(
            "$(fn) requires DecisionAnalysis to be loaded " *
                "(run `using DecisionAnalysis`)."
        )
    )
    return ext
end

"""
    cld_utility(metric::Symbol = :net_utility; weights = nothing, fn = nothing,
                cost_weight = 0.0, scale = 1.0)

Construct a typed `CLDDecisionUtility <: EcologicalInterfaces.AbstractUtility` mapping
[`outcome`](@ref outcome(::CLDSimulation)) named tuples to scalar payoffs for
`DecisionAnalysis`.

Supports any single outcome metric (`:net_utility`, `:stable_response`,
`:net_response_sign`, `:positive_probability`, `:stability`, `:determinacy`,
`:mean_response`, `:median_response`, `:indeterminate_links`), weighted linear combinations
(`metric = :weighted` with `weights`), or custom callables (`metric = :custom` with `fn`).
When `cost_weight != 0`, subtracts `cost_weight * o.action_cost` before scaling by `scale`.

Requires `DecisionAnalysis` to be loaded (triggers `CausalLoopDiagramsDecisionAnalysisExt`).
"""
function cld_utility(metric::Symbol = :net_utility; kwargs...)
    ext = _require_da_ext(:cld_utility)
    return ext._cld_utility(metric; kwargs...)
end

"""
    cld_decision_problem(prob_or_cld, actions; draws = nothing, utility = nothing,
                         replicates = 1, seed = 1, baseline = nothing, feasible = nothing,
                         kwargs...)

Build a `DecisionAnalysis.DecisionProblem` directly from a [`CLDDecisionProblem`](@ref) (or
an [`AbstractCausalLoopDiagram`](@ref), wrapped using any remaining `kwargs` such as
`target`, `targets`, `samples`, or `edge_sign_params`), candidate management `actions`, and
uncertain parameter `draws`.

Evaluates all draws, actions, and replicates through `DecisionAnalysis.outcomes` with common
random numbers (`seed`), converts the resulting `OutcomeTable` with `utility` (defaulting to
[`cld_utility`](@ref)`(:net_utility)`), and wraps the payoff table and `SampleBelief`.

Requires `DecisionAnalysis` to be loaded (triggers `CausalLoopDiagramsDecisionAnalysisExt`).
"""
function cld_decision_problem(
        prob_or_cld::Union{
            CLDDecisionProblem,
            AbstractCausalLoopDiagram,
        }, actions;
        kwargs...
    )
    ext = _require_da_ext(:cld_decision_problem)
    return ext._cld_decision_problem(prob_or_cld, actions; kwargs...)
end

"""
    edge_sign_study(parameter::Symbol; trials = 1, accuracy = 0.85, sd = nothing)

Construct an `EdgeSignStudy <: DecisionAnalysis.AbstractStudyDesign` modelling an empirical
study aimed at resolving an uncertain or [`INDETERMINATE`](@ref) causal link represented by
`parameter` in a `DecisionAnalysis.SampleBelief`.

  - When `sd === nothing` (default): `trials` independent sign-identification trials, each
    detecting a positive effect with probability `accuracy` if `θ[parameter] > 0`,
    `1 - accuracy` if `θ[parameter] < 0`, and `0.5` if `θ[parameter] == 0`. Returns the
    exact binomial sufficient statistic `(; positive_trials)` and exact log-likelihood for
    `DecisionAnalysis.ImportanceSampling`, `DecisionAnalysis.SummaryStatistics`, and
    `DecisionAnalysis.evsi`.
  - When `sd > 0`: `trials` independent Gaussian measurements of the signed edge weight
    `θ[parameter]` with per-trial noise standard deviation `sd`, returning `(; mean_effect)`
    with exact normal log-likelihood.

Requires `DecisionAnalysis` to be loaded (triggers `CausalLoopDiagramsDecisionAnalysisExt`).
"""
function edge_sign_study(parameter::Symbol; kwargs...)
    ext = _require_da_ext(:edge_sign_study)
    return ext._edge_sign_study(parameter; kwargs...)
end

"""
    edge_sign_experiment(problem, parameter::Symbol; trials = 1, accuracy = 0.85,
                         cost = 0.0)
    edge_sign_experiment(signs::AbstractVector; trials = 1, accuracy = 0.85,
                         cost = 0.0, states = nothing)

Construct an exact finite-signal `DecisionAnalysis.Experiment` representing `trials`
independent sign-identification trials (each with classification accuracy `accuracy ∈ [0.5, 1]`)
resolving an uncertain or [`INDETERMINATE`](@ref) causal link across the states of `problem`
(reading column `parameter` from `problem.belief`) or across an explicit vector of `signs`.

Each column `θ` of the likelihood matrix holds the exact binomial distribution over
`0:trials` positive detections given the sign of `θ[parameter]`, enabling exact
`DecisionAnalysis.evsi`, `DecisionAnalysis.enbs`, and
`DecisionAnalysis.information_can_change_decision` without Monte Carlo noise in the
information step.

Requires `DecisionAnalysis` to be loaded (triggers `CausalLoopDiagramsDecisionAnalysisExt`).
"""
function edge_sign_experiment(first_arg, args...; kwargs...)
    ext = _require_da_ext(:edge_sign_experiment)
    return ext._edge_sign_experiment(first_arg, args...; kwargs...)
end
