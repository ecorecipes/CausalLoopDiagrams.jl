"""
    CausalLoopDiagramsDecisionAnalysisExt

Weak-dependency extension bridging `CausalLoopDiagrams.jl` and `DecisionAnalysis.jl`:
provides `CLDDecisionUtility <: EcologicalInterfaces.AbstractUtility`,
`EdgeSignStudy <: DecisionAnalysis.AbstractStudyDesign`, and helpers `_cld_utility`,
`_cld_decision_problem`, `_edge_sign_study`, and `_edge_sign_experiment` for press
perturbation, structural intervention, and value-of-information (EVPI/EVSI) analysis on
causal loop diagrams with uncertain or `INDETERMINATE` links.
"""
module CausalLoopDiagramsDecisionAnalysisExt

using CausalLoopDiagrams: AbstractCausalLoopDiagram, CLDDecisionProblem, NEGATIVE,
    NO_EFFECT, POSITIVE, Polarity, polarity_name
using DecisionAnalysis: DecisionAnalysis, AbstractStudyDesign, DecisionProblem, Experiment,
    SampleBelief, outcomes, payoff_table
using EcologicalInterfaces: AbstractUtility
using Random: AbstractRNG

# ==============================================================================
# 1. CLDDecisionUtility (<: EcologicalInterfaces.AbstractUtility)
# ==============================================================================

"""
    CLDDecisionUtility <: EcologicalInterfaces.AbstractUtility

Typed utility mapping a `CausalLoopDiagrams` simulation outcome `NamedTuple` to a scalar
payoff for `DecisionAnalysis.jl`. Construct via `CausalLoopDiagrams.cld_utility`.
"""
struct CLDDecisionUtility{F} <: AbstractUtility
    metric::Symbol
    weights::Union{Nothing, Vector{Pair{Symbol, Float64}}}
    fn::F
    cost_weight::Float64
    scale::Float64
end

function (u::CLDDecisionUtility)(o::NamedTuple)
    if u.metric === :custom
        return u.scale * Float64(u.fn(o))
    end
    cost_pen = if u.cost_weight != 0.0
        haskey(o, :action_cost) ||
            throw(ArgumentError("outcome tuple missing :action_cost (available: $(keys(o)))"))
        u.cost_weight * Float64(o.action_cost)
    else
        0.0
    end
    if u.metric === :weighted
        acc = 0.0
        for (k, w) in u.weights
            haskey(o, k) ||
                throw(
                ArgumentError(
                    "outcome tuple missing required metric $(repr(k)) " *
                        "(available: $(keys(o)))"
                )
            )
            acc += w * Float64(o[k])
        end
        return u.scale * (acc - cost_pen)
    else
        haskey(o, u.metric) ||
            throw(
            ArgumentError(
                "outcome tuple missing metric $(repr(u.metric)) " *
                    "(available: $(keys(o)))"
            )
        )
        return u.scale * (Float64(o[u.metric]) - cost_pen)
    end
end

function Base.show(io::IO, u::CLDDecisionUtility)
    print(io, "CLDDecisionUtility(:", u.metric)
    u.cost_weight == 0.0 || print(io, ", cost_weight=", u.cost_weight)
    u.scale == 1.0 || print(io, ", scale=", u.scale)
    print(io, ")")
    return nothing
end

function _cld_utility(
        metric::Symbol = :net_utility; weights = nothing, fn = nothing,
        cost_weight::Real = 0.0, scale::Real = 1.0
    )
    sc = Float64(scale)
    (isfinite(sc) && sc > 0.0) ||
        throw(ArgumentError("utility scale must be finite and > 0, got $(scale)"))
    cw = Float64(cost_weight)
    isfinite(cw) ||
        throw(ArgumentError("cost_weight must be finite, got $(cost_weight)"))
    if metric === :custom
        fn === nothing &&
            throw(ArgumentError("metric = :custom requires keyword argument `fn`"))
        return CLDDecisionUtility(:custom, nothing, fn, cw, sc)
    elseif metric === :weighted
        weights === nothing &&
            throw(ArgumentError("metric = :weighted requires keyword argument `weights`"))
        pairs_vec = Pair{Symbol, Float64}[]
        for (k, v) in pairs(weights)
            fv = Float64(v)
            isfinite(fv) || throw(ArgumentError("weights must be finite, got $(v)"))
            push!(pairs_vec, Symbol(k) => fv)
        end
        isempty(pairs_vec) &&
            throw(ArgumentError("weights must contain at least one metric => weight pair"))
        return CLDDecisionUtility(:weighted, pairs_vec, nothing, cw, sc)
    else
        return CLDDecisionUtility(metric, nothing, nothing, cw, sc)
    end
end

# ==============================================================================
# 2. DecisionProblem builder over EcologicalInterfaces verbs (with CRN)
# ==============================================================================

function _normalize_actions(actions)
    if actions isa AbstractVector{<:Pair}
        return [Symbol(first(p)) => last(p) for p in actions]
    elseif actions isa NamedTuple
        return [Symbol(k) => v for (k, v) in pairs(actions)]
    elseif actions isa AbstractDict
        return [Symbol(k) => v for (k, v) in pairs(actions)]
    else
        return [Symbol(string(a)) => a for a in actions]
    end
end

function _build_belief(draws)
    if draws === nothing
        return SampleBelief(1)
    elseif draws isa SampleBelief
        return draws
    else
        return SampleBelief(draws)
    end
end

function _resolve_utility(utility)
    utility === nothing && return _cld_utility(:net_utility)
    utility isa AbstractUtility && return utility
    utility isa Symbol && return _cld_utility(utility)
    utility isa Function && return _cld_utility(:custom; fn = utility)
    return throw(
        ArgumentError(
            "utility must be an AbstractUtility, Symbol, Function, or " *
                "nothing; got $(typeof(utility))"
        )
    )
end

function _cld_decision_problem(
        prob_or_cld::Union{
            CLDDecisionProblem,
            AbstractCausalLoopDiagram,
        }, actions;
        draws = nothing, utility = nothing, replicates::Integer = 1,
        seed::Integer = 1, baseline = nothing, feasible = nothing,
        kwargs...
    )
    prob = if prob_or_cld isa CLDDecisionProblem
        isempty(kwargs) ||
            throw(
            ArgumentError(
                "unexpected keyword arguments $(keys(kwargs)) when " *
                    "passing an existing CLDDecisionProblem"
            )
        )
        prob_or_cld
    else
        CLDDecisionProblem(prob_or_cld; kwargs...)
    end
    act_pairs = _normalize_actions(actions)
    belief = _build_belief(draws)
    u = _resolve_utility(utility)
    tbl = outcomes(
        prob, act_pairs, belief; replicates = Int(replicates), seed = Int(seed),
        on_error = :throw
    )
    payoff = payoff_table(tbl, u)
    base_sym = baseline === nothing ? first(payoff.actions) : Symbol(baseline)
    return DecisionProblem(payoff, SampleBelief(tbl); feasible, baseline = base_sym)
end

# ==============================================================================
# 3. EdgeSignStudy (<: DecisionAnalysis.AbstractStudyDesign) & EdgeSignExperiment
# ==============================================================================

"""
    EdgeSignStudy <: DecisionAnalysis.AbstractStudyDesign

Study design for valuing empirical research that resolves the sign or weight of an uncertain
or `INDETERMINATE` causal link in a `CausalLoopDiagram`. Construct via
`CausalLoopDiagrams.edge_sign_study`.
"""
struct EdgeSignStudy <: AbstractStudyDesign
    parameter::Symbol
    trials::Int
    accuracy::Float64
    sd::Union{Nothing, Float64}
end

function Base.show(io::IO, s::EdgeSignStudy)
    print(io, "EdgeSignStudy(:", s.parameter, ", trials=", s.trials)
    if s.sd === nothing
        print(io, ", accuracy=", s.accuracy)
    else
        print(io, ", sd=", s.sd)
    end
    print(io, ")")
    return nothing
end

function _edge_sign_study(
        parameter::Symbol; trials::Integer = 1, accuracy::Real = 0.85,
        sd::Union{Nothing, Real} = nothing
    )
    trials >= 1 || throw(ArgumentError("trials must be at least 1, got $(trials)"))
    if sd === nothing
        acc = Float64(accuracy)
        (isfinite(acc) && 0.5 <= acc <= 1.0) ||
            throw(ArgumentError("accuracy must lie in [0.5, 1.0], got $(accuracy)"))
        return EdgeSignStudy(parameter, Int(trials), acc, nothing)
    else
        s = Float64(sd)
        (isfinite(s) && s > 0.0) ||
            throw(ArgumentError("sd must be positive and finite, got $(sd)"))
        return EdgeSignStudy(parameter, Int(trials), 1.0, s)
    end
end

function _edge_sign_of(v)
    if v isa Polarity
        v == POSITIVE && return 1
        v == NEGATIVE && return -1
        v == NO_EFFECT && return 0
        throw(
            ArgumentError(
                "edge parameter polarity must be definite (POSITIVE, " *
                    "NEGATIVE or NO_EFFECT); got $(polarity_name(v))"
            )
        )
    elseif v isa Symbol
        v === :positive && return 1
        v === :negative && return -1
        v === :no_effect && return 0
        throw(ArgumentError("unknown edge sign symbol $(repr(v))"))
    elseif v isa Real
        isfinite(v) || throw(ArgumentError("edge parameter must be finite, got $(v)"))
        return v > 0 ? 1 : (v < 0 ? -1 : 0)
    end
    return throw(ArgumentError("cannot interpret $(typeof(v)) as an edge sign"))
end

@inline function _xlogy(x::Real, y::Real)
    return iszero(x) ? 0.0 : (y <= 0.0 ? -Inf : Float64(x) * log(Float64(y)))
end

DecisionAnalysis._study_parameters(s::EdgeSignStudy) = Symbol[s.parameter]

function DecisionAnalysis.simulate_study(rng::AbstractRNG, s::EdgeSignStudy, θ)
    haskey(θ, s.parameter) ||
        throw(ArgumentError("the draw has no parameter $(repr(s.parameter))"))
    v = getproperty(θ, s.parameter)
    if s.sd === nothing
        sgn = _edge_sign_of(v)
        p = sgn > 0 ? s.accuracy : (sgn < 0 ? 1.0 - s.accuracy : 0.5)
        k = 0
        for _ in 1:(s.trials)
            k += (rand(rng) < p)
        end
        return (; positive_trials = k)
    else
        w = Float64(v)
        isfinite(w) ||
            throw(ArgumentError("parameter $(repr(s.parameter)) must be finite, got $(v)"))
        return (; mean_effect = w + (s.sd / sqrt(s.trials)) * randn(rng))
    end
end

function DecisionAnalysis.study_loglikelihood(s::EdgeSignStudy, data, θ)
    haskey(θ, s.parameter) ||
        throw(ArgumentError("the draw has no parameter $(repr(s.parameter))"))
    v = getproperty(θ, s.parameter)
    if s.sd === nothing
        sgn = _edge_sign_of(v)
        p = sgn > 0 ? s.accuracy : (sgn < 0 ? 1.0 - s.accuracy : 0.5)
        k = Int(data.positive_trials)
        (0 <= k <= s.trials) || return -Inf
        return _xlogy(k, p) + _xlogy(s.trials - k, 1.0 - p)
    else
        w = Float64(v)
        isfinite(w) ||
            throw(ArgumentError("parameter $(repr(s.parameter)) must be finite, got $(v)"))
        diff = Float64(data.mean_effect) - w
        return -s.trials * diff * diff / (2.0 * s.sd * s.sd)
    end
end

# Exact DP binomial PMF for `0:n` successes with probability `p`, overflow-free for all `n`.
function _binomial_pmf(n::Int, p::Float64)
    pmf = zeros(Float64, n + 1)
    pmf[1] = 1.0
    q = 1.0 - p
    @inbounds for step in 1:n
        for k in step:-1:1
            pmf[k + 1] = pmf[k + 1] * q + pmf[k] * p
        end
        pmf[1] *= q
    end
    return pmf
end

function _edge_sign_experiment(
        signs::AbstractVector; trials::Integer = 1,
        accuracy::Real = 0.85, cost::Real = 0.0, states = nothing
    )
    trials >= 1 || throw(ArgumentError("trials must be at least 1, got $(trials)"))
    acc = Float64(accuracy)
    (isfinite(acc) && 0.5 <= acc <= 1.0) ||
        throw(ArgumentError("accuracy must lie in [0.5, 1.0], got $(accuracy)"))
    c = Float64(cost)
    isfinite(c) || throw(ArgumentError("cost must be finite, got $(cost)"))
    n = Int(trials)
    n_states = length(signs)
    n_states >= 1 || throw(ArgumentError("signs must contain at least one state"))

    pmf_pos = _binomial_pmf(n, acc)
    pmf_neg = _binomial_pmf(n, 1.0 - acc)
    pmf_zero = _binomial_pmf(n, 0.5)

    L = Matrix{Float64}(undef, n + 1, n_states)
    @inbounds for j in 1:n_states
        sgn = _edge_sign_of(signs[j])
        col = sgn > 0 ? pmf_pos : (sgn < 0 ? pmf_neg : pmf_zero)
        for k in 1:(n + 1)
            L[k, j] = col[k]
        end
    end

    sig_labels = n == 1 ? Symbol[:negative_signal, :positive_signal] :
        Symbol[Symbol(:pos_, k, :_of_, n) for k in 0:n]
    return Experiment(L; signals = sig_labels, states = states, cost = c)
end

function _edge_sign_experiment(
        problem::DecisionProblem, parameter::Symbol;
        trials::Integer = 1, accuracy::Real = 0.85, cost::Real = 0.0
    )
    problem.belief isa SampleBelief ||
        throw(
        ArgumentError(
            "edge_sign_experiment(problem, parameter) requires a " *
                "SampleBelief; pass a vector of signs explicitly for other " *
                "belief types"
        )
    )
    draws = problem.belief.draws
    haskey(draws, parameter) ||
        throw(
        ArgumentError(
            "the SampleBelief has no parameter $(repr(parameter)); " *
                "available: $(collect(keys(draws)))"
        )
    )
    vals = getproperty(draws, parameter)
    return _edge_sign_experiment(
        vals; trials = trials, accuracy = accuracy, cost = cost,
        states = problem.payoff.states
    )
end

end # module CausalLoopDiagramsDecisionAnalysisExt
