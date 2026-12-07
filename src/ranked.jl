# Ordinal edge-strength rankings (-3..+3) and order-polytope magnitude sampling.
#
# Polarities carry direction without magnitude. In participatory and ecological modelling
# (Levins 1974; Özesmi and Özesmi 2004), experts often supply signed ordinal edge strengths
# such as -3, -2, -1, 0, +1, +2, +3 (strong/moderate/weak negative or positive, or confirmed
# zero), alongside unranked or indeterminate links.
#
# Crucially, an ordinal rank +3 denotes a stronger positive influence than +1, not a
# threefold cardinal multiplier:
#
#   - Sign and ordinal magnitude are separated: `w_e = sign(r_e) * a_e` with `a_e > 0`,
#     imposing strict partial-order inequalities `0 < a_e < a_f` whenever `0 < |r_e| < |r_f|`
#     within the declared comparison scope (`:target` by default, or `:global`).
#   - Equal absolute ranks (`|r_e| == |r_f|`) impose NO equality constraint and remain free
#     to vary continuously relative to one another.
#   - Confirmed absence (`rank == 0`, `NO_EFFECT`) stays strictly distinct from unknown or
#     unranked edges (`rank === nothing`, defaulting to `INDETERMINATE`).
#
# Matrix orientation matches `polarity_matrix` and `delay_matrix`: entry `[i, j]` corresponds
# to the directed link from factor `i` (source) to factor `j` (target) in `factor_names`
# order. Transpose to obtain Jacobian / community-matrix `[target, source]` orientation.

const _VALID_RANK_SCOPES = (:target, :global)

function _validate_rank_scope(scope::Symbol)
    scope in _VALID_RANK_SCOPES ||
        throw(ArgumentError("rank scope must be :target or :global; got $(repr(scope))."))
    return scope
end

function _rank_to_polarity(rank::Integer)
    r = Int(rank)
    return r > 0 ? POSITIVE : (r < 0 ? NEGATIVE : NO_EFFECT)
end

function _validate_sign_rank(polarity::Polarity, rank::Union{Nothing, Integer})
    rank === nothing && return nothing
    r = Int(rank)
    expected = _rank_to_polarity(r)
    polarity == expected ||
        throw(
        ArgumentError(
            "polarity $(polarity_name(polarity)) contradicts ordinal rank $(r); " *
                "rank $(r) requires polarity $(polarity_name(expected))."
        )
    )
    return r
end

function _format_rank(r::Int)
    return r > 0 ? "+" * string(r) : string(r)
end

function _infer_max_rank(ranks::AbstractVector{Union{Nothing, Int}}, max_rank)
    obs = 0
    for r in ranks
        r === nothing && continue
        a = abs(r)
        a > obs && (obs = a)
    end
    if max_rank === nothing
        return max(3, obs)
    end
    mr = Int(max_rank)
    mr >= 1 || throw(ArgumentError("max_rank must be at least 1; got $(max_rank)."))
    return mr
end

# Ranked link specifications
############################

"""
    RankedLinkSpec(src, dst, polarity, rank, delayed, scope)
    RankedLinkSpec(src, dst, polarity, rank; delayed = false, scope = :target)

Immutable specification of a directed causal link carrying an optional signed ordinal
strength rank (for example in `-3..+3`), built cleanly with [`ranked_link`](@ref).

Fields:

  - `src::Symbol`: source factor name.
  - `dst::Symbol`: target factor name.
  - `polarity::Polarity`: link polarity in the six-element sign rig.
  - `rank::Union{Nothing, Int}`: signed ordinal strength rank, or `nothing` when unranked.
  - `delayed::Bool`: whether the link crosses a time delay.
  - `scope::Symbol`: intended comparison scope for ordinal magnitudes, either `:target`
    (default; ranks are only compared among incoming links to the same target factor) or
    `:global` (ranks are compared across all ranked links in the diagram).

Strict sign–rank coherence is enforced on construction: whenever `rank !== nothing`,
`rank > 0` requires [`POSITIVE`](@ref), `rank < 0` requires [`NEGATIVE`](@ref), and
`rank == 0` requires [`NO_EFFECT`](@ref); any contradiction throws an `ArgumentError`.
Unranked links (`rank === nothing`) retain their declared [`Polarity`](@ref) (defaulting to
[`INDETERMINATE`](@ref) in [`ranked_link`](@ref)) so unknown links never silently collapse
to confirmed zeros.
"""
struct RankedLinkSpec
    src::Symbol
    dst::Symbol
    polarity::Polarity
    rank::Union{Nothing, Int}
    delayed::Bool
    scope::Symbol

    function RankedLinkSpec(
            src::Symbol,
            dst::Symbol,
            polarity::Polarity,
            rank::Union{Nothing, Integer},
            delayed::Bool,
            scope::Symbol
        )
        _validate_rank_scope(scope)
        r = _validate_sign_rank(polarity, rank)
        return new(src, dst, polarity, r, delayed, scope)
    end
end

function RankedLinkSpec(
        src::Symbol,
        dst::Symbol,
        polarity::Polarity,
        rank::Union{Nothing, Integer};
        delayed::Bool = false,
        scope::Symbol = :target
    )
    return RankedLinkSpec(src, dst, polarity, rank, delayed, scope)
end

LinkSpec(s::RankedLinkSpec) = LinkSpec(s.src, s.dst, s.polarity, s.delayed)

function delayed(spec::RankedLinkSpec)
    return RankedLinkSpec(spec.src, spec.dst, spec.polarity, spec.rank, true, spec.scope)
end

function Base.show(io::IO, s::RankedLinkSpec)
    print(io, "RankedLinkSpec(", repr(s.src), " => ", repr(s.dst), ", ")
    if s.rank === nothing
        print(io, polarity_symbol(s.polarity), ", unranked")
    else
        print(io, _format_rank(s.rank))
    end
    s.delayed && print(io, ", delayed = true")
    s.scope === :target || print(io, ", scope = ", repr(s.scope))
    print(io, ")")
    return nothing
end

"""
    ranked_link(edge::Pair{Symbol, Symbol}, rank::Integer;
                polarity = nothing, delayed = false, scope = :target) -> RankedLinkSpec
    ranked_link(edge::Pair{Symbol, Symbol}, ::Nothing;
                polarity = INDETERMINATE, delayed = false, scope = :target) -> RankedLinkSpec
    ranked_link(src::Symbol, dst::Symbol, rank; kwargs...) -> RankedLinkSpec

Construct a [`RankedLinkSpec`](@ref) for the directed link `src -> dst` with signed ordinal
strength `rank` (or `nothing` for an unranked link).

When `rank` is an integer, the polarity is inferred strictly from its sign (`rank > 0` gives
[`POSITIVE`](@ref), `rank < 0` gives [`NEGATIVE`](@ref), `rank == 0` gives
[`NO_EFFECT`](@ref)), and passing a contradictory explicit `polarity` throws an
`ArgumentError`. When `rank === nothing`, `polarity` defaults to [`INDETERMINATE`](@ref) so
unknown or unranked links are never silently coerced to confirmed [`NO_EFFECT`](@ref) zeros.

```jldoctest
julia> ranked_link(:Water => :Vegetation, 3)
RankedLinkSpec(:Water => :Vegetation, +3)

julia> ranked_link(:Grazing => :Vegetation, -2; delayed = true)
RankedLinkSpec(:Grazing => :Vegetation, -2, delayed = true)

julia> ranked_link(:Fire => :Soil, nothing)
RankedLinkSpec(:Fire => :Soil, ?, unranked)
```
"""
function ranked_link(
        src::Symbol,
        dst::Symbol,
        rank::Integer;
        polarity::Union{Nothing, Polarity} = nothing,
        delayed::Bool = false,
        scope::Symbol = :target
    )
    pol = polarity === nothing ? _rank_to_polarity(rank) : polarity
    return RankedLinkSpec(src, dst, pol, rank, delayed, scope)
end

function ranked_link(
        src::Symbol,
        dst::Symbol,
        ::Nothing;
        polarity::Polarity = INDETERMINATE,
        delayed::Bool = false,
        scope::Symbol = :target
    )
    return RankedLinkSpec(src, dst, polarity, nothing, delayed, scope)
end

function ranked_link(
        edge::Pair{Symbol, Symbol},
        rank::Integer;
        polarity::Union{Nothing, Polarity} = nothing,
        delayed::Bool = false,
        scope::Symbol = :target
    )
    return ranked_link(
        first(edge), last(edge), rank;
        polarity = polarity, delayed = delayed, scope = scope
    )
end

function ranked_link(
        edge::Pair{Symbol, Symbol},
        ::Nothing;
        polarity::Polarity = INDETERMINATE,
        delayed::Bool = false,
        scope::Symbol = :target
    )
    return ranked_link(
        first(edge), last(edge), nothing;
        polarity = polarity, delayed = delayed, scope = scope
    )
end

# Ranked causal loop diagram
############################

"""
    RankedCausalLoopDiagram(diagram, ranks, max_rank, scope)

An [`AbstractCausalLoopDiagram`](@ref) pairing a [`CausalLoopDiagram`](@ref) with a
one-to-one vector of signed ordinal link ranks (`Union{Nothing, Int}`), an ordinal scale
bound `max_rank::Int` (typically `3` for `-3..+3`), and a comparison `scope::Symbol`
(`:target` or `:global`).

Build one with [`ranked_causal_loop_diagram`](@ref). Because `RankedCausalLoopDiagram`
subtypes [`AbstractCausalLoopDiagram`](@ref), every accessor and analysis function in this
package ([`nfactors`](@ref), [`nlinks`](@ref), [`factor_names`](@ref),
[`polarity_matrix`](@ref), [`delay_matrix`](@ref), [`loops`](@ref), [`delayed_loops`](@ref),
[`instantaneous_loops`](@ref), [`coarsen`](@ref), [`collapse_lags`](@ref),
[`subdiagram`](@ref), [`to_dot`](@ref), [`quasi_sign_stability`](@ref),
[`press_sign_determinacy`](@ref), and others) works directly on it.

Ordinal ranks constrain magnitudes via [`order_polytope_constraints`](@ref),
[`sample_rank_magnitudes`](@ref), and [`verify_rank_order`](@ref) rather than being treated
as cardinal weights.
"""
struct RankedCausalLoopDiagram <: AbstractCausalLoopDiagram
    diagram::CausalLoopDiagram
    ranks::Vector{Union{Nothing, Int}}
    max_rank::Int
    scope::Symbol

    function RankedCausalLoopDiagram(
            diagram::CausalLoopDiagram,
            ranks::AbstractVector,
            max_rank::Integer,
            scope::Symbol
        )
        _validate_rank_scope(scope)
        mr = Int(max_rank)
        mr >= 1 || throw(ArgumentError("max_rank must be at least 1; got $(max_rank)."))
        nl = nlinks(diagram)
        length(ranks) == nl ||
            throw(
            ArgumentError(
                "ranks vector length ($(length(ranks))) must equal nlinks(diagram) ($(nl))."
            )
        )
        out_ranks = Vector{Union{Nothing, Int}}(undef, nl)
        for l in 1:nl
            raw = ranks[l]
            if raw === nothing
                out_ranks[l] = nothing
            elseif raw isa Integer
                r = _validate_sign_rank(_link_polarity(diagram, l), raw)
                abs(r) <= mr ||
                    throw(
                    ArgumentError(
                        "ordinal rank $(r) on link $(l) exceeds max_rank = $(mr)."
                    )
                )
                out_ranks[l] = r
            else
                throw(
                    ArgumentError(
                        "rank for link $(l) must be an Integer or nothing; got $(typeof(raw))."
                    )
                )
            end
        end
        return new(diagram, out_ranks, mr, scope)
    end
end

function Base.:(==)(a::RankedCausalLoopDiagram, b::RankedCausalLoopDiagram)
    return a.diagram == b.diagram && a.ranks == b.ranks &&
        a.max_rank == b.max_rank && a.scope == b.scope
end

function Base.hash(rcld::RankedCausalLoopDiagram, h::UInt)
    return hash(
        rcld.scope,
        hash(
            rcld.max_rank,
            hash(rcld.ranks, hash(rcld.diagram, hash(:RankedCausalLoopDiagram, h)))
        )
    )
end

function Base.copy(rcld::RankedCausalLoopDiagram)
    return RankedCausalLoopDiagram(
        copy(rcld.diagram), copy(rcld.ranks), rcld.max_rank, rcld.scope
    )
end

# AbstractCausalLoopDiagram interface forwarding
################################################

_link_source(rcld::RankedCausalLoopDiagram, l::Integer) = _link_source(rcld.diagram, l)
_link_target(rcld::RankedCausalLoopDiagram, l::Integer) = _link_target(rcld.diagram, l)
_link_polarity(rcld::RankedCausalLoopDiagram, l::Integer) = _link_polarity(rcld.diagram, l)
_link_delay(rcld::RankedCausalLoopDiagram, l::Integer) = _link_delay(rcld.diagram, l)

function _links_between(rcld::RankedCausalLoopDiagram, s::Integer, t::Integer)
    return _links_between(rcld.diagram, s, t)
end

nfactors(rcld::RankedCausalLoopDiagram) = nfactors(rcld.diagram)
nlinks(rcld::RankedCausalLoopDiagram) = nlinks(rcld.diagram)
factor_names(rcld::RankedCausalLoopDiagram) = factor_names(rcld.diagram)
factor_name(rcld::RankedCausalLoopDiagram, f::Integer) = factor_name(rcld.diagram, f)
has_factor(rcld::RankedCausalLoopDiagram, name::Symbol) = has_factor(rcld.diagram, name)
factor_id(rcld::RankedCausalLoopDiagram, name::Symbol) = factor_id(rcld.diagram, name)
link_table(rcld::RankedCausalLoopDiagram) = link_table(rcld.diagram)

function _edge_label(rcld::RankedCausalLoopDiagram, l::Integer)
    r = rcld.ranks[Int(l)]
    return r === nothing ? " " * polarity_symbol(_link_polarity(rcld, l)) :
        " " * _format_rank(r)
end

function subdiagram(rcld::RankedCausalLoopDiagram, factors)
    idx = Int[]
    fnames = factor_names(rcld)
    for nm in factors
        f = Symbol(nm)
        has_factor(rcld, f) || throw(UnknownFactorError(f, fnames))
        i = factor_id(rcld, f)
        i in idx || push!(idx, i)
    end
    out = CausalLoopDiagram()
    for i in idx
        add_factor!(out, fnames[i])
    end
    keep = Set(idx)
    kept_ranks = Union{Nothing, Int}[]
    for l in 1:nlinks(rcld)
        s = _link_source(rcld, l)
        t = _link_target(rcld, l)
        if s in keep && t in keep
            add_link!(
                out, fnames[s], fnames[t], _link_polarity(rcld, l);
                delay = _link_delay(rcld, l)
            )
            push!(kept_ranks, rcld.ranks[l])
        end
    end
    return RankedCausalLoopDiagram(out, kept_ranks, rcld.max_rank, rcld.scope)
end

function Base.show(io::IO, rcld::RankedCausalLoopDiagram)
    print(
        io, "RankedCausalLoopDiagram(", nfactors(rcld), " factors, ", nlinks(rcld),
        " links, scope = ", repr(rcld.scope), ", max_rank = ", rcld.max_rank, ")"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", rcld::RankedCausalLoopDiagram)
    println(
        io, "RankedCausalLoopDiagram with ", nfactors(rcld), " factors and ",
        nlinks(rcld), " links (scope = ", repr(rcld.scope), ", max_rank = ",
        rcld.max_rank, ")"
    )
    for l in 1:nlinks(rcld)
        src = factor_name(rcld, _link_source(rcld, l))
        dst = factor_name(rcld, _link_target(rcld, l))
        pol = _link_polarity(rcld, l)
        del = _link_delay(rcld, l)
        r = rcld.ranks[l]
        lbl = r === nothing ? polarity_symbol(pol) * ", unranked" : _format_rank(r)
        println(io, "  ", src, " -(", lbl, ")-> ", dst, del ? "  (delayed)" : "")
    end
    return nothing
end

# Builders
##########

function _infer_scope_from_links(
        links::AbstractVector{<:RankedLinkSpec},
        scope::Union{Nothing, Symbol}
    )
    if scope !== nothing
        return _validate_rank_scope(scope)
    end
    isempty(links) && return :target
    first_scope = links[1].scope
    for i in 2:length(links)
        links[i].scope === first_scope || return :target
    end
    return first_scope
end

function _parse_rank_dict_key(k)
    if k isa Tuple{Symbol, Symbol}
        return k[1], k[2]
    elseif k isa Pair{Symbol, Symbol}
        return first(k), last(k)
    end
    return throw(
        ArgumentError(
            "rank dictionary keys must be `(src, dst)` tuples or `src => dst` pairs of " *
                "Symbols; got $(repr(k))."
        )
    )
end

"""
    ranked_causal_loop_diagram(links::AbstractVector{<:RankedLinkSpec};
                               factors = nothing, max_rank = nothing,
                               scope = nothing) -> RankedCausalLoopDiagram
    ranked_causal_loop_diagram(cld::AbstractCausalLoopDiagram,
                               ranks::AbstractVector;
                               max_rank = nothing, scope = :target) -> RankedCausalLoopDiagram
    ranked_causal_loop_diagram(cld::AbstractCausalLoopDiagram,
                               ranks::AbstractDict;
                               max_rank = nothing, scope = :target) -> RankedCausalLoopDiagram
    ranked_causal_loop_diagram(cld::AbstractCausalLoopDiagram;
                               max_rank = nothing, scope = :target) -> RankedCausalLoopDiagram

Construct a [`RankedCausalLoopDiagram`](@ref) either from a list of
[`RankedLinkSpec`](@ref)s or by attaching ordinal ranks to an existing
[`AbstractCausalLoopDiagram`](@ref).

  - `factors`: optional leading factor order (including isolated factors), matching
    [`causal_loop_diagram`](@ref causal_loop_diagram(::AbstractVector)).
  - `max_rank`: positive integer ceiling on `abs(rank)`; when `nothing`, defaults to
    `max(3, maximum(abs, ranked_links))` (so the standard `-3..+3` scale is used unless a
    larger rank appears).
  - `scope`: `:target` (ranks compare incoming links to the same target factor) or `:global`
    (ranks compare across all ranked nonzero links). In the `RankedLinkSpec` constructor,
    omitting `scope` uses the specs' common scope when uniform and `:target` otherwise.
  - When attaching ranks via a dictionary `ranks`, keys may be `(src, dst)` tuples or
    `src => dst` pairs of `Symbol`s; every key must name an existing link of `cld` (else
    [`UnknownFactorError`](@ref) or `ArgumentError` is thrown), and links omitted from the
    dictionary remain unranked (`nothing`).

```jldoctest
julia> rcld = ranked_causal_loop_diagram([
           ranked_link(:Water => :Vegetation, 3),
           ranked_link(:Soil => :Vegetation, 2),
           ranked_link(:Grazing => :Vegetation, -1),
           ranked_link(:Vegetation => :Soil, 2),
           ranked_link(:Fire => :Vegetation, nothing),
       ]);

julia> (nfactors(rcld), nlinks(rcld), link_rank(rcld, :Water, :Vegetation))
(5, 5, 3)
```
"""
function ranked_causal_loop_diagram(
        links::AbstractVector{<:RankedLinkSpec};
        factors::Union{Nothing, AbstractVector{Symbol}} = nothing,
        max_rank::Union{Nothing, Integer} = nothing,
        scope::Union{Nothing, Symbol} = nothing
    )
    resolved_scope = _infer_scope_from_links(links, scope)
    cld = CausalLoopDiagram()
    if factors !== nothing
        for f in factors
            add_factor!(cld, f)
        end
    end
    ranks = Vector{Union{Nothing, Int}}(undef, length(links))
    for (i, spec) in enumerate(links)
        add_link!(cld, spec.src, spec.dst, spec.polarity; delay = spec.delayed)
        ranks[i] = spec.rank
    end
    mr = _infer_max_rank(ranks, max_rank)
    return RankedCausalLoopDiagram(cld, ranks, mr, resolved_scope)
end

function ranked_causal_loop_diagram(
        cld::AbstractCausalLoopDiagram,
        ranks::AbstractVector;
        max_rank::Union{Nothing, Integer} = nothing,
        scope::Symbol = :target
    )
    _validate_rank_scope(scope)
    copied = _copy_cld(cld)
    nl = nlinks(copied)
    length(ranks) == nl ||
        throw(
        ArgumentError(
            "ranks vector length ($(length(ranks))) must equal nlinks(cld) ($(nl))."
        )
    )
    parsed = Vector{Union{Nothing, Int}}(undef, nl)
    for l in 1:nl
        v = ranks[l]
        if v === nothing
            parsed[l] = nothing
        elseif v isa Integer
            parsed[l] = _validate_sign_rank(_link_polarity(copied, l), v)
        else
            throw(
                ArgumentError(
                    "rank for link $(l) must be an Integer or nothing; got $(typeof(v))."
                )
            )
        end
    end
    mr = _infer_max_rank(parsed, max_rank)
    return RankedCausalLoopDiagram(copied, parsed, mr, scope)
end

function ranked_causal_loop_diagram(
        cld::AbstractCausalLoopDiagram,
        ranks::AbstractDict;
        max_rank::Union{Nothing, Integer} = nothing,
        scope::Symbol = :target
    )
    _validate_rank_scope(scope)
    copied = _copy_cld(cld)
    nl = nlinks(copied)
    assigned = Vector{Union{Nothing, Int}}(fill(nothing, nl))
    seen_pairs = Set{Tuple{Symbol, Symbol}}()
    for (k, v) in pairs(ranks)
        src, dst = _parse_rank_dict_key(k)
        s = factor_id(copied, src)
        t = factor_id(copied, dst)
        ls = _links_between(copied, s, t)
        isempty(ls) &&
            throw(
            ArgumentError(
                "cannot assign rank to $(repr(src)) => $(repr(dst)): no such link " *
                    "exists in the diagram."
            )
        )
        (src, dst) in seen_pairs &&
            throw(
            ArgumentError(
                "duplicate rank specification for link $(repr(src)) => $(repr(dst))."
            )
        )
        push!(seen_pairs, (src, dst))
        if v === nothing
            for l in ls
                assigned[l] = nothing
            end
        elseif v isa Integer
            for l in ls
                assigned[l] = _validate_sign_rank(_link_polarity(copied, l), v)
            end
        else
            throw(
                ArgumentError(
                    "rank for $(repr(src)) => $(repr(dst)) must be an Integer or " *
                        "nothing; got $(typeof(v))."
                )
            )
        end
    end
    mr = _infer_max_rank(assigned, max_rank)
    return RankedCausalLoopDiagram(copied, assigned, mr, scope)
end

function ranked_causal_loop_diagram(
        cld::AbstractCausalLoopDiagram;
        max_rank::Union{Nothing, Integer} = nothing,
        scope::Symbol = :target
    )
    return ranked_causal_loop_diagram(
        cld, fill(nothing, nlinks(cld));
        max_rank = max_rank, scope = scope
    )
end

# Rank accessors
################

"""
    link_rank(rcld::RankedCausalLoopDiagram, l::Integer) -> Union{Nothing, Int}
    link_rank(rcld::RankedCausalLoopDiagram, src::Integer, dst::Integer) -> Union{Nothing, Int}
    link_rank(rcld::RankedCausalLoopDiagram, src::Symbol, dst::Symbol) -> Union{Nothing, Int}

Return the signed ordinal strength rank of a link, or `nothing` when the link is absent,
unranked (for example [`INDETERMINATE`](@ref)), or combines multiple live parallel pathways
(ordinal ranks are non-additive across parallel links; use the single-index overload
`link_rank(rcld, l)` to inspect individual parallel links).

The `(src::Symbol, dst::Symbol)` overload throws [`UnknownFactorError`](@ref) if either
factor is absent from `rcld`, matching [`has_link`](@ref) and [`link_polarity`](@ref).
"""
function link_rank(rcld::RankedCausalLoopDiagram, l::Integer)
    return rcld.ranks[Int(l)]
end

function link_rank(rcld::RankedCausalLoopDiagram, src::Integer, dst::Integer)
    n = nfactors(rcld)
    s, t = Int(src), Int(dst)
    (1 <= s <= n && 1 <= t <= n) ||
        throw(BoundsError(rcld.diagram.factors, (s, t)))
    ls = _links_between(rcld, s, t)
    isempty(ls) && return nothing
    length(ls) == 1 && return rcld.ranks[ls[1]]
    all_zero = true
    live_count = 0
    live_rank = nothing
    for l in ls
        r = rcld.ranks[l]
        if r !== 0
            all_zero = false
        end
        if _link_polarity(rcld, l) != NO_EFFECT
            live_count += 1
            live_rank = r
        end
    end
    all_zero && return 0
    return live_count == 1 ? live_rank : nothing
end

function link_rank(rcld::RankedCausalLoopDiagram, src::Symbol, dst::Symbol)
    return link_rank(rcld, factor_id(rcld, src), factor_id(rcld, dst))
end

"""
    rank_matrix(rcld::RankedCausalLoopDiagram) -> Matrix{Union{Nothing, Int}}

Square matrix of signed ordinal link ranks in [`factor_names`](@ref) order, matching the
exact `[src, dst]` index convention of [`polarity_matrix`](@ref) and
[`delay_matrix`](@ref): entry `(i, j)` is [`link_rank`](@ref)`(rcld, i, j)`, the ordinal
rank of the link from factor `i` (source) to factor `j` (target).

Entries are `nothing` for absent links, unranked / [`INDETERMINATE`](@ref) links, and
multiple live parallel pathways; confirmed [`NO_EFFECT`](@ref) links with rank `0` carry
`0`. Transpose the matrix (`permutedims(rank_matrix(rcld))`) to align with
Jacobian / community-matrix `[target, source]` indexing.
"""
function rank_matrix(rcld::RankedCausalLoopDiagram)
    n = nfactors(rcld)
    M = Matrix{Union{Nothing, Int}}(nothing, n, n)
    for i in 1:n, j in 1:n
        M[i, j] = link_rank(rcld, i, j)
    end
    return M
end

# Order-polytope constraints
############################

"""
    OrderPolytopeConstraint(weaker_edge, stronger_edge, weaker_rank, stronger_rank, scope)

A strict partial-order magnitude inequality ``0 < |w_e| < |w_f|`` implied by signed ordinal
ranks ``0 < |r_e| < |r_f|`` on two edges `e = weaker_edge` and `f = stronger_edge` within
comparison `scope` (`:target` or `:global`).

Fields:

  - `weaker_edge::Tuple{Symbol, Symbol}`: `(src, dst)` of the smaller-magnitude edge.
  - `stronger_edge::Tuple{Symbol, Symbol}`: `(src, dst)` of the larger-magnitude edge.
  - `weaker_rank::Int`: signed ordinal rank of `weaker_edge`.
  - `stronger_rank::Int`: signed ordinal rank of `stronger_edge`.
  - `scope::Symbol`: `:target` or `:global`.

Equal absolute ranks (`|r_e| == |r_f|`) never generate an equality or ordering constraint.
"""
struct OrderPolytopeConstraint
    weaker_edge::Tuple{Symbol, Symbol}
    stronger_edge::Tuple{Symbol, Symbol}
    weaker_rank::Int
    stronger_rank::Int
    scope::Symbol

    function OrderPolytopeConstraint(
            weaker_edge::Tuple{Symbol, Symbol},
            stronger_edge::Tuple{Symbol, Symbol},
            weaker_rank::Integer,
            stronger_rank::Integer,
            scope::Symbol
        )
        _validate_rank_scope(scope)
        wr = Int(weaker_rank)
        sr = Int(stronger_rank)
        (0 < abs(wr) < abs(sr)) ||
            throw(
            ArgumentError(
                "OrderPolytopeConstraint requires 0 < |weaker_rank| < |stronger_rank|; " *
                    "got weaker_rank = $(wr), stronger_rank = $(sr)."
            )
        )
        if scope === :target && weaker_edge[2] !== stronger_edge[2]
            throw(
                ArgumentError(
                    "target-scoped OrderPolytopeConstraint requires both edges to share " *
                        "a target factor; got $(weaker_edge) and $(stronger_edge)."
                )
            )
        end
        return new(weaker_edge, stronger_edge, wr, sr, scope)
    end
end

function Base.show(io::IO, c::OrderPolytopeConstraint)
    print(
        io, "OrderPolytopeConstraint(", c.weaker_edge, " [", _format_rank(c.weaker_rank),
        "] < ", c.stronger_edge, " [", _format_rank(c.stronger_rank), "], scope = ",
        repr(c.scope), ")"
    )
    return nothing
end

"""
    order_polytope_constraints(rcld::RankedCausalLoopDiagram;
                               scope = rcld.scope) -> Vector{OrderPolytopeConstraint}

Extract every strict partial-order magnitude inequality ``0 < a_e < a_f`` implied by
``0 < |r_e| < |r_f|`` in `rcld`.

  - With `scope = :target` (the default when `rcld.scope === :target`), only ranked nonzero
    links sharing the same target factor are compared, avoiding unjustified comparisons
    across unrelated variables.
  - With `scope = :global`, every pair of ranked nonzero links across the entire diagram
    with ``0 < |r_e| < |r_f|`` produces a constraint.
  - Edges with equal absolute rank (`|r_e| == |r_f|`) generate **no** equality or ordering
    constraint: equal ordinal ranks need not correspond to equal numerical coefficients.
  - Confirmed zero (`rank == 0`) and unranked / [`INDETERMINATE`](@ref) (`rank === nothing`)
    edges do not enter the order polytope.

```jldoctest
julia> rcld = ranked_causal_loop_diagram([
           ranked_link(:A => :Y, 1),
           ranked_link(:B => :Y, -2),
           ranked_link(:C => :Y, 2),
           ranked_link(:D => :Y, 3),
       ]);

julia> length(order_polytope_constraints(rcld))
5
```
"""
function order_polytope_constraints(
        rcld::RankedCausalLoopDiagram;
        scope::Symbol = rcld.scope
    )
    _validate_rank_scope(scope)
    n = nfactors(rcld)
    fnames = factor_names(rcld)
    R = rank_matrix(rcld)
    out = OrderPolytopeConstraint[]
    if scope === :target
        for j in 1:n
            dst = fnames[j]
            active = Tuple{Symbol, Symbol, Int}[]
            for i in 1:n
                r = R[i, j]
                if r !== nothing && r != 0
                    push!(active, (fnames[i], dst, r))
                end
            end
            m = length(active)
            for a in 1:m
                ea_src, ea_dst, ra = active[a]
                abs_ra = abs(ra)
                for b in 1:m
                    a == b && continue
                    eb_src, eb_dst, rb = active[b]
                    if abs_ra < abs(rb)
                        push!(
                            out,
                            OrderPolytopeConstraint(
                                (ea_src, ea_dst), (eb_src, eb_dst), ra, rb, :target
                            )
                        )
                    end
                end
            end
        end
    else
        active = Tuple{Symbol, Symbol, Int}[]
        for i in 1:n, j in 1:n
            r = R[i, j]
            if r !== nothing && r != 0
                push!(active, (fnames[i], fnames[j], r))
            end
        end
        m = length(active)
        for a in 1:m
            ea_src, ea_dst, ra = active[a]
            abs_ra = abs(ra)
            for b in 1:m
                a == b && continue
                eb_src, eb_dst, rb = active[b]
                if abs_ra < abs(rb)
                    push!(
                        out,
                        OrderPolytopeConstraint(
                            (ea_src, ea_dst), (eb_src, eb_dst), ra, rb, :global
                        )
                    )
                end
            end
        end
    end
    return out
end

# Order-polytope sampling and verification
##########################################

struct _RankedTierGroup
    edges::Vector{Tuple{Int, Int, Int, Polarity}}
    tiers::Vector{UnitRange{Int}}
end

function _build_tier_group(raw::Vector{Tuple{Int, Int, Int, Polarity}})
    sorted = sort(raw; by = x -> (x[3], x[1], x[2]))
    tiers = UnitRange{Int}[]
    m = length(sorted)
    if m > 0
        start_idx = 1
        cur_abs = sorted[1][3]
        for k in 2:m
            if sorted[k][3] != cur_abs
                push!(tiers, start_idx:(k - 1))
                start_idx = k
                cur_abs = sorted[k][3]
            end
        end
        push!(tiers, start_idx:m)
    end
    return _RankedTierGroup(sorted, tiers)
end

function _tiers_strictly_separated(u::Vector{Float64}, tiers::Vector{UnitRange{Int}})
    nt = length(tiers)
    for b in 1:(nt - 1)
        u[last(tiers[b])] < u[first(tiers[b + 1])] || return false
    end
    return true
end

function _sample_group_into!(
        W::Matrix{Float64},
        group::_RankedTierGroup,
        buf::Vector{Float64},
        lo::Float64,
        span::Float64,
        rng::AbstractRNG
    )
    m = length(group.edges)
    m == 0 && return nothing
    resize!(buf, m)
    separated = false
    for _ in 1:128
        @inbounds for k in 1:m
            buf[k] = lo + span * rand(rng)
        end
        sort!(buf)
        if _tiers_strictly_separated(buf, group.tiers)
            separated = true
            break
        end
    end
    separated ||
        throw(
        ArgumentError(
            "bounds ($(lo), $(lo + span)) are too narrow in Float64 to strictly " *
                "separate $(length(group.tiers)) distinct rank tiers."
        )
    )
    for r in group.tiers
        first_i = first(r)
        last_i = last(r)
        if last_i > first_i
            for idx in last_i:-1:(first_i + 1)
                j = rand(rng, first_i:idx)
                buf[idx], buf[j] = buf[j], buf[idx]
            end
        end
    end
    @inbounds for k in 1:m
        s, t, _, pol = group.edges[k]
        W[s, t] = pol == POSITIVE ? buf[k] : -buf[k]
    end
    return nothing
end

"""
    sample_rank_magnitudes(rcld::RankedCausalLoopDiagram;
                           n_samples = 200, scope = rcld.scope,
                           bounds = (0.1, 2.0),
                           indeterminate_bounds = (-2.0, 2.0),
                           rng = Random.default_rng()) -> Vector{Matrix{Float64}}

Sample `n_samples` signed weight matrices `W` compatible with both the polarities and the
ordinal rank partial order of `rcld`.

Each returned matrix `W` uses the `[src, dst]` orientation of [`polarity_matrix`](@ref) and
[`rank_matrix`](@ref) (entry `W[i, j]` is the signed weight of link `i -> j`; transpose to
obtain a `[target, source]` Jacobian / community matrix) and satisfies:

  1. `W[i, j] == 0.0` for absent links and confirmed [`NO_EFFECT`](@ref) (`rank == 0`) links.
  2. `W[i, j] > 0.0` for [`POSITIVE`](@ref) links and `W[i, j] < 0.0` for
     [`NEGATIVE`](@ref) links (with weak [`NONNEGATIVE`](@ref) / [`NONPOSITIVE`](@ref)
     unranked links drawn on `[0, bounds[2])` and `(-bounds[2], 0]` respectively).
  3. Exact strict partial-order preservation `0 < abs(W[e]) < abs(W[f])` for every
     constraint in [`order_polytope_constraints`](@ref)`(rcld; scope = scope)`. Within each
     comparison group, magnitudes are drawn uniformly from the weak-order polytope via
     sorted order statistics partitioned by distinct `|rank|` tiers and randomly permuted
     within tied tiers — yielding zero rejection failures, full support across `bounds`,
     and genuine continuous variation among tied-rank edges.
  4. Unranked [`INDETERMINATE`](@ref) edges are drawn uniformly across
     `indeterminate_bounds` (preserving sign uncertainty rather than coercing them to zero).

```jldoctest
julia> using Random

julia> rcld = ranked_causal_loop_diagram([
           ranked_link(:Water => :Vegetation, 3),
           ranked_link(:Soil => :Vegetation, 1),
           ranked_link(:Grazing => :Vegetation, -2),
           ranked_link(:Fire => :Vegetation, nothing),
       ]);

julia> Ws = sample_rank_magnitudes(rcld; n_samples = 10, rng = Xoshiro(42));

julia> (length(Ws), all(W -> verify_rank_order(rcld, W), Ws))
(10, true)
```
"""
function sample_rank_magnitudes(
        rcld::RankedCausalLoopDiagram;
        n_samples::Integer = 200,
        scope::Symbol = rcld.scope,
        bounds::Tuple{Real, Real} = (0.1, 2.0),
        indeterminate_bounds::Tuple{Real, Real} = (-2.0, 2.0),
        rng::AbstractRNG = Random.default_rng()
    )
    _validate_rank_scope(scope)
    ns = Int(n_samples)
    ns >= 1 || throw(ArgumentError("n_samples must be at least 1; got $(n_samples)."))
    lo = Float64(bounds[1])
    hi = Float64(bounds[2])
    (isfinite(lo) && isfinite(hi) && 0.0 < lo < hi) ||
        throw(
        ArgumentError(
            "bounds must be finite with 0 < bounds[1] < bounds[2]; got $(bounds)."
        )
    )
    ilo = Float64(indeterminate_bounds[1])
    ihi = Float64(indeterminate_bounds[2])
    (isfinite(ilo) && isfinite(ihi) && ilo < ihi) ||
        throw(
        ArgumentError(
            "indeterminate_bounds must be finite with lower < upper; " *
                "got $(indeterminate_bounds)."
        )
    )

    n = nfactors(rcld)
    P = polarity_matrix(rcld)
    R = rank_matrix(rcld)

    groups = _RankedTierGroup[]
    unranked_signed = Tuple{Int, Int, Polarity}[]
    unranked_weak = Tuple{Int, Int, Polarity}[]
    indet_edges = Tuple{Int, Int}[]

    if scope === :target
        for j in 1:n
            target_ranked = Tuple{Int, Int, Int, Polarity}[]
            for i in 1:n
                p = P[i, j]
                r = R[i, j]
                if p == NO_EFFECT
                    continue
                elseif (p == POSITIVE || p == NEGATIVE) && r !== nothing && r != 0
                    push!(target_ranked, (i, j, abs(r), p))
                elseif p == POSITIVE || p == NEGATIVE
                    push!(unranked_signed, (i, j, p))
                elseif p == NONNEGATIVE || p == NONPOSITIVE
                    push!(unranked_weak, (i, j, p))
                else
                    push!(indet_edges, (i, j))
                end
            end
            isempty(target_ranked) || push!(groups, _build_tier_group(target_ranked))
        end
    else
        global_ranked = Tuple{Int, Int, Int, Polarity}[]
        for i in 1:n, j in 1:n
            p = P[i, j]
            r = R[i, j]
            if p == NO_EFFECT
                continue
            elseif (p == POSITIVE || p == NEGATIVE) && r !== nothing && r != 0
                push!(global_ranked, (i, j, abs(r), p))
            elseif p == POSITIVE || p == NEGATIVE
                push!(unranked_signed, (i, j, p))
            elseif p == NONNEGATIVE || p == NONPOSITIVE
                push!(unranked_weak, (i, j, p))
            else
                push!(indet_edges, (i, j))
            end
        end
        isempty(global_ranked) || push!(groups, _build_tier_group(global_ranked))
    end

    span = hi - lo
    ispan = ihi - ilo
    buf = Float64[]
    samples = Vector{Matrix{Float64}}(undef, ns)
    for s_idx in 1:ns
        W = zeros(Float64, n, n)
        for grp in groups
            _sample_group_into!(W, grp, buf, lo, span, rng)
        end
        for (i, j, p) in unranked_signed
            a = lo + span * rand(rng)
            W[i, j] = p == POSITIVE ? a : -a
        end
        for (i, j, p) in unranked_weak
            a = hi * rand(rng)
            W[i, j] = p == NONNEGATIVE ? a : -a
        end
        for (i, j) in indet_edges
            W[i, j] = ilo + ispan * rand(rng)
        end
        samples[s_idx] = W
    end
    return samples
end

"""
    verify_rank_order(rcld::RankedCausalLoopDiagram, W::AbstractMatrix{<:Real};
                      scope = rcld.scope, atol = 0.0) -> Bool

Verify whether a candidate signed weight matrix `W` (in `[src, dst]` orientation matching
[`polarity_matrix`](@ref) and [`rank_matrix`](@ref)) is both sign-compatible with `rcld`
and satisfies every strict partial-order inequality in
[`order_polytope_constraints`](@ref)`(rcld; scope = scope)`.

Specifically, with nonnegative tolerance `atol` (default `0.0`):

  - Every entry of `W` must be finite.
  - Absent and [`NO_EFFECT`](@ref) entries must satisfy `abs(W[i, j]) <= atol`.
  - [`POSITIVE`](@ref) entries must satisfy `W[i, j] > atol` and [`NEGATIVE`](@ref) entries
    must satisfy `W[i, j] < -atol`.
  - [`NONNEGATIVE`](@ref) entries must satisfy `W[i, j] >= -atol` and
    [`NONPOSITIVE`](@ref) entries must satisfy `W[i, j] <= atol`.
  - [`INDETERMINATE`](@ref) entries admit any finite real weight.
  - Every constraint `e < f` in `order_polytope_constraints(rcld; scope = scope)` must
    satisfy `abs(W[e]) + atol < abs(W[f])`.

Throws `DimensionMismatch` if `size(W) != (nfactors(rcld), nfactors(rcld))` and
`ArgumentError` for invalid `scope` or negative/non-finite `atol`.
"""
function verify_rank_order(
        rcld::RankedCausalLoopDiagram,
        W::AbstractMatrix{<:Real};
        scope::Symbol = rcld.scope,
        atol::Real = 0.0
    )
    _validate_rank_scope(scope)
    tol = Float64(atol)
    (isfinite(tol) && tol >= 0.0) ||
        throw(ArgumentError("atol must be finite and nonnegative; got $(atol)."))
    n = nfactors(rcld)
    size(W) == (n, n) ||
        throw(
        DimensionMismatch(
            "weight matrix size $(size(W)) does not match diagram with $(n) factors " *
                "(expected ($(n), $(n)))."
        )
    )
    P = polarity_matrix(rcld)
    for i in 1:n, j in 1:n
        w = Float64(W[i, j])
        isfinite(w) || return false
        p = P[i, j]
        if p == NO_EFFECT
            abs(w) <= tol || return false
        elseif p == POSITIVE
            w > tol || return false
        elseif p == NEGATIVE
            w < -tol || return false
        elseif p == NONNEGATIVE
            w >= -tol || return false
        elseif p == NONPOSITIVE
            w <= tol || return false
        end
    end
    for c in order_polytope_constraints(rcld; scope = scope)
        si = factor_id(rcld, c.weaker_edge[1])
        ti = factor_id(rcld, c.weaker_edge[2])
        sj = factor_id(rcld, c.stronger_edge[1])
        tj = factor_id(rcld, c.stronger_edge[2])
        abs(Float64(W[si, ti])) + tol < abs(Float64(W[sj, tj])) || return false
    end
    return true
end
