# The diagram itself: a pure-Julia labelled multigraph, its builders and its accessors.
#
# A causal loop diagram over a monoid M is, in Baez's formulation [Baez2024](@cite), a graph
# `G` -- a pair of functions source, target from edges to vertices -- together with a
# labelling of the edges by elements of M. Parallel links are kept, not collapsed: two
# pathways from one factor to another are two links, and combining them is a deliberate
# operation (`coarsen`) rather than something the representation does silently.
#
# Following ADR 0009, the core representation is pure Julia with zero `ACSets` or `Catlab`
# dependency. When `Catlab` is loaded, `CausalLoopDiagramsCatlabExt` exposes `to_acset`,
# `from_acset`, `causal_loop_schema`, and genuine Catlab ACSet pushout/coproduct colimits.

"""
    AbstractCausalLoopDiagram

Abstract supertype of causal loop diagrams. Every accessor and analysis function in this
package accepts an `AbstractCausalLoopDiagram`.
"""
abstract type AbstractCausalLoopDiagram end

"""
    CausalLoopDiagram()

A causal loop diagram with `Symbol` factor names, [`Polarity`](@ref) link labels, and
`Bool` delay flags, stored as a pure-Julia labelled multigraph preserving insertion order
of factors and links (including parallel links and self-links).

Build one with [`causal_loop_diagram`](@ref causal_loop_diagram(::AbstractVector)) from a
list of links, or -- when `BayesianNetworks` is loaded -- read one off a Bayesian network
with `causal_loop_diagram(::BayesModel)`.

# Example

```jldoctest
julia> cld = causal_loop_diagram([(:Infection, :Defoliation) => POSITIVE,
                                  (:Defoliation, :Vigour) => NEGATIVE,
                                  delayed((:Vigour, :Infection) => NEGATIVE)]);

julia> factor_names(cld)
3-element Vector{Symbol}:
 :Infection
 :Defoliation
 :Vigour
```
"""
mutable struct CausalLoopDiagram <: AbstractCausalLoopDiagram
    factors::Vector{Symbol}
    factor_index::Dict{Symbol, Int}
    link_source::Vector{Int}
    link_target::Vector{Int}
    link_polarity::Vector{Polarity}
    link_delay::Vector{Bool}
    outgoing::Vector{Vector{Int}}
end

function CausalLoopDiagram()
    return CausalLoopDiagram(
        Symbol[], Dict{Symbol, Int}(), Int[], Int[], Polarity[], Bool[],
        Vector{Int}[]
    )
end

function Base.:(==)(a::CausalLoopDiagram, b::CausalLoopDiagram)
    return a.factors == b.factors && a.link_source == b.link_source &&
        a.link_target == b.link_target && a.link_polarity == b.link_polarity &&
        a.link_delay == b.link_delay
end

function Base.hash(cld::CausalLoopDiagram, h::UInt)
    return hash(
        cld.link_delay,
        hash(
            cld.link_polarity,
            hash(
                cld.link_target,
                hash(
                    cld.link_source,
                    hash(cld.factors, hash(:CausalLoopDiagram, h))
                )
            )
        )
    )
end

function Base.copy(cld::CausalLoopDiagram)
    return CausalLoopDiagram(
        copy(cld.factors), copy(cld.factor_index),
        copy(cld.link_source), copy(cld.link_target),
        copy(cld.link_polarity), copy(cld.link_delay),
        [copy(v) for v in cld.outgoing]
    )
end

# Internal link-table primitives so all modules work over `AbstractCausalLoopDiagram`
# without touching concrete field layouts directly.
_link_source(cld::CausalLoopDiagram, l::Integer) = cld.link_source[Int(l)]
_link_target(cld::CausalLoopDiagram, l::Integer) = cld.link_target[Int(l)]
_link_polarity(cld::CausalLoopDiagram, l::Integer) = cld.link_polarity[Int(l)]
_link_delay(cld::CausalLoopDiagram, l::Integer) = cld.link_delay[Int(l)]

# Link specifications
#####################

"""
    LinkSpec(source, target, polarity; delay = false)

One link of a diagram as a value, which is what
[`causal_loop_diagram`](@ref causal_loop_diagram(::AbstractVector)) takes a list of.
`(source, target) => polarity` is read as one of these, and [`delayed`](@ref) marks it as
crossing a delay.
"""
struct LinkSpec
    source::Symbol
    target::Symbol
    polarity::Polarity
    delay::Bool
end

function LinkSpec(source::Symbol, target::Symbol, polarity::Polarity; delay::Bool = false)
    return LinkSpec(source, target, polarity, delay)
end

LinkSpec(s::LinkSpec) = s
function LinkSpec(p::Pair{<:Tuple{Symbol, Symbol}, Polarity})
    return LinkSpec(first(first(p)), last(first(p)), last(p), false)
end

"""
    link(source, target, polarity; delay = false) -> LinkSpec

A link specification, the same thing as `(source, target) => polarity` with a name.
"""
function link(source::Symbol, target::Symbol, polarity::Polarity; delay::Bool = false)
    return LinkSpec(source, target, polarity, delay)
end

"""
    delayed(spec) -> LinkSpec

Mark a link as crossing a delay: the effect of the source on the target is not felt in the
same period. `spec` is a [`LinkSpec`](@ref) or a `(source, target) => polarity` pair.

The mark is what separates the two kinds of feedback loop. A loop with a delay in it is a
loop a dynamic Bayesian network represents directly, the delayed link becoming a lagged
input. A loop with no delay anywhere asserts that everything in it happens at once, and no
Bayesian network, static or dynamic, can hold it without an extra assumption; see
[`delayed_loops`](@ref) and [`instantaneous_loops`](@ref).

```jldoctest
julia> delayed((:Vigour, :Infection) => NEGATIVE)
LinkSpec(:Vigour, :Infection, -, true)
```
"""
delayed(spec) = (s = LinkSpec(spec); LinkSpec(s.source, s.target, s.polarity, true))

# Builders
##########

"""
    add_factor!(cld, name::Symbol) -> Int

The part id of the factor called `name`, adding it if the diagram does not have it yet.
Idempotent, so a diagram never acquires two factors with the same name.
"""
function add_factor!(cld::CausalLoopDiagram, name::Symbol)
    existing = get(cld.factor_index, name, 0)
    existing == 0 || return existing
    push!(cld.factors, name)
    id = length(cld.factors)
    cld.factor_index[name] = id
    push!(cld.outgoing, Int[])
    return id
end

"""
    add_link!(cld, source::Symbol, target::Symbol, polarity::Polarity; delay = false) -> Int
    add_link!(cld, spec::LinkSpec) -> Int

Add a link and return its part id, adding either endpoint if the diagram does not carry it
yet. A link parallel to an existing one is added as a second link rather than merged; use
[`coarsen`](@ref) to combine them.
"""
function add_link!(
        cld::CausalLoopDiagram, source::Symbol, target::Symbol,
        polarity::Polarity; delay::Bool = false
    )
    s = add_factor!(cld, source)
    t = add_factor!(cld, target)
    push!(cld.link_source, s)
    push!(cld.link_target, t)
    push!(cld.link_polarity, polarity)
    push!(cld.link_delay, delay)
    id = length(cld.link_source)
    push!(cld.outgoing[s], id)
    return id
end

function add_link!(cld::AbstractCausalLoopDiagram, spec::LinkSpec)
    return add_link!(cld, spec.source, spec.target, spec.polarity; delay = spec.delay)
end

"""
    causal_loop_diagram(links; factors = Symbol[]) -> CausalLoopDiagram

The diagram with these links, each a [`LinkSpec`](@ref) or a
`(source, target) => polarity` pair. Factors appear in the order they are first mentioned,
after any named in `factors`, which is how an isolated factor is included and how the order
of the rows of [`polarity_matrix`](@ref) is fixed.

```jldoctest
julia> cld = causal_loop_diagram([(:Rain, :Grass) => POSITIVE,
                                  (:Grass, :Sheep) => POSITIVE,
                                  delayed((:Sheep, :Grass) => NEGATIVE)]);

julia> nfactors(cld), nlinks(cld)
(3, 3)
```
"""
function causal_loop_diagram(
        links::AbstractVector;
        factors::AbstractVector{Symbol} = Symbol[]
    )
    cld = CausalLoopDiagram()
    for f in factors
        add_factor!(cld, f)
    end
    for spec in links
        add_link!(cld, LinkSpec(spec))
    end
    return cld
end

# Accessors
###########

"""
    nfactors(cld) -> Int

The number of factors.
"""
nfactors(cld::CausalLoopDiagram) = length(cld.factors)

"""
    nlinks(cld) -> Int

The number of links, counting parallel links separately.
"""
nlinks(cld::CausalLoopDiagram) = length(cld.link_source)

"""
    factor_names(cld) -> Vector{Symbol}

The names of the factors in part-id order, which is the order they were added in.
"""
factor_names(cld::CausalLoopDiagram) = copy(cld.factors)

"""
    factor_name(cld, f::Integer) -> Symbol

The name of factor `f`.
"""
factor_name(cld::CausalLoopDiagram, f::Integer) = cld.factors[Int(f)]

"""
    has_factor(cld, name::Symbol) -> Bool

Whether the diagram carries a factor of this name.
"""
has_factor(cld::CausalLoopDiagram, name::Symbol) = haskey(cld.factor_index, name)

"""
    factor_id(cld, name::Symbol) -> Int

The part id of the factor called `name`. Throws [`UnknownFactorError`](@ref) if there is
none.
"""
function factor_id(cld::CausalLoopDiagram, name::Symbol)
    id = get(cld.factor_index, name, 0)
    id == 0 && throw(UnknownFactorError(name, factor_names(cld)))
    return id
end

"""
    link_table(cld) -> Vector{<:NamedTuple}

Every link in part-id order as a named tuple `(; source, target, polarity, delay)`, with
its endpoints named. This is the form the figures and the vignette tables read.
"""
function link_table(cld::AbstractCausalLoopDiagram)
    return [
        (
            source = factor_name(cld, _link_source(cld, l)),
            target = factor_name(cld, _link_target(cld, l)),
            polarity = _link_polarity(cld, l),
            delay = _link_delay(cld, l),
        ) for l in 1:nlinks(cld)
    ]
end

# The ids of the links from `s` to `t` (part ids of factors).
function _links_between(cld::CausalLoopDiagram, s::Integer, t::Integer)
    ti = Int(t)
    return [l for l in cld.outgoing[Int(s)] if cld.link_target[l] == ti]
end

function _links_between(cld::AbstractCausalLoopDiagram, s::Integer, t::Integer)
    si, ti = Int(s), Int(t)
    return [
        l
            for l in 1:nlinks(cld)
            if _link_source(cld, l) == si && _link_target(cld, l) == ti
    ]
end

"""
    has_link(cld, source::Symbol, target::Symbol) -> Bool

Whether the diagram has at least one link from `source` to `target`. Throws
[`UnknownFactorError`](@ref) if either name is not a factor.

This is not the same question as whether [`link_polarity`](@ref) is
[`NO_EFFECT`](@ref): a link can be present and carry no effect.
"""
function has_link(cld::AbstractCausalLoopDiagram, source::Symbol, target::Symbol)
    return !isempty(_links_between(cld, factor_id(cld, source), factor_id(cld, target)))
end

"""
    link_polarity(cld, source::Symbol, target::Symbol) -> Polarity

The polarity of the dependence of `target` on `source`: the sum, in the rig of
[`Polarity`](@ref), of the polarities of the parallel links between them. With no link at
all the sum is empty and the answer is [`NO_EFFECT`](@ref), the additive unit; use
[`has_link`](@ref) to tell that case from a link that carries no effect.

Two parallel links of opposite sign give [`INDETERMINATE`](@ref), which is the honest
answer: the diagram says the two pathways disagree and says nothing about which wins.
"""
function link_polarity(cld::AbstractCausalLoopDiagram, source::Symbol, target::Symbol)
    ls = _links_between(cld, factor_id(cld, source), factor_id(cld, target))
    return isempty(ls) ? NO_EFFECT : reduce(+, (_link_polarity(cld, l) for l in ls))
end

"""
    link_delay(cld, source::Symbol, target::Symbol) -> Bool

Whether any link from `source` to `target` crosses a delay (see [`delayed`](@ref)).
"""
function link_delay(cld::AbstractCausalLoopDiagram, source::Symbol, target::Symbol)
    ls = _links_between(cld, factor_id(cld, source), factor_id(cld, target))
    return any(l -> _link_delay(cld, l), ls)
end

"""
    polarity_matrix(cld) -> Matrix{Polarity}

The diagram as a square matrix over the rig of [`Polarity`](@ref): entry `(i, j)` is the
polarity of the link from factor `i` to factor `j`, in the order of
[`factor_names`](@ref), and [`NO_EFFECT`](@ref) where there is no link.

Matrix multiplication over this rig then does what it does for an ordinary adjacency
matrix: the `(i, j)` entry of the `n`-th power is the sum of the polarities of the paths of
length `n` from `i` to `j`, so a diagonal entry of a power is a loop polarity, summed over
the loops of that length.
"""
function polarity_matrix(cld::AbstractCausalLoopDiagram)
    n = nfactors(cld)
    m = fill(NO_EFFECT, n, n)
    for l in 1:nlinks(cld)
        s = _link_source(cld, l)
        t = _link_target(cld, l)
        m[s, t] += _link_polarity(cld, l)
    end
    return m
end

"""
    delay_matrix(cld) -> Matrix{Bool}

Entry `(i, j)` is whether any link from factor `i` to factor `j` crosses a delay, in the
order of [`factor_names`](@ref).
"""
function delay_matrix(cld::AbstractCausalLoopDiagram)
    n = nfactors(cld)
    m = falses(n, n)
    for l in 1:nlinks(cld)
        if _link_delay(cld, l)
            m[_link_source(cld, l), _link_target(cld, l)] = true
        end
    end
    return m
end

function Base.show(io::IO, cld::AbstractCausalLoopDiagram)
    print(io, "CausalLoopDiagram(", nfactors(cld), " factors, ", nlinks(cld), " links)")
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", cld::AbstractCausalLoopDiagram)
    println(
        io, "CausalLoopDiagram with ", nfactors(cld), " factors and ", nlinks(cld),
        " links"
    )
    for row in link_table(cld)
        println(
            io, "  ", row.source, " -(", polarity_symbol(row.polarity), ")-> ",
            row.target, row.delay ? "  (delayed)" : ""
        )
    end
    return nothing
end
