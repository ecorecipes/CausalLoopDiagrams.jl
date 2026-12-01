# Weak-dependency extension bridging `CausalLoopDiagrams.jl` and `BayesianNetworks.jl`:
#   - `CausalLoopDiagrams.causal_loop_diagram(m::BayesModel; ...)` (structural & observational
#     extraction) and `CausalLoopDiagrams.causal_loop_diagram(dm::DynamicBayesModel; ...)`
#     (dynamic transition template lag collapse).
#   - `BayesianNetworks.to_graphviz(cld::AbstractCausalLoopDiagram; ...)` returning a
#     `BayesianNetworks.Graphviz.Graph` for SVG/PNG rendering.
#   - `BayesianNetworks.inputs(o::OpenCausalLoopDiagram)` forwarding to
#     `CausalLoopDiagrams.input_variables(o)` with zero export clashes.
module CausalLoopDiagramsBayesianNetworksExt

using BayesianNetworks: BayesianNetworks, BayesModel, DynamicBayesModel, FiniteKernel,
                        Graphviz, syntax, variables, variable_name, mechanisms, target,
                        kernel, conditional, transition_network
using CausalLoopDiagrams
using CausalLoopDiagrams: DEFAULT_ATOL, _prepare_dot_data

# Apply the caller's declarations about state order to a polarity read off a table.
# `NO_EFFECT` (statistical independence) does not depend on state ordering and is kept.
function _declared(p::Polarity, source::Symbol, target::Symbol,
                   unordered::AbstractVector{Symbol}, reversed::AbstractVector{Symbol})
    p == NO_EFFECT && return NO_EFFECT
    (source in unordered || target in unordered) && return INDETERMINATE
    source in reversed && (p = -p)
    target in reversed && (p = -p)
    return p
end

"""
    causal_loop_diagram(m::BayesModel; mode = :structural, unordered = Symbol[],
                        reversed = Symbol[], atol = DEFAULT_ATOL, kwargs...)

The causal loop diagram of a `BayesianNetworks.BayesModel` with its kernels bound: one
factor per variable, in variable-id order, and one link per arc, labelled with the direction
in which the arc moves (see [`polarity`](@ref CausalLoopDiagrams.polarity(::FiniteKernel, ::Integer))).
Requires `BayesianNetworks` to be loaded (`CausalLoopDiagramsBayesianNetworksExt`).

`mode` picks which question the labels answer.

  - `:structural` (the default) reads each mechanism's own table, one link per input, with
    the other parents held fixed. This is the interventional reading: the sign is what
    `do_intervention` on the parent would move. A variable wired to a mechanism twice gets
    two parallel links, which [`link_polarity`](@ref CausalLoopDiagrams.link_polarity) then
    sums.
  - `:observational` reads `conditional(m, child, parent)` for each arc of the graph
    instead, so the sign is the direction in which the two move together, confounding and
    all. This enumerates the joint, so it is capped the way
    `BayesianNetworks.conditional` is capped; `kwargs` (for instance `max_states`,
    `evidence`) are forwarded to it and are otherwise unused.

The declared order of a variable's states is what "rises" means, so two keywords say where
that order is not the quantity the diagram is about.

  - `reversed` names the variables whose states run the other way -- declared best to worst
    when the diagram is about badness, say. Each reversed endpoint flips the sign of every
    link into and out of it.
  - `unordered` names the variables whose states carry no order at all: a platform choice,
    a delivery route, a species identity. Every live (non-[`NO_EFFECT`](@ref CausalLoopDiagrams.NO_EFFECT))
    link touching one is [`INDETERMINATE`](@ref CausalLoopDiagrams.INDETERMINATE), while
    [`NO_EFFECT`](@ref CausalLoopDiagrams.NO_EFFECT) (statistical independence, which does
    not depend on state ordering) is preserved. A diagram over a decision with incomparable
    options has little to say, and saying so is the point.

Unbound mechanisms raise `BayesianNetworks.MissingKernelError` from `kernel`, unchanged.
"""
function CausalLoopDiagrams.causal_loop_diagram(m::BayesModel; mode::Symbol=:structural,
                                                unordered::AbstractVector{Symbol}=Symbol[],
                                                reversed::AbstractVector{Symbol}=Symbol[],
                                                atol::Real=DEFAULT_ATOL, kwargs...)
    mode in (:structural, :observational) ||
        throw(ArgumentError("mode is :structural or :observational; got $(repr(mode))."))
    bn = syntax(m)
    cld = CausalLoopDiagram()
    for v in variables(bn)
        add_factor!(cld, variable_name(bn, v))
    end
    if mode === :structural
        for mech in mechanisms(bn)
            child = variable_name(bn, target(bn, mech))
            k = kernel(m, child)
            for (position, p) in enumerate(BayesianNetworks.inputs(bn, mech))
                parent = variable_name(bn, p)
                add_link!(cld, parent, child,
                          _declared(polarity(k, position; atol=atol), parent, child,
                                    unordered, reversed))
            end
        end
    else
        for mech in mechanisms(bn)
            child = variable_name(bn, target(bn, mech))
            for p in unique(BayesianNetworks.inputs(bn, mech))
                parent = variable_name(bn, p)
                k = conditional(m, child, parent; kwargs...)
                add_link!(cld, parent, child,
                          _declared(polarity(k, 1; atol=atol), parent, child, unordered,
                                    reversed))
            end
        end
    end
    return cld
end

"""
    causal_loop_diagram(dm::DynamicBayesModel; kwargs...) -> CausalLoopDiagram

The causal loop diagram of a `BayesianNetworks.DynamicBayesModel`'s transition template,
with the time index quotiented away: one factor per template variable, a lagged input
`X[t-k]` of `Y` becoming a **delayed** link from `X` to `Y`, and a same-slice input an
ordinary one. Requires `BayesianNetworks` to be loaded
(`CausalLoopDiagramsBayesianNetworksExt`).

This is the direction that recovers the loops. A dynamic Bayesian network is a Bayesian
network, so its transition template is acyclic and carries no loop; collapsing the slices
puts the loops back, and the ones that come back are exactly the delayed ones. Persistence
of a variable from one slice to the next becomes a self-link, which is the shortest
feedback loop there is.

Equivalent to `collapse_lags(causal_loop_diagram(transition_network(dm); kwargs...))`;
`kwargs` are those of
[`causal_loop_diagram`](@ref CausalLoopDiagrams.causal_loop_diagram(::BayesModel)).
"""
function CausalLoopDiagrams.causal_loop_diagram(dm::DynamicBayesModel; kwargs...)
    return collapse_lags(CausalLoopDiagrams.causal_loop_diagram(transition_network(dm);
                                                                kwargs...))
end

function _to_graphviz(cld::AbstractCausalLoopDiagram; highlight=nothing, groups=nothing,
                      rankdir::AbstractString="LR", name::AbstractString="G",
                      graph_attrs::AbstractDict=Dict{Symbol,String}(),
                      node_attrs::AbstractDict=Dict{Symbol,String}(),
                      edge_attrs::AbstractDict=Dict{Symbol,String}())
    spec = _prepare_dot_data(cld; highlight=highlight, groups=groups, rankdir=rankdir,
                             name=name, graph_attrs=graph_attrs, node_attrs=node_attrs,
                             edge_attrs=edge_attrs)
    stmts = Graphviz.Statement[]
    for (cname, cattrs, inside) in spec.clusters
        members = Graphviz.Statement[Graphviz.Node("f$(fid)",
                                                   Dict{Symbol,String}(:label => string(nm)))
                                     for (fid, nm) in inside]
        push!(stmts, Graphviz.Subgraph(cname, members; graph_attrs=cattrs))
    end
    for (fid, nm) in spec.free_nodes
        push!(stmts, Graphviz.Node("f$(fid)", Dict{Symbol,String}(:label => string(nm))))
    end
    for (s, t, eattrs) in spec.edges
        push!(stmts, Graphviz.Edge(["f$(s)", "f$(t)"], eattrs))
    end
    return Graphviz.Digraph(spec.name, stmts; prog="dot", graph_attrs=spec.graph_attrs,
                            node_attrs=spec.node_attrs, edge_attrs=spec.edge_attrs)
end

"""
    to_graphviz(cld::AbstractCausalLoopDiagram; kwargs...) -> Graphviz.Graph

Draw a causal loop diagram as a `BayesianNetworks.Graphviz.Graph`: one node per factor and
one edge per link, the edge labelled with the polarity's symbol (`+`, `-`, `0`, `?`, `0+` or
`0-`), coloured green for [`POSITIVE`](@ref CausalLoopDiagrams.POSITIVE), red for
[`NEGATIVE`](@ref CausalLoopDiagrams.NEGATIVE) and grey for
[`NO_EFFECT`](@ref CausalLoopDiagrams.NO_EFFECT) /
[`INDETERMINATE`](@ref CausalLoopDiagrams.INDETERMINATE), and dashed when the link crosses a
delay. Requires `BayesianNetworks` to be loaded (`CausalLoopDiagramsBayesianNetworksExt`);
for pure-Julia DOT source without `BayesianNetworks`, use
[`to_dot`](@ref CausalLoopDiagrams.to_dot).

Keyword arguments:

  - `highlight`: a [`Loop`](@ref CausalLoopDiagrams.Loop), or a vector of factor names read
    as one, whose links are drawn heavier. This is how a figure points at the loop the text
    is about.
  - `groups`: an iterable of `label => factor names` pairs, each drawn as a labelled box
    (a Graphviz cluster) around those factors. Naming a factor the diagram does not have
    raises [`UnknownFactorError`](@ref CausalLoopDiagrams.UnknownFactorError), and naming
    one in two groups raises `ArgumentError`.
  - `rankdir = "LR"`, `name = "G"`, and `graph_attrs`, `node_attrs`, `edge_attrs`
    (dictionaries merged over the defaults), as in `BayesianNetworks`' own `to_graphviz`.

Render with `show(io, MIME"image/svg+xml"(), g)` or
`BayesianNetworks.Graphviz.run_graphviz`, which is how the vignettes write their PNGs.
"""
function BayesianNetworks.to_graphviz(cld::AbstractCausalLoopDiagram; highlight=nothing,
                                      groups=nothing, rankdir::AbstractString="LR",
                                      name::AbstractString="G",
                                      graph_attrs::AbstractDict=Dict{Symbol,String}(),
                                      node_attrs::AbstractDict=Dict{Symbol,String}(),
                                      edge_attrs::AbstractDict=Dict{Symbol,String}())
    return _to_graphviz(cld; highlight=highlight, groups=groups, rankdir=rankdir,
                        name=name, graph_attrs=graph_attrs, node_attrs=node_attrs,
                        edge_attrs=edge_attrs)
end

"""
    inputs(o::OpenCausalLoopDiagram) -> Vector{Symbol}

The ordered input interface variables of `o`. Extends `BayesianNetworks.inputs` when
`BayesianNetworks` is loaded (`CausalLoopDiagramsBayesianNetworksExt`); see also
[`input_variables`](@ref CausalLoopDiagrams.input_variables).
"""
BayesianNetworks.inputs(o::OpenCausalLoopDiagram) = CausalLoopDiagrams.inputs(o)

end # module CausalLoopDiagramsBayesianNetworksExt
