# Pure-Julia Graphviz DOT export for causal loop diagrams, plus weak-extension dispatch
# for `BayesianNetworks.to_graphviz` (`ext/CausalLoopDiagramsBayesianNetworksExt.jl`).
#
# The notation: colour carries the polarity and dashing carries the delay. Those are
# separate channels on purpose, because the two things a reader needs from a causal loop
# diagram are which way each link pushes and which links cross a period boundary, and a
# single channel cannot hold both.

const _GV_FONT = "Helvetica"

const _POLARITY_COLOUR = Dict(POSITIVE => "darkgreen", NEGATIVE => "firebrick",
                              NO_EFFECT => "grey70", INDETERMINATE => "grey40",
                              NONNEGATIVE => "mediumseagreen", NONPOSITIVE => "indianred")

_gv_string(x) = x isa AbstractString ? String(x) : string(x)

function _gv_sorted_attrs(d::AbstractDict)
    return OrderedDict{Symbol,String}(Symbol(k) => _gv_string(d[k])
                                      for k in sort!(collect(keys(d)); by=Symbol))
end

# The consecutive pairs of a loop, closing link included.
function _loop_pairs(loop::Loop)
    n = length(loop.factors)
    return Set((loop.factors[i], loop.factors[mod1(i + 1, n)]) for i in 1:n)
end

function _cluster_attrs(label)
    return OrderedDict{Symbol,String}(:color => "grey60", :fontcolor => "grey25",
                                      :fontsize => "11", :label => _gv_string(label),
                                      :labeljust => "l", :margin => "10",
                                      :style => "rounded")
end

# Shared validation and Graphviz specification builder used by both pure-Julia `to_dot` and
# `CausalLoopDiagramsBayesianNetworksExt`'s `BayesianNetworks.to_graphviz`.
function _prepare_dot_data(cld::AbstractCausalLoopDiagram; highlight=nothing,
                           groups=nothing, rankdir::AbstractString="LR",
                           name::AbstractString="G",
                           graph_attrs::AbstractDict=Dict{Symbol,String}(),
                           node_attrs::AbstractDict=Dict{Symbol,String}(),
                           edge_attrs::AbstractDict=Dict{Symbol,String}())
    marked = if highlight === nothing
        Set{Tuple{Symbol,Symbol}}()
    elseif highlight isa Loop
        _loop_pairs(highlight)
    else
        names = collect(Symbol, highlight)
        Set((names[i], names[mod1(i + 1, length(names))]) for i in 1:length(names))
    end

    clusters = Tuple{String,OrderedDict{Symbol,String},Vector{Tuple{Int,Symbol}}}[]
    boxed = Set{Symbol}()
    if groups !== nothing
        for (i, group) in enumerate(groups)
            label, members = first(group), last(group)
            inside = Tuple{Int,Symbol}[]
            for nm in members
                f = Symbol(nm)
                has_factor(cld, f) ||
                    throw(UnknownFactorError(f, collect(factor_names(cld))))
                f in boxed &&
                    throw(ArgumentError("factor $(repr(f)) is in two groups; each factor " *
                                        "belongs to at most one box."))
                push!(boxed, f)
                push!(inside, (factor_id(cld, f), f))
            end
            push!(clusters, ("cluster_$(i)", _cluster_attrs(label), inside))
        end
    end

    free_nodes = Tuple{Int,Symbol}[]
    for f in 1:nfactors(cld)
        nm = factor_name(cld, f)
        nm in boxed || push!(free_nodes, (f, nm))
    end

    edges = Tuple{Int,Int,OrderedDict{Symbol,String}}[]
    for l in 1:nlinks(cld)
        s = _link_source(cld, l)
        t = _link_target(cld, l)
        p = _link_polarity(cld, l)
        colour = _POLARITY_COLOUR[p]
        attrs = Dict{Symbol,String}(:label => " " * polarity_symbol(p),
                                    :color => colour, :fontcolor => colour)
        _link_delay(cld, l) && (attrs[:style] = "dashed")
        (factor_name(cld, s), factor_name(cld, t)) in marked && (attrs[:penwidth] = "2.2")
        push!(edges, (s, t, _gv_sorted_attrs(attrs)))
    end

    g_attrs = _gv_sorted_attrs(merge(Dict{Symbol,String}(:rankdir => String(rankdir),
                                                         :fontname => _GV_FONT),
                                     Dict{Symbol,String}(Symbol(k) => _gv_string(v)
                                                         for (k, v) in graph_attrs)))
    n_attrs = _gv_sorted_attrs(merge(Dict{Symbol,String}(:shape => "ellipse",
                                                         :fontname => _GV_FONT,
                                                         :style => "filled",
                                                         :fillcolor => "white",
                                                         :margin => "0.1,0.05"),
                                     Dict{Symbol,String}(Symbol(k) => _gv_string(v)
                                                         for (k, v) in node_attrs)))
    e_attrs = _gv_sorted_attrs(merge(Dict{Symbol,String}(:arrowsize => "0.7",
                                                         :fontsize => "11",
                                                         :fontname => _GV_FONT),
                                     Dict{Symbol,String}(Symbol(k) => _gv_string(v)
                                                         for (k, v) in edge_attrs)))
    return (; name=String(name), clusters, free_nodes, edges, graph_attrs=g_attrs,
            node_attrs=n_attrs, edge_attrs=e_attrs)
end

function _dot_attrs(io::IO, attrs::OrderedDict{Symbol,String}, indent::Int=0;
                    pre::String="", post::String="")
    isempty(attrs) && return nothing
    print(io, " "^indent, pre, " [")
    for (i, (key, value)) in enumerate(attrs)
        i > 1 && print(io, ",")
        print(io, key, "=\"", value, "\"")
    end
    print(io, "]", post)
    return nothing
end

"""
    to_dot(cld::AbstractCausalLoopDiagram; kwargs...) -> String

Serialise a causal loop diagram directly to Graphviz DOT source in pure Julia (requiring no
`BayesianNetworks` or `Graphviz_jll`): one node per factor and one edge per link, the edge
labelled with the polarity's symbol (`+`, `-`, `0`, `?`, `0+` or `0-`), coloured green for
[`POSITIVE`](@ref), red for [`NEGATIVE`](@ref), muted green/red for [`NONNEGATIVE`](@ref)
and [`NONPOSITIVE`](@ref), grey for [`NO_EFFECT`](@ref) and [`INDETERMINATE`](@ref), and
dashed when the link crosses a delay.

Keyword arguments match `BayesianNetworks.to_graphviz`:

  - `highlight`: a [`Loop`](@ref), or a vector of factor names read as one, whose links are
    drawn heavier (`penwidth="2.2"`).
  - `groups`: an iterable of `label => factor names` pairs, each drawn as a labelled
    Graphviz cluster box around those factors. Naming an unknown factor raises
    [`UnknownFactorError`](@ref), and naming one in two groups raises `ArgumentError`.
  - `rankdir = "LR"`, `name = "G"`, and `graph_attrs`, `node_attrs`, `edge_attrs`
    (dictionaries merged over the defaults).

When `BayesianNetworks` is loaded (`CausalLoopDiagramsBayesianNetworksExt`),
`BayesianNetworks.to_graphviz(cld; kwargs...)` produces the corresponding
`BayesianNetworks.Graphviz.Graph` object for SVG/PNG rendering.
"""
function to_dot(cld::AbstractCausalLoopDiagram; highlight=nothing, groups=nothing,
                rankdir::AbstractString="LR", name::AbstractString="G",
                graph_attrs::AbstractDict=Dict{Symbol,String}(),
                node_attrs::AbstractDict=Dict{Symbol,String}(),
                edge_attrs::AbstractDict=Dict{Symbol,String}())
    spec = _prepare_dot_data(cld; highlight=highlight, groups=groups, rankdir=rankdir,
                             name=name, graph_attrs=graph_attrs, node_attrs=node_attrs,
                             edge_attrs=edge_attrs)
    io = IOBuffer()
    println(io, "digraph ", spec.name, " {")
    _dot_attrs(io, spec.graph_attrs, 2; pre="graph", post=";\n")
    _dot_attrs(io, spec.node_attrs, 2; pre="node", post=";\n")
    _dot_attrs(io, spec.edge_attrs, 2; pre="edge", post=";\n")
    for (cname, cattrs, inside) in spec.clusters
        println(io, "  subgraph ", cname, " {")
        _dot_attrs(io, cattrs, 4; pre="graph", post=";\n")
        for (fid, nm) in inside
            println(io, "    f", fid, " [label=\"", nm, "\"];")
        end
        println(io, "  }")
    end
    for (fid, nm) in spec.free_nodes
        println(io, "  f", fid, " [label=\"", nm, "\"];")
    end
    for (s, t, eattrs) in spec.edges
        print(io, "  f", s, " -> f", t)
        _dot_attrs(io, eattrs)
        println(io, ";")
    end
    println(io, "}")
    return String(take!(io))
end

# Unexported forwarding helper so `CausalLoopDiagrams.to_graphviz(cld; ...)` delegates cleanly
# to `CausalLoopDiagramsBayesianNetworksExt` without creating an export clash with
# `BayesianNetworks.to_graphviz`.
function to_graphviz(cld::AbstractCausalLoopDiagram; kwargs...)
    ext = Base.get_extension(CausalLoopDiagrams, :CausalLoopDiagramsBayesianNetworksExt)
    ext === nothing &&
        throw(ArgumentError("to_graphviz requires BayesianNetworks to be loaded " *
                            "(run `using BayesianNetworks`). For pure-Julia DOT output, " *
                            "use `to_dot`."))
    return ext._to_graphviz(cld; kwargs...)
end
