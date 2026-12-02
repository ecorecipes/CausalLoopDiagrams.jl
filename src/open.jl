# Open causal loop diagrams, variable refinement, and Baez–Chaudhuri emergent feedback
# homology (ADR 0009 compliant: Catlab-free core, with genuine Catlab ACSet pushout and
# coproduct implementations in `ext/CausalLoopDiagramsCatlabExt.jl`).
#
# In Baez and Chaudhuri (2025, *Graphs With Polarities*), a causal loop diagram gains
# compositional structure via open labelled graphs (structured cospans glued along shared
# interface factors), refining morphisms (`refine_variable`), and a Mayer–Vietoris homology
# that counts the independent feedback cycles acquired by composition that neither
# subsystem possessed alone.

"""
    OpenCausalLoopDiagram(apex, inputs, outputs)

An open causal loop diagram: a [`CausalLoopDiagram`](@ref) (`apex`) equipped with ordered
lists of `inputs` and `outputs` interface factor names.

All factor names in `inputs` and `outputs` must exist in `apex` (otherwise
[`UnknownFactorError`](@ref) is thrown), and `inputs` must not contain duplicates
(`ArgumentError`). Output names may repeat (implicit fan-out).

Build one with [`open_cld`](@ref); inspect with [`apex`](@ref),
[`input_variables`](@ref), [`outputs`](@ref) ([`output_variables`](@ref)) and
[`interface_variables`](@ref) (and `BayesianNetworks.inputs` when `BayesianNetworks` is
loaded); combine with [`compose_open`](@ref), [`glue_open`](@ref), [`otimes_open`](@ref)
(or their Catlab ACSet colimit counterparts [`compose_open_catlab`](@ref),
[`glue_open_catlab`](@ref), [`otimes_open_catlab`](@ref) when `Catlab` is loaded).
"""
struct OpenCausalLoopDiagram
    apex::CausalLoopDiagram
    inputs::Vector{Symbol}
    outputs::Vector{Symbol}

    function OpenCausalLoopDiagram(
            apex::CausalLoopDiagram,
            inputs::AbstractVector{Symbol},
            outputs::AbstractVector{Symbol}
        )
        ins = collect(Symbol, inputs)
        outs = collect(Symbol, outputs)
        for v in ins
            has_factor(apex, v) || throw(UnknownFactorError(v, factor_names(apex)))
        end
        for v in outs
            has_factor(apex, v) || throw(UnknownFactorError(v, factor_names(apex)))
        end
        allunique(ins) ||
            throw(ArgumentError("duplicate input variable in OpenCausalLoopDiagram: $(ins)"))
        return new(apex, ins, outs)
    end
end

function Base.:(==)(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram)
    return a.apex == b.apex && a.inputs == b.inputs && a.outputs == b.outputs
end

function Base.show(io::IO, o::OpenCausalLoopDiagram)
    print(
        io, "OpenCausalLoopDiagram(", nfactors(o.apex), " factors, ", nlinks(o.apex),
        " links; inputs=", o.inputs, ", outputs=", o.outputs, ")"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", o::OpenCausalLoopDiagram)
    println(
        io, "OpenCausalLoopDiagram with ", nfactors(o.apex), " factors and ",
        nlinks(o.apex), " links"
    )
    println(io, "  inputs:  ", o.inputs)
    println(io, "  outputs: ", o.outputs)
    for row in link_table(o.apex)
        println(
            io, "  ", row.source, " -(", polarity_symbol(row.polarity), ")-> ",
            row.target, row.delay ? "  (delayed)" : ""
        )
    end
    return nothing
end

"""
    open_cld(cld; inputs = Symbol[], outputs = Symbol[]) -> OpenCausalLoopDiagram
    open_cld(cld, inputs, outputs) -> OpenCausalLoopDiagram

Wrap a causal loop diagram as an [`OpenCausalLoopDiagram`](@ref) with the declared `inputs`
and `outputs` interface variables. All named interface variables must exist in `cld`, and
`inputs` must be unique.
"""
function open_cld(
        cld::AbstractCausalLoopDiagram;
        inputs::AbstractVector{Symbol} = Symbol[],
        outputs::AbstractVector{Symbol} = Symbol[]
    )
    ap = cld isa CausalLoopDiagram ? cld : coarsen(cld, identity; combine = false)
    return OpenCausalLoopDiagram(ap, inputs, outputs)
end

function open_cld(
        cld::AbstractCausalLoopDiagram,
        inputs::AbstractVector{Symbol},
        outputs::AbstractVector{Symbol}
    )
    return open_cld(cld; inputs = inputs, outputs = outputs)
end

"""
    apex(o::OpenCausalLoopDiagram) -> CausalLoopDiagram

The underlying [`CausalLoopDiagram`](@ref) of an open diagram.
"""
apex(o::OpenCausalLoopDiagram) = o.apex

"""
    input_variables(o::OpenCausalLoopDiagram) -> Vector{Symbol}

The ordered input interface variables of `o`. When `BayesianNetworks` is loaded,
`BayesianNetworks.inputs(o)` returns the same vector.
"""
input_variables(o::OpenCausalLoopDiagram) = copy(o.inputs)

# Unexported core helper so `CausalLoopDiagrams.inputs(o)` always works without causing an
# export clash with `BayesianNetworks.inputs`.
inputs(o::OpenCausalLoopDiagram) = copy(o.inputs)

"""
    outputs(o::OpenCausalLoopDiagram) -> Vector{Symbol}

The ordered output interface variables of `o`.
"""
outputs(o::OpenCausalLoopDiagram) = copy(o.outputs)

"""
    output_variables(o::OpenCausalLoopDiagram) -> Vector{Symbol}

Alias for [`outputs`](@ref)`(o)`: the ordered output interface variables of `o`.
"""
output_variables(o::OpenCausalLoopDiagram) = copy(o.outputs)

"""
    interface_variables(o::OpenCausalLoopDiagram) -> Vector{Symbol}

The unique interface factor names of `o`, inputs followed by outputs.
"""
interface_variables(o::OpenCausalLoopDiagram) = unique(vcat(o.inputs, o.outputs))

# Interface alignment and gluing helpers
########################################

# Parse `shared` into validated `va => vb` factor-name pairs to glue in a pushout of `a`
# and `b`. When `shared === nothing`, performs strict sequential alignment
# `outputs(a) == inputs(b)`.
function _parse_shared_pairs(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram, shared)
    pairs = Pair{Symbol, Symbol}[]
    if shared === nothing
        a.outputs == b.inputs ||
            throw(
            ArgumentError(
                "cannot sequentially compose OpenCausalLoopDiagrams: " *
                    "outputs(a) = $(a.outputs) does not match " *
                    "inputs(b) = $(b.inputs). Align interfaces or pass `shared`."
            )
        )
        for v in a.outputs
            push!(pairs, v => v)
        end
    else
        for item in shared
            if item isa Symbol
                push!(pairs, item => item)
            elseif item isa Pair{Symbol, Symbol}
                push!(pairs, item)
            else
                throw(
                    ArgumentError(
                        "shared interface entries must be Symbol or " *
                            "Pair{Symbol,Symbol}; got $(typeof(item))."
                    )
                )
            end
        end
    end
    seen_a = Set{Symbol}()
    seen_b = Set{Symbol}()
    for (va, vb) in pairs
        has_factor(a.apex, va) || throw(UnknownFactorError(va, factor_names(a.apex)))
        has_factor(b.apex, vb) || throw(UnknownFactorError(vb, factor_names(b.apex)))
        va in seen_a &&
            throw(ArgumentError("factor $(repr(va)) of first diagram is glued more than once"))
        vb in seen_b &&
            throw(ArgumentError("factor $(repr(vb)) of second diagram is glued more than once"))
        push!(seen_a, va)
        push!(seen_b, vb)
    end
    # Verify unglued factors of `b` do not collide with factors of `a`, and that renamed
    # glued factors do not collide with other factors of `b`.
    names_a = Set(factor_names(a.apex))
    names_b = Set(factor_names(b.apex))
    for f in names_b
        f in seen_b && continue
        f in names_a &&
            throw(
            ArgumentError(
                "unglued factor $(repr(f)) appears in both diagrams; " *
                    "include it in `shared` or rename it with `coarsen` first."
            )
        )
    end
    for (va, vb) in pairs
        va == vb && continue
        va in names_b && !(va in seen_b) &&
            throw(
            ArgumentError(
                "gluing $(repr(va)) => $(repr(vb)) clashes with unglued " *
                    "factor $(repr(va)) in the second diagram."
            )
        )
    end
    return pairs
end

# Compute surviving `(new_inputs, new_outputs)` after gluing `a` and `b` along `pairs`.
function _composite_interface(
        a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram,
        pairs::Vector{Pair{Symbol, Symbol}}
    )
    b_to_a = Dict{Symbol, Symbol}(vb => va for (va, vb) in pairs)
    rename_b(v) = get(b_to_a, v, v)
    out_a_set = Set(a.outputs)
    in_a_set = Set(a.inputs)
    out_b_set = Set(b.outputs)
    in_b_set = Set(b.inputs)

    consumed_a_out = Set{Symbol}()
    satisfied_b_in = Set{Symbol}()
    closed_a_in = Set{Symbol}()
    closed_b_out = Set{Symbol}()
    merged_b_out = Set{Symbol}()

    for (va, vb) in pairs
        if va in out_a_set && vb in in_b_set
            push!(consumed_a_out, va)
            push!(satisfied_b_in, vb)
        end
        if va in in_a_set && vb in out_b_set
            push!(closed_a_in, va)
            push!(closed_b_out, vb)
        end
        if va in out_a_set && vb in out_b_set
            push!(merged_b_out, vb)
        end
    end

    new_inputs = unique(
        vcat(
            [v for v in a.inputs if !(v in closed_a_in)],
            [rename_b(v) for v in b.inputs if !(v in satisfied_b_in)]
        )
    )
    new_outputs = vcat(
        [v for v in a.outputs if !(v in consumed_a_out)],
        [
            rename_b(v)
                for v in b.outputs
                if !(v in closed_b_out) && !(v in merged_b_out)
        ]
    )
    return new_inputs, new_outputs
end

"""
    compose_open(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram;
                 shared = nothing) -> OpenCausalLoopDiagram

Compose two open causal loop diagrams by taking the pushout of their apexes along the
shared interface factors.

  - With `shared = nothing` (the default), performs strict sequential composition:
    `outputs(a)` must equal `inputs(b)`, and those factors are glued position by position;
    the result has inputs `inputs(a)` and outputs `outputs(b)`.
  - With `shared` given as a vector of `Symbol`s or `va => vb` pairs, glues each pair
    `va` (in `a`) with `vb` (in `b`, taking the name `va`), closing any output-to-input
    connection in either direction (including mutual feedback closure).

Unglued factors must have disjoint names across `a` and `b`. Parallel links from `a` and
`b` are preserved as distinct links in the multigraph pushout.

This implementation is Catlab-free (ADR 0009); when `Catlab` is loaded,
[`compose_open_catlab`](@ref) and `Catlab.compose` perform the same pushout via
`Catlab.CategoricalAlgebra.pushout` and also expose the pushout cocone.
"""
function compose_open(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram; shared = nothing)
    pairs = _parse_shared_pairs(a, b, shared)
    b_to_a = Dict{Symbol, Symbol}(vb => va for (va, vb) in pairs)
    rename_b(v) = get(b_to_a, v, v)

    out = CausalLoopDiagram()
    for f in factor_names(a.apex)
        add_factor!(out, f)
    end
    for f in factor_names(b.apex)
        add_factor!(out, rename_b(f))
    end
    for row in link_table(a.apex)
        add_link!(out, row.source, row.target, row.polarity; delay = row.delay)
    end
    for row in link_table(b.apex)
        add_link!(
            out, rename_b(row.source), rename_b(row.target), row.polarity;
            delay = row.delay
        )
    end
    new_inputs, new_outputs = _composite_interface(a, b, pairs)
    return OpenCausalLoopDiagram(out, new_inputs, new_outputs)
end

"""
    glue_open(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram;
              along) -> OpenCausalLoopDiagram

Glue two open causal loop diagrams along explicit shared interface factors `along` (a
vector of `Symbol`s or `va => vb` pairs). Equivalent to `compose_open(a, b; shared=along)`.
"""
function glue_open(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram; along)
    return compose_open(a, b; shared = along)
end

"""
    otimes_open(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram) -> OpenCausalLoopDiagram

Monoidal tensor product (disjoint union / coproduct) of two open causal loop diagrams:
places `a` and `b` side by side with concatenated inputs and outputs. Factor names of `a`
and `b` must be disjoint (`ArgumentError` otherwise; rename with [`coarsen`](@ref) first).

Catlab-free (ADR 0009); when `Catlab` is loaded, [`otimes_open_catlab`](@ref) and
`Catlab.otimes` compute the same coproduct via `Catlab.CategoricalAlgebra.coproduct`.
"""
function otimes_open(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram)
    overlap = intersect(factor_names(a.apex), factor_names(b.apex))
    isempty(overlap) ||
        throw(
        ArgumentError(
            "otimes_open requires disjoint factor names; overlapping " *
                "factors: $(overlap). Rename one diagram with `coarsen` first."
        )
    )
    return compose_open(a, b; shared = Symbol[])
end

# Catlab weak-extension entry points (implemented in `ext/CausalLoopDiagramsCatlabExt.jl`)
##########################################################################################

function _require_catlab_ext(fn::Symbol)
    ext = Base.get_extension(CausalLoopDiagrams, :CausalLoopDiagramsCatlabExt)
    ext === nothing &&
        throw(
        ArgumentError(
            "$(fn) requires Catlab to be loaded (run `using Catlab`). " *
                "For Catlab-free composition, use `compose_open`, `glue_open` " *
                "or `otimes_open`."
        )
    )
    return ext
end

"""
    causal_loop_schema()

Return the `ACSets.BasicSchema` (`SchCausalLoop`) for causal loop diagrams: objects
`Factor` and `Link`, homs `link_source: Link -> Factor` and `link_target: Link -> Factor`,
attribute types `Label`, `Sign`, and `Flag`, and attributes `factor_name`, `link_polarity`,
and `link_delay`.

Requires `Catlab` to be loaded (triggers the `CausalLoopDiagramsCatlabExt` weak extension).
"""
function causal_loop_schema()
    ext = _require_catlab_ext(:causal_loop_schema)
    return ext._sch_causal_loop()
end

"""
    to_acset(cld::AbstractCausalLoopDiagram)

Convert a pure-Julia [`CausalLoopDiagram`](@ref) into a `Catlab`/`ACSets` attributed C-set
over `SchCausalLoop`, preserving factor order, link order (including parallel links and
self-links), polarities, and delay flags.

Requires `Catlab` to be loaded (triggers the `CausalLoopDiagramsCatlabExt` weak extension).
"""
function to_acset(cld::AbstractCausalLoopDiagram)
    ext = _require_catlab_ext(:to_acset)
    return ext._to_acset(cld)
end

"""
    from_acset(ac) -> CausalLoopDiagram

Convert a `SchCausalLoop` ACSet (produced by [`to_acset`](@ref) or a Catlab colimit) back
into a pure-Julia [`CausalLoopDiagram`](@ref), preserving factor order, link order,
polarities, and delay flags.

Requires `Catlab` to be loaded (triggers the `CausalLoopDiagramsCatlabExt` weak extension).
"""
function from_acset(ac)
    ext = _require_catlab_ext(:from_acset)
    return ext._from_acset(ac)
end

"""
    compose_open_catlab(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram;
                        shared = nothing) -> (composite, cocone)

Compose two open causal loop diagrams via a genuine Catlab ACSet pushout
(`Catlab.CategoricalAlgebra.pushout` on `SchCausalLoop`; see [`causal_loop_schema`](@ref)).
Requires `Catlab` to be loaded (triggers the `CausalLoopDiagramsCatlabExt` weak extension).

Returns `(composite::OpenCausalLoopDiagram, cocone)`, where `cocone` is a named tuple
`(; colimit, interface, span_left, span_right, left_leg, right_leg)` exposing the Catlab
pushout diagram and its ACSet transformation legs.
"""
function compose_open_catlab(
        a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram;
        shared = nothing
    )
    ext = _require_catlab_ext(:compose_open_catlab)
    return ext._compose_open_catlab(a, b; shared = shared)
end

"""
    glue_open_catlab(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram;
                     along) -> (composite, cocone)

Glue two open causal loop diagrams along `along` via a genuine Catlab ACSet pushout
(`CausalLoopDiagramsCatlabExt`). Equivalent to `compose_open_catlab(a, b; shared=along)`.
"""
function glue_open_catlab(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram; along)
    ext = _require_catlab_ext(:glue_open_catlab)
    return ext._compose_open_catlab(a, b; shared = along)
end

"""
    otimes_open_catlab(a::OpenCausalLoopDiagram,
                       b::OpenCausalLoopDiagram) -> (composite, cocone)

Tensor two open causal loop diagrams via a genuine Catlab ACSet coproduct
(`Catlab.CategoricalAlgebra.coproduct` on `SchCausalLoop`; see
[`causal_loop_schema`](@ref)). Requires `Catlab` to be loaded
(`CausalLoopDiagramsCatlabExt`).

Returns `(composite::OpenCausalLoopDiagram, cocone)`, where `cocone` is a named tuple
`(; colimit, left_leg, right_leg)`.
"""
function otimes_open_catlab(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram)
    ext = _require_catlab_ext(:otimes_open_catlab)
    return ext._otimes_open_catlab(a, b)
end

# Refining morphism (aligned with `CategoricalBayesianNetworks.substitute`)
###########################################################################

"""
    refine_variable(cld, var::Symbol, sub::OpenCausalLoopDiagram;
                    in_map = nothing, out_map = nothing) -> CausalLoopDiagram
    refine_variable(cld, var => sub; in_map = nothing, out_map = nothing)

Baez–Chaudhuri refining morphism (aligned with `CategoricalBayesianNetworks.substitute`):
replace factor `var` in `cld` with the internal subsystem `sub`.

  - Every internal factor and link of `apex(sub)` is inserted in place of `var`.
  - Every incoming link `src -> var` in `cld` is rewired to `inputs(sub)` (or to
    `in_map[src]` when `in_map` is provided), preserving polarity and delay.
  - Every outgoing link `var -> dst` in `cld` is rewired from `outputs(sub)` (or from
    `out_map[dst]` when `out_map` is provided), preserving polarity and delay.
  - Any self-link `var -> var` in `cld` is rewired from `outputs(sub)` back to
    `inputs(sub)`, preserving polarity and delay.

Throws [`UnknownFactorError`](@ref) if `var` is not in `cld`, and `ArgumentError` if
internal factors of `sub` clash with surviving factors of `cld`, if incoming/outgoing
links cannot be rewired due to empty interface feet, or if `in_map`/`out_map` reference
factors outside `inputs(sub)`/`outputs(sub)`.
"""
function refine_variable(
        cld::AbstractCausalLoopDiagram, var::Symbol,
        sub::OpenCausalLoopDiagram;
        in_map::Union{Nothing, AbstractDict{Symbol, Symbol}} = nothing,
        out_map::Union{Nothing, AbstractDict{Symbol, Symbol}} = nothing
    )
    has_factor(cld, var) || throw(UnknownFactorError(var, factor_names(cld)))
    surviving = Set(f for f in factor_names(cld) if f !== var)
    for f in factor_names(sub.apex)
        f in surviving &&
            throw(
            ArgumentError(
                "refinement subsystem factor $(repr(f)) clashes with " *
                    "surviving host factor $(repr(f))."
            )
        )
    end
    if in_map !== nothing
        for (src, dst) in in_map
            dst in sub.inputs ||
                throw(
                ArgumentError(
                    "in_map[$(repr(src))] = $(repr(dst)) is not in " *
                        "inputs(sub) = $(sub.inputs)."
                )
            )
        end
    end
    if out_map !== nothing
        for (dst, src) in out_map
            src in sub.outputs ||
                throw(
                ArgumentError(
                    "out_map[$(repr(dst))] = $(repr(src)) is not in " *
                        "outputs(sub) = $(sub.outputs)."
                )
            )
        end
    end

    rows = link_table(cld)
    has_in = any(r -> r.target === var, rows)
    has_out = any(r -> r.source === var, rows)
    has_in && isempty(sub.inputs) &&
        throw(
        ArgumentError(
            "cannot rewire incoming links to $(repr(var)): refinement " *
                "subsystem has no inputs."
        )
    )
    has_out && isempty(sub.outputs) &&
        throw(
        ArgumentError(
            "cannot rewire outgoing links from $(repr(var)): refinement " *
                "subsystem has no outputs."
        )
    )

    out = CausalLoopDiagram()
    for f in factor_names(cld)
        if f === var
            for sf in factor_names(sub.apex)
                add_factor!(out, sf)
            end
        else
            add_factor!(out, f)
        end
    end
    for row in link_table(sub.apex)
        add_link!(out, row.source, row.target, row.polarity; delay = row.delay)
    end
    for row in rows
        if row.source !== var && row.target !== var
            add_link!(out, row.source, row.target, row.polarity; delay = row.delay)
        elseif row.source !== var && row.target === var
            targets = (in_map !== nothing && haskey(in_map, row.source)) ?
                [in_map[row.source]] : sub.inputs
            for t in targets
                add_link!(out, row.source, t, row.polarity; delay = row.delay)
            end
        elseif row.source === var && row.target !== var
            sources = (out_map !== nothing && haskey(out_map, row.target)) ?
                [out_map[row.target]] : sub.outputs
            for s in sources
                add_link!(out, s, row.target, row.polarity; delay = row.delay)
            end
        else
            # Self-link var -> var rewires outputs(sub) back to inputs(sub).
            for s in sub.outputs, t in sub.inputs
                add_link!(out, s, t, row.polarity; delay = row.delay)
            end
        end
    end
    return out
end

function refine_variable(
        cld::AbstractCausalLoopDiagram,
        sub::Pair{Symbol, OpenCausalLoopDiagram}; kwargs...
    )
    return refine_variable(cld, first(sub), last(sub); kwargs...)
end

# Baez–Chaudhuri emergent feedback homology
###########################################

# Number of weakly connected components `β_0(G)` of the underlying undirected multigraph.
function _weak_components(cld::AbstractCausalLoopDiagram)
    n = nfactors(cld)
    n == 0 && return 0
    adj = [Int[] for _ in 1:n]
    for l in 1:nlinks(cld)
        u = _link_source(cld, l)
        v = _link_target(cld, l)
        u == v && continue
        push!(adj[u], v)
        push!(adj[v], u)
    end
    seen = falses(n)
    comps = 0
    stack = Int[]
    for start in 1:n
        seen[start] && continue
        comps += 1
        seen[start] = true
        push!(stack, start)
        while !isempty(stack)
            u = pop!(stack)
            for v in adj[u]
                if !seen[v]
                    seen[v] = true
                    push!(stack, v)
                end
            end
        end
    end
    return comps
end

"""
    betti1(cld::AbstractCausalLoopDiagram) -> Int

First Betti number ``\\beta_1(G) = |E| - |V| + c`` of the underlying 1-dimensional CW
complex (weakly connected multigraph) of `cld`, where `|E| = nlinks(cld)`,
`|V| = nfactors(cld)` and `c` is the number of weakly connected components.

`betti1(cld)` equals the rank of the first homology group ``H_1(G; \\mathbb{Z})``: the
number of independent cycle generators (cyclomatic number).
"""
function betti1(cld::AbstractCausalLoopDiagram)
    return nlinks(cld) - nfactors(cld) + _weak_components(cld)
end

betti1(o::OpenCausalLoopDiagram) = betti1(o.apex)

# Build edge-slot mappings from each component diagram into the composite's edge indices.
# When the total multiplicity of each link signature across components fits inside the
# composite's link multiplicity (as in pushout / coproduct composition), each component
# link receives a disjoint edge slot; when components overlap on shared edges (as in
# overlapping subdiagrams), shared links map to the same composite edge slot.
function _component_edge_maps(
        composite::AbstractCausalLoopDiagram,
        components::AbstractVector{<:AbstractCausalLoopDiagram}
    )
    Sig = Tuple{Symbol, Symbol, Polarity, Bool}
    comp_slots = Dict{Sig, Vector{Int}}()
    for (idx, row) in enumerate(link_table(composite))
        sig = (row.source, row.target, row.polarity, row.delay)
        push!(get!(comp_slots, sig, Int[]), idx)
    end
    total_counts = Dict{Sig, Int}()
    for c in components
        for row in link_table(c)
            sig = (row.source, row.target, row.polarity, row.delay)
            total_counts[sig] = get(total_counts, sig, 0) + 1
        end
    end
    next_disjoint = Dict{Sig, Int}(sig => 1 for sig in keys(comp_slots))
    next_extra = nlinks(composite) + 1
    maps = Vector{Vector{Int}}(undef, length(components))
    for (ci, c) in enumerate(components)
        local_seen = Dict{Sig, Int}()
        emap = Int[]
        for row in link_table(c)
            sig = (row.source, row.target, row.polarity, row.delay)
            slots = get(comp_slots, sig, Int[])
            if isempty(slots)
                push!(emap, next_extra)
                next_extra += 1
            elseif total_counts[sig] <= length(slots)
                pos = next_disjoint[sig]
                push!(emap, slots[pos])
                next_disjoint[sig] = pos + 1
            else
                pos = get(local_seen, sig, 0) + 1
                local_seen[sig] = pos
                push!(emap, slots[min(pos, length(slots))])
            end
        end
        maps[ci] = emap
    end
    return maps, next_extra - 1
end

# Spanning-forest fundamental cycle basis of `c`, embedded into `Q^ncols` via `emap`.
function _fundamental_cycle_rows(
        c::AbstractCausalLoopDiagram, emap::Vector{Int},
        ncols::Int
    )
    n = nfactors(c)
    m = nlinks(c)
    rows = Vector{Vector{Rational{BigInt}}}()
    m == 0 && return rows
    # Undirected adjacency storing (neighbour, link_id, dir), where dir = +1 if link runs
    # u -> v and -1 if link runs v -> u.
    adj = [Tuple{Int, Int, Int}[] for _ in 1:n]
    for l in 1:m
        u = _link_source(c, l)
        v = _link_target(c, l)
        u == v && continue
        push!(adj[u], (v, l, 1))
        push!(adj[v], (u, l, -1))
    end
    visited = falses(n)
    parent_v = zeros(Int, n)
    parent_l = zeros(Int, n)
    parent_dir = zeros(Int, n)
    depth = zeros(Int, n)
    in_tree = falses(m)
    queue = Int[]
    for start in 1:n
        visited[start] && continue
        visited[start] = true
        push!(queue, start)
        head = 1
        while head <= length(queue)
            u = queue[head]
            head += 1
            for (v, l, d) in adj[u]
                if !visited[v]
                    visited[v] = true
                    parent_v[v] = u
                    parent_l[v] = l
                    parent_dir[v] = d
                    depth[v] = depth[u] + 1
                    in_tree[l] = true
                    push!(queue, v)
                end
            end
        end
    end
    for l in 1:m
        in_tree[l] && continue
        u = _link_source(c, l)
        w = _link_target(c, l)
        vec = zeros(Rational{BigInt}, ncols)
        vec[emap[l]] += 1
        x, y = w, u
        while x != y
            if depth[x] >= depth[y]
                vec[emap[parent_l[x]]] -= parent_dir[x]
                x = parent_v[x]
            else
                vec[emap[parent_l[y]]] += parent_dir[y]
                y = parent_v[y]
            end
        end
        push!(rows, vec)
    end
    return rows
end

# Exact rank over Q of a list of row vectors (pure Base, zero extra dependencies).
function _rational_rank(rows::Vector{Vector{Rational{BigInt}}})
    isempty(rows) && return 0
    nrows = length(rows)
    ncols = length(rows[1])
    mat = [copy(r) for r in rows]
    rank = 0
    for col in 1:ncols
        pivot = 0
        for r in (rank + 1):nrows
            if !iszero(mat[r][col])
                pivot = r
                break
            end
        end
        pivot == 0 && continue
        rank += 1
        if pivot != rank
            mat[rank], mat[pivot] = mat[pivot], mat[rank]
        end
        pv = mat[rank][col]
        for r in (rank + 1):nrows
            factor = mat[r][col]
            iszero(factor) && continue
            ratio = factor // pv
            for c in col:ncols
                mat[r][c] -= ratio * mat[rank][c]
            end
        end
    end
    return rank
end

function _loop_contained_in(loop::Loop, c::AbstractCausalLoopDiagram)
    k = length(loop.factors)
    for i in 1:k
        u = loop.factors[i]
        v = loop.factors[mod1(i + 1, k)]
        has_factor(c, u) && has_factor(c, v) && has_link(c, u, v) || return false
    end
    return true
end

"""
    EmergentFeedbackReport

Result of [`emergent_feedback_homology`](@ref), quantifying the Baez–Chaudhuri emergent
feedback cycles acquired when component diagrams compose into a composite diagram.

Fields:
  - `total_loops::Vector{Loop}`: all elementary loops of the composite diagram.
  - `component_loops::Vector{Loop}`: elementary loops of the composite wholly contained
    in at least one component subsystem.
  - `emergent_loops::Vector{Loop}`: elementary loops of the composite NOT wholly contained
    in any single component subsystem.
  - `reinforcing_emergent::Vector{Loop}`: emergent loops with polarity [`POSITIVE`](@ref).
  - `balancing_emergent::Vector{Loop}`: emergent loops with polarity [`NEGATIVE`](@ref).
  - `ambiguous_emergent::Vector{Loop}`: live emergent loops with weak or indeterminate
    polarity ([`INDETERMINATE`](@ref), [`NONNEGATIVE`](@ref), [`NONPOSITIVE`](@ref)).
  - `betti1_composite::Int`: first Betti number ``\\beta_1(G_{\\text{comp}})``.
  - `betti1_components::Vector{Int}`: first Betti numbers ``\\beta_1(G_i)`` of each
    component.
  - `betti1_interface_overlap::Int`: homology overlap
    ``\\sum_i \\beta_1(G_i) - \\dim(\\sum_i H_1(G_i))`` (equals ``\\beta_1(A \\cap B)`` for
    two components by the Mayer–Vietoris exact sequence).
  - `emergent_betti1::Int`: Mayer–Vietoris emergent cycle rank
    ``\\Delta\\beta_1 = \\beta_1(G_{\\text{comp}}) - \\sum_i \\beta_1(G_i) + \\text{overlap}``.
"""
struct EmergentFeedbackReport
    total_loops::Vector{Loop}
    component_loops::Vector{Loop}
    emergent_loops::Vector{Loop}
    reinforcing_emergent::Vector{Loop}
    balancing_emergent::Vector{Loop}
    ambiguous_emergent::Vector{Loop}
    betti1_composite::Int
    betti1_components::Vector{Int}
    betti1_interface_overlap::Int
    emergent_betti1::Int
end

function Base.show(io::IO, r::EmergentFeedbackReport)
    print(
        io, "EmergentFeedbackReport(", length(r.emergent_loops), " emergent / ",
        length(r.total_loops), " total loops, emergent_betti1=", r.emergent_betti1, ")"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", r::EmergentFeedbackReport)
    println(io, "EmergentFeedbackReport:")
    println(
        io, "  loops: ", length(r.total_loops), " total (",
        length(r.component_loops), " component, ", length(r.emergent_loops),
        " emergent: ", length(r.reinforcing_emergent), " reinforcing, ",
        length(r.balancing_emergent), " balancing, ",
        length(r.ambiguous_emergent), " ambiguous)"
    )
    println(
        io, "  homology: β₁(composite) = ", r.betti1_composite,
        ", β₁(components) = ", r.betti1_components,
        ", overlap = ", r.betti1_interface_overlap,
        ", Δβ₁ = ", r.emergent_betti1
    )
    for l in r.emergent_loops
        println(io, "    emergent: ", l)
    end
    return nothing
end

"""
    emergent_feedback_homology(composite, components; max_loops = 1_000) -> EmergentFeedbackReport
    emergent_feedback_homology(composite, a, b; max_loops = 1_000) -> EmergentFeedbackReport

Compute Baez–Chaudhuri emergent feedback homology for a `composite` diagram built from
`components` (each a [`CausalLoopDiagram`](@ref) or [`OpenCausalLoopDiagram`](@ref)).

Partitions the elementary feedback loops of `composite` into component-local loops and
truly emergent loops (spanning two or more components), classifies the emergent loops by
polarity, and computes the exact Mayer–Vietoris Betti-number balance
``\\Delta\\beta_1 = \\beta_1(G_{\\text{comp}}) - \\sum_i \\beta_1(G_i) + \\text{overlap}``.
"""
function emergent_feedback_homology(
        composite::AbstractCausalLoopDiagram,
        components::AbstractVector{<:AbstractCausalLoopDiagram};
        max_loops::Integer = 1_000
    )
    all_loops = loops(composite; max_loops = max_loops)
    comp_loops = Loop[]
    em_loops = Loop[]
    for l in all_loops
        if any(c -> _loop_contained_in(l, c), components)
            push!(comp_loops, l)
        else
            push!(em_loops, l)
        end
    end
    reinf = filter(reinforcing, em_loops)
    bal = filter(balancing, em_loops)
    ambig = filter(l -> polarity(l) == INDETERMINATE || is_weak_sign(polarity(l)), em_loops)

    b1_comp = betti1(composite)
    b1_parts = [betti1(c) for c in components]
    emaps, ncols = _component_edge_maps(composite, components)
    cycle_rows = Vector{Vector{Rational{BigInt}}}()
    for (c, emap) in zip(components, emaps)
        append!(cycle_rows, _fundamental_cycle_rows(c, emap, ncols))
    end
    span_dim = _rational_rank(cycle_rows)
    overlap = sum(b1_parts) - span_dim
    emergent_b1 = b1_comp - sum(b1_parts) + overlap

    return EmergentFeedbackReport(
        all_loops, comp_loops, em_loops, reinf, bal, ambig,
        b1_comp, b1_parts, overlap, emergent_b1
    )
end

function emergent_feedback_homology(
        composite::AbstractCausalLoopDiagram,
        a::AbstractCausalLoopDiagram,
        b::AbstractCausalLoopDiagram;
        max_loops::Integer = 1_000
    )
    return emergent_feedback_homology(composite, [a, b]; max_loops = max_loops)
end

function emergent_feedback_homology(
        composite::OpenCausalLoopDiagram,
        components::AbstractVector{OpenCausalLoopDiagram};
        max_loops::Integer = 1_000
    )
    return emergent_feedback_homology(
        apex(composite), [apex(c) for c in components];
        max_loops = max_loops
    )
end

function emergent_feedback_homology(
        composite::OpenCausalLoopDiagram,
        a::OpenCausalLoopDiagram,
        b::OpenCausalLoopDiagram;
        max_loops::Integer = 1_000
    )
    return emergent_feedback_homology(
        apex(composite), [apex(a), apex(b)];
        max_loops = max_loops
    )
end

"""
    emergent_loops(composite, components; max_loops = 1_000) -> Vector{Loop}
    emergent_loops(composite, a, b; max_loops = 1_000) -> Vector{Loop}

Return the elementary feedback loops of `composite` that are not wholly contained in any
single component diagram. Convenience wrapper around [`emergent_feedback_homology`](@ref).
"""
function emergent_loops(
        composite::AbstractCausalLoopDiagram,
        components::AbstractVector{<:AbstractCausalLoopDiagram};
        max_loops::Integer = 1_000
    )
    return emergent_feedback_homology(
        composite, components;
        max_loops = max_loops
    ).emergent_loops
end

function emergent_loops(
        composite::AbstractCausalLoopDiagram,
        a::AbstractCausalLoopDiagram,
        b::AbstractCausalLoopDiagram;
        max_loops::Integer = 1_000
    )
    return emergent_feedback_homology(composite, a, b; max_loops = max_loops).emergent_loops
end

function emergent_loops(
        composite::OpenCausalLoopDiagram,
        components::AbstractVector{OpenCausalLoopDiagram};
        max_loops::Integer = 1_000
    )
    return emergent_feedback_homology(
        composite, components;
        max_loops = max_loops
    ).emergent_loops
end

function emergent_loops(
        composite::OpenCausalLoopDiagram,
        a::OpenCausalLoopDiagram,
        b::OpenCausalLoopDiagram;
        max_loops::Integer = 1_000
    )
    return emergent_feedback_homology(composite, a, b; max_loops = max_loops).emergent_loops
end
