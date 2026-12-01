"""
    CausalLoopDiagramsCatlabExt

Weak-dependency extension bridging `CausalLoopDiagrams.jl` and `Catlab.jl` / `ACSets`:

  - Defines the `SchCausalLoop` ACSet schema and `CausalLoopACSet` type (accessible via
    `CausalLoopDiagrams.causal_loop_schema()`, `to_acset`, and `from_acset`).
  - Implements genuine `Catlab.CategoricalAlgebra.pushout` and `coproduct` colimits for
    `OpenCausalLoopDiagram` (`compose_open_catlab`, `glue_open_catlab`,
    `otimes_open_catlab`, `Catlab.compose`, `Catlab.otimes`, `Catlab.apex`).
"""
module CausalLoopDiagramsCatlabExt

using Catlab
using Catlab.ACSets: BasicSchema, @abstract_acset_type, @acset_type, nparts, parts,
                     subpart, set_subpart!, add_part!
using Catlab.CategoricalAlgebra: ACSetTransformation, infer_acset_cat, pushout, coproduct,
                                 legs
import Catlab.CategoricalAlgebra: apex
import Catlab.Theories: compose, otimes
using CausalLoopDiagrams
using CausalLoopDiagrams: AbstractCausalLoopDiagram, CausalLoopDiagram,
                          OpenCausalLoopDiagram, Polarity, add_factor!, add_link!,
                          factor_names, link_table, nfactors, nlinks, _parse_shared_pairs,
                          _composite_interface

const SchCausalLoop = BasicSchema([:Factor, :Link],
                                  [(:link_source, :Link, :Factor),
                                   (:link_target, :Link, :Factor)],
                                  [:Label, :Sign, :Flag],
                                  [(:factor_name, :Factor, :Label),
                                   (:link_polarity, :Link, :Sign),
                                   (:link_delay, :Link, :Flag)])

@abstract_acset_type AbstractCausalLoopACSet

@acset_type CausalLoopACSetUntyped(SchCausalLoop;
                                   index=[:link_source, :link_target, :factor_name]) <:
            AbstractCausalLoopACSet

const CausalLoopACSet = CausalLoopACSetUntyped{Symbol,Polarity,Bool}

CausalLoopDiagrams.nfactors(ac::AbstractCausalLoopACSet) = nparts(ac, :Factor)
CausalLoopDiagrams.nlinks(ac::AbstractCausalLoopACSet) = nparts(ac, :Link)

function CausalLoopDiagrams.factor_names(ac::AbstractCausalLoopACSet)
    return collect(subpart(ac, :factor_name))
end

function CausalLoopDiagrams.link_table(ac::AbstractCausalLoopACSet)
    fnames = subpart(ac, :factor_name)
    return [(source=fnames[subpart(ac, l, :link_source)],
             target=fnames[subpart(ac, l, :link_target)],
             polarity=subpart(ac, l, :link_polarity),
             delay=subpart(ac, l, :link_delay)) for l in parts(ac, :Link)]
end

_sch_causal_loop() = SchCausalLoop

function _to_acset(cld::AbstractCausalLoopDiagram)
    ac = CausalLoopACSet()
    idx = Dict{Symbol,Int}()
    for f in factor_names(cld)
        idx[f] = add_part!(ac, :Factor; factor_name=f)
    end
    for row in link_table(cld)
        add_part!(ac, :Link; link_source=idx[row.source], link_target=idx[row.target],
                  link_polarity=row.polarity, link_delay=row.delay)
    end
    return ac
end

function _from_acset(ac::AbstractCausalLoopACSet)
    cld = CausalLoopDiagram()
    fnames = subpart(ac, :factor_name)
    for f in fnames
        add_factor!(cld, f)
    end
    for l in parts(ac, :Link)
        s = fnames[subpart(ac, l, :link_source)]
        t = fnames[subpart(ac, l, :link_target)]
        add_link!(cld, s, t, subpart(ac, l, :link_polarity);
                  delay=subpart(ac, l, :link_delay))
    end
    return cld
end

function _acset_factor_id(ac::AbstractCausalLoopACSet, name::Symbol)
    fnames = subpart(ac, :factor_name)
    i = findfirst(==(name), fnames)
    i === nothing &&
        throw(CausalLoopDiagrams.UnknownFactorError(name, collect(fnames)))
    return i
end

function _compose_open_catlab(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram;
                              shared=nothing)
    pairs = _parse_shared_pairs(a, b, shared)
    apA = _to_acset(CausalLoopDiagrams.apex(a))
    apB = _to_acset(CausalLoopDiagrams.apex(b))
    for (va, vb) in pairs
        va == vb && continue
        set_subpart!(apB, _acset_factor_id(apB, vb), :factor_name, va)
    end
    S = CausalLoopACSet()
    for (va, _) in pairs
        add_part!(S, :Factor; factor_name=va)
    end
    ids_a = [_acset_factor_id(apA, va) for (va, _) in pairs]
    ids_b = [_acset_factor_id(apB, va) for (va, _) in pairs]
    span_left = ACSetTransformation((Factor=ids_a, Link=Int[]), S, apA)
    span_right = ACSetTransformation((Factor=ids_b, Link=Int[]), S, apB)
    cat = infer_acset_cat(apA)
    po = pushout[cat](span_left, span_right)
    ia, ib = legs(po)
    P = _from_acset(apex(po))
    new_inputs, new_outputs = _composite_interface(a, b, pairs)
    composite = OpenCausalLoopDiagram(P, new_inputs, new_outputs)
    cocone = (colimit=po, interface=S, span_left=span_left, span_right=span_right,
              left_leg=ia, right_leg=ib)
    return composite, cocone
end

function _otimes_open_catlab(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram)
    apA_cld = CausalLoopDiagrams.apex(a)
    apB_cld = CausalLoopDiagrams.apex(b)
    overlap = intersect(factor_names(apA_cld), factor_names(apB_cld))
    isempty(overlap) ||
        throw(ArgumentError("otimes_open_catlab requires disjoint factor names; " *
                            "overlapping factors: $(overlap). Rename one diagram with " *
                            "`coarsen` first."))
    apA = _to_acset(apA_cld)
    apB = _to_acset(apB_cld)
    cat = infer_acset_cat(apA)
    cp = coproduct[cat](apA, apB)
    ia, ib = legs(cp)
    P = _from_acset(apex(cp))
    new_inputs = vcat(CausalLoopDiagrams.inputs(a), CausalLoopDiagrams.inputs(b))
    new_outputs = vcat(CausalLoopDiagrams.outputs(a), CausalLoopDiagrams.outputs(b))
    composite = OpenCausalLoopDiagram(P, new_inputs, new_outputs)
    cocone = (colimit=cp, left_leg=ia, right_leg=ib)
    return composite, cocone
end

function compose(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram)
    return first(_compose_open_catlab(a, b))
end

function otimes(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram)
    return first(_otimes_open_catlab(a, b))
end

apex(o::OpenCausalLoopDiagram) = CausalLoopDiagrams.apex(o)

end # module
