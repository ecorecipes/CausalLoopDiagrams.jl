module CausalLoopDiagramsCatlabExt

using ACSets: set_subpart!
using Catlab
using Catlab.CategoricalAlgebra: ACSetTransformation, infer_acset_cat, pushout, coproduct,
                                 legs
import Catlab.CategoricalAlgebra: apex
import Catlab.Theories: compose, otimes
using CausalLoopDiagrams
using CausalLoopDiagrams: OpenCausalLoopDiagram, CausalLoopDiagram, add_factor!, factor_id,
                          factor_names, _parse_shared_pairs, _composite_interface

function _compose_open_catlab(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram;
                              shared=nothing)
    pairs = _parse_shared_pairs(a, b, shared)
    apA = CausalLoopDiagrams.apex(a)
    apB = CausalLoopDiagrams.apex(b)
    if any(va != vb for (va, vb) in pairs)
        apB = deepcopy(apB)
        for (va, vb) in pairs
            va == vb && continue
            set_subpart!(apB, factor_id(apB, vb), :factor_name, va)
        end
    end
    S = CausalLoopDiagram()
    for (va, _) in pairs
        add_factor!(S, va)
    end
    ids_a = [factor_id(apA, va) for (va, _) in pairs]
    ids_b = [factor_id(apB, va) for (va, _) in pairs]
    span_left = ACSetTransformation((Factor=ids_a, Link=Int[]), S, apA)
    span_right = ACSetTransformation((Factor=ids_b, Link=Int[]), S, apB)
    cat = infer_acset_cat(apA)
    po = pushout[cat](span_left, span_right)
    ia, ib = legs(po)
    P = apex(po)
    new_inputs, new_outputs = _composite_interface(a, b, pairs)
    composite = OpenCausalLoopDiagram(P, new_inputs, new_outputs)
    cocone = (colimit=po, interface=S, span_left=span_left, span_right=span_right,
              left_leg=ia, right_leg=ib)
    return composite, cocone
end

function _otimes_open_catlab(a::OpenCausalLoopDiagram, b::OpenCausalLoopDiagram)
    apA = CausalLoopDiagrams.apex(a)
    apB = CausalLoopDiagrams.apex(b)
    overlap = intersect(factor_names(apA), factor_names(apB))
    isempty(overlap) ||
        throw(ArgumentError("otimes_open_catlab requires disjoint factor names; " *
                            "overlapping factors: $(overlap). Rename one diagram with " *
                            "`coarsen` first."))
    cat = infer_acset_cat(apA)
    cp = coproduct[cat](apA, apB)
    ia, ib = legs(cp)
    P = apex(cp)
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
