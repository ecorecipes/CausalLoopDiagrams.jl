# Ranked Diagrams and Order-Polytope Sampling

Signed causal loop diagrams distinguish positive, negative, zero, and indeterminate
influences, but polarities alone cannot express that one direct mechanism is stronger than
another. In participatory and ecological modelling (for example fuzzy cognitive mapping and
qualitative community-matrix analysis), experts frequently elicit signed ordinal interaction
strengths on a scale such as `-3, -2, -1, 0, +1, +2, +3`, alongside links whose direction or
relative strength remains unknown.

## Ordinal semantics rather than cardinal multipliers

An ordinal rank `+3` denotes a stronger positive influence than `+1`, **not** a threefold
cardinal effect. `CausalLoopDiagrams.jl` operationalises ranked networks by separating sign
from ordinal magnitude:

  - **Strict sign–rank coherence:** `rank > 0` requires [`POSITIVE`](@ref), `rank < 0`
    requires [`NEGATIVE`](@ref), and `rank == 0` requires [`NO_EFFECT`](@ref). Any
    contradiction throws an `ArgumentError`.
  - **Unknown links never collapse to zeros:** an unranked link (`rank = nothing`) defaults
    to [`INDETERMINATE`](@ref) in [`ranked_link`](@ref), keeping genuine absence
    (`rank = 0`, [`NO_EFFECT`](@ref)) strictly distinct from unelicited or uncertain links.
  - **Partial-order polytope:** [`order_polytope_constraints`](@ref) extracts every strict
    inequality ``0 < |w_e| < |w_f|`` implied by ``0 < |r_e| < |r_f|`` within the chosen
    comparison scope:
      - `:target` (default): only incoming links to the same target factor are compared,
        avoiding unjustified cross-variable comparisons across incommensurate units.
      - `:global`: all ranked nonzero links across the diagram are compared jointly.
  - **Tied ranks stay free:** equal absolute ranks (`|r_e| == |r_f|`) generate **no**
    equality constraint and vary freely relative to one another across sampled realisations.
  - **Matrix orientation:** [`rank_matrix`](@ref), [`sample_rank_magnitudes`](@ref), and
    [`verify_rank_order`](@ref) all follow the `[src, dst]` orientation of
    [`polarity_matrix`](@ref) and [`delay_matrix`](@ref). Transpose (`permutedims(W)`) to
    obtain a `[target, source]` Jacobian / community matrix.

## Example

```julia
using CausalLoopDiagrams
using Random: Xoshiro

rcld = ranked_causal_loop_diagram([
    ranked_link(:Water => :Vegetation, 3),
    ranked_link(:Soil => :Vegetation, 2),
    ranked_link(:Grazing => :Vegetation, -2),
    ranked_link(:Shade => :Vegetation, -1),
    ranked_link(:Vegetation => :Soil, 2),
    ranked_link(:Soil => :Water, 1; delayed = true),
    ranked_link(:Fire => :Vegetation, nothing), # unranked -> INDETERMINATE
    ranked_link(:Rock => :Vegetation, 0),       # confirmed NO_EFFECT
])

constraints = order_polytope_constraints(rcld)
Ws = sample_rank_magnitudes(rcld; n_samples = 200, rng = Xoshiro(42))
all(W -> verify_rank_order(rcld, W), Ws)
```

## API Reference

```@docs
RankedLinkSpec
ranked_link
RankedCausalLoopDiagram
ranked_causal_loop_diagram
link_rank
rank_matrix
OrderPolytopeConstraint
order_polytope_constraints
sample_rank_magnitudes
verify_rank_order
```
