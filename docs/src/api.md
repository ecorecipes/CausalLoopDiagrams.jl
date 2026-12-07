# API Reference

```@docs
CausalLoopDiagrams
```

## Polarities

```@docs
Polarity
POSITIVE
NEGATIVE
NO_EFFECT
INDETERMINATE
NONNEGATIVE
NONPOSITIVE
polarities
sign_polarities
polarity_symbol
polarity_name
sign_leq
sign_join
sign_mul
sign_add
weaken_sign
is_strict_sign
is_weak_sign
is_definite_sign
path_polarity
polarity(::FiniteKernel, ::Integer)
```

## Diagrams

```@docs
AbstractCausalLoopDiagram
CausalLoopDiagram
LinkSpec
link
delayed
causal_loop_diagram(::AbstractVector)
add_factor!
add_link!
```

## Reading a diagram

```@docs
nfactors
nlinks
factor_names
factor_name
has_factor
factor_id
link_table
has_link
link_polarity
link_delay
polarity_matrix
delay_matrix
```

## Loops

```@docs
Loop
loops
loop_polarity
loop_length
loop_summary
polarity(::Loop)
is_delayed
reinforcing
balancing
delayed_loops
instantaneous_loops
```

## From a Bayesian network (`CausalLoopDiagramsBayesianNetworksExt`)

When `BayesianNetworks` is loaded, `CausalLoopDiagramsBayesianNetworksExt` extends
`causal_loop_diagram` to extract signed diagrams directly from static `BayesModel`s and
dynamic `DynamicBayesModel`s.

```@docs
causal_loop_diagram(::BayesModel)
causal_loop_diagram(::DynamicBayesModel)
```

## Maps between diagrams

```@docs
coarsen
collapse_lags
compare_diagrams
DiagramComparison
subdiagram
refine_variable
```

## Open diagrams and emergent feedback homology

Open causal loop diagrams compose along shared interface factors via Catlab-free pushouts
(ADR 0009) or genuine Catlab ACSet pushouts and coproducts when `Catlab` is loaded
(`CausalLoopDiagramsCatlabExt`). Baez–Chaudhuri emergent feedback homology counts the
independent feedback cycles acquired by composition via the Mayer–Vietoris exact sequence.

```@docs
OpenCausalLoopDiagram
open_cld
apex
input_variables
inputs(::OpenCausalLoopDiagram)
outputs
output_variables
interface_variables
compose_open
glue_open
otimes_open
causal_loop_schema
to_acset
from_acset
compose_open_catlab
glue_open_catlab
otimes_open_catlab
betti1
EmergentFeedbackReport
emergent_feedback_homology
emergent_loops
```

## Motifs

Finding motifs is the third of Baez and Chaudhuri's morphisms between labelled graphs. A
motif is itself a small labelled graph, and an occurrence of it is an embedding that
respects the labels: the matching runs along the subset order on [`Polarity`](@ref)
(`issubset`), so a motif link labelled [`INDETERMINATE`](@ref) matches a link of any sign.

```@docs
occurrences
count_occurrences
has_motif
MotifOccurrence
host_factors
motif_factors
issubset(::Polarity, ::Polarity)
```

### The standard shapes

```@docs
MOTIF_LIBRARY
motif
motif_names
```

### Canonical form and the census

```@docs
motif_key
canonical_motif
motif_census
MotifCount
```

## Ordinal edge-strength rankings and order-polytope sampling

Signed ordinal edge-strength rankings (`-3..+3`), [`RankedCausalLoopDiagram`](@ref),
[`order_polytope_constraints`](@ref), [`sample_rank_magnitudes`](@ref), and
[`verify_rank_order`](@ref) are documented on the dedicated
[Ranked Diagrams](ranked.md) page.

## Drawing

```@docs
to_dot
to_graphviz(::AbstractCausalLoopDiagram)
```

## Exceptions

```@docs
CausalLoopDiagramsError
UnknownFactorError
NotALoopError
TooManyLoopsError
TooManyOccurrencesError
```

## Qualitative stability

A diagram read as the signed digraph of a dynamical system, through ResilienceCore's sign
patterns. `SignPattern`, `quasi_sign_stability` and `press_sign_determinacy` are
ResilienceCore's functions, re-exported here; these are their methods for diagrams.

```@docs
SignPattern(::AbstractCausalLoopDiagram)
quasi_sign_stability(::AbstractCausalLoopDiagram)
press_sign_determinacy(::AbstractCausalLoopDiagram)
```

## Qualitative press-perturbation decisions and DecisionAnalysis extension

Qualitative management actions (`<: EcologicalInterfaces.AbstractEcologicalAction`), the
[`CLDDecisionProblem`](@ref) scenario wrapper, QPress-style common-random-numbers
simulation through `EcologicalInterfaces` verbs (`with_parameters`, `apply_action`,
`simulate`, `outcome`), and weak-dependency helpers connecting to `DecisionAnalysis`
(`CausalLoopDiagramsDecisionAnalysisExt`) for expected utility, minimax regret, EVPI, and
EVSI on uncertain or [`INDETERMINATE`](@ref) causal links.

```@docs
PressAction
LinkIntervention
ResolveEdgeUncertainty
CompositeCLDAction
indeterminate_edges
CLDDecisionProblem
CLDSimulation
with_parameters(::CLDDecisionProblem, ::NamedTuple)
apply_action(::CLDDecisionProblem, ::PressAction)
simulate(::CLDDecisionProblem)
outcome(::CLDSimulation)
cld_utility
cld_decision_problem
edge_sign_study
edge_sign_experiment
```
