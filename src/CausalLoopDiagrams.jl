"""
    CausalLoopDiagrams

Causal loop diagrams as labelled multigraphs, with pure-Julia feedback-loop, motif,
open-diagram, emergent-feedback-homology, qualitative-stability, and decision-analysis
tools, plus weak-dependency bridges to `BayesianNetworks`, `Catlab`, and
`DecisionAnalysis`.

A **causal loop diagram** is what a group of people draw on a whiteboard when they first
describe a system: factors joined by arrows, each arrow marked with the direction in which
it pushes, and loops closing back on themselves. Baez formalises one as a graph whose edges
are labelled by elements of a monoid of *polarities*, which makes a labelling the same
thing as a functor from the free category on the graph into the delooping of the monoid
[Baez2024](@cite); Baez and Chaudhuri take it further, to three kinds of morphism between
labelled graphs -- refining, simplifying and finding motifs -- and to a homology that counts
the feedback loops a composite acquires that neither part had [BaezChaudhuri2025](@cite).

A **Bayesian network** carries much more: a conditional probability table for every
mechanism rather than a sign. It also carries less, in one specific way: it must be
acyclic, so it cannot hold a loop at all.

This package provides the pure-Julia core and the two-way bridge:

  - [`Polarity`](@ref) is the label: [`POSITIVE`](@ref), [`NEGATIVE`](@ref),
    [`NO_EFFECT`](@ref), [`INDETERMINATE`](@ref), [`NONNEGATIVE`](@ref), and
    [`NONPOSITIVE`](@ref), forming a commutative idempotent rig under composition along a
    path (`*`) and combination in parallel (`+`).
  - [`polarity`](@ref polarity(::FiniteKernel, ::Integer)) reads a polarity off a
    conditional probability table, by stochastic monotonicity in the declared order of the
    states. Weakly monotone kernels compose, which is what makes the reading a labelling in
    Baez's sense rather than a convention: the polarity of a path really is the product of
    the polarities of its links.
  - [`causal_loop_diagram`](@ref causal_loop_diagram(::AbstractVector)) builds a pure-Julia
    [`CausalLoopDiagram`](@ref) from a list of links -- the sketch, drawn by hand, loops
    intact -- or, when `BayesianNetworks` is loaded, reads one off a
    `BayesianNetworks.BayesModel` in either an interventional (`:structural`) or an
    observational reading.
  - [`loops`](@ref), [`delayed_loops`](@ref) and [`instantaneous_loops`](@ref) enumerate
    the feedback and classify it. The distinction the last two draw is the one that matters
    for modelling: a loop with a delay in it is a loop a dynamic Bayesian network holds as
    it stands, the delayed link becoming a lagged input, and
    `causal_loop_diagram(::DynamicBayesModel)` (when `BayesianNetworks` is loaded) recovers
    it by collapsing the time index of a transition template. A loop with no delay asserts simultaneity and no Bayesian network holds it.
  - [`coarsen`](@ref), [`collapse_lags`](@ref) and [`compare_diagrams`](@ref) are the maps
    between diagrams: the push-forward of labels along a map of factors, its time-index
    special case, and a link-by-link comparison of two labellings of one graph.
  - [`occurrences`](@ref) and [`motif_census`](@ref) are the third of Baez and Chaudhuri's
    morphisms, finding motifs: a motif is itself a small labelled graph, an occurrence of
    it is a label-respecting embedding, and the census counts the shapes across a
    collection of diagrams. [`MOTIF_LIBRARY`](@ref) names the standard ones.
  - [`ranked_causal_loop_diagram`](@ref), [`RankedCausalLoopDiagram`](@ref),
    [`ranked_link`](@ref), [`order_polytope_constraints`](@ref),
    [`sample_rank_magnitudes`](@ref), and [`verify_rank_order`](@ref) extend diagrams with
    signed ordinal edge-strength rankings (such as `-3..+3`) and uniform order-polytope
    magnitude sampling, separating sign from ordinal magnitude without imposing arbitrary
    cardinal scales or equality among tied ranks.
  - [`to_dot`](@ref) exports pure-Julia Graphviz DOT source; when `BayesianNetworks` is
    loaded, `BayesianNetworks.to_graphviz` builds a `BayesianNetworks.Graphviz.Graph` for
    SVG/PNG rendering.
  - When `Catlab` is loaded (`CausalLoopDiagramsCatlabExt`), [`causal_loop_schema`](@ref),
    [`to_acset`](@ref), [`from_acset`](@ref), [`compose_open_catlab`](@ref),
    [`glue_open_catlab`](@ref), and [`otimes_open_catlab`](@ref) bridge diagrams to Catlab
    ACSets and colimits.

What the translation discards is worth stating plainly, because it is the reason a diagram
is a sketch and a network is a model. A polarity cannot hold a magnitude, so it cannot say
which of two loops through the same factor wins. It cannot hold an interaction: a link
whose sign depends on another parent comes out [`INDETERMINATE`](@ref), and a quantity that
is worth more alongside an intervention than alone has no expression in the diagram at all.
And it cannot hold a variable whose states have no order, which is what most decisions
between incomparable options are.

Part of the ecorecipes compositional Bayesian-network ecosystem (ADR 0009 compliant:
`ACSets`-free, `Catlab`-free, and `BayesianNetworks`-free core).
"""
module CausalLoopDiagrams

using OrderedCollections: OrderedDict

using LinearAlgebra: eigvals, issuccess, lu

using EcologicalInterfaces: EcologicalInterfaces, AbstractEcologicalAction, AbstractUtility,
    NoIntervention, apply_action, no_intervention, outcome,
    simulate, with_parameters

using FiniteKernels: FiniteKernel, FiniteAxis, FiniteSpace, cpt, axis_names, DEFAULT_ATOL

using Random: Random, AbstractRNG

using ResilienceCore: ResilienceCore
using ResilienceCore: SignPattern, quasi_sign_stability, press_sign_determinacy

# Polarities: the labels and how a conditional probability table is read as one
export Polarity, POSITIVE, NEGATIVE, NO_EFFECT, INDETERMINATE, NONNEGATIVE, NONPOSITIVE,
    polarities, sign_polarities, polarity, polarity_symbol, polarity_name, sign_leq,
    sign_join, sign_mul, sign_add, weaken_sign, is_strict_sign, is_weak_sign,
    is_definite_sign, path_polarity
# The diagram
export AbstractCausalLoopDiagram, CausalLoopDiagram, LinkSpec, link, delayed,
    causal_loop_diagram, add_factor!, add_link!
export nfactors, nlinks, factor_names, factor_name, has_factor, factor_id, link_table,
    has_link, link_polarity, link_delay, polarity_matrix, delay_matrix
# Loops
export Loop, loops, loop_polarity, loop_length, loop_summary, delayed_loops,
    instantaneous_loops, reinforcing, balancing, is_delayed
# Maps between diagrams
export coarsen, collapse_lags, compare_diagrams, DiagramComparison, subdiagram
# Open diagrams, refinement, Catlab ACSet bridge, and emergent feedback homology (ADR 0009)
export OpenCausalLoopDiagram, open_cld, apex, input_variables, outputs, output_variables,
    interface_variables, compose_open, glue_open, otimes_open, causal_loop_schema,
    to_acset, from_acset, compose_open_catlab, glue_open_catlab, otimes_open_catlab,
    refine_variable, betti1, EmergentFeedbackReport, emergent_feedback_homology,
    emergent_loops
# Motifs: the shapes a diagram is made of, and the census of them across a collection
export MotifOccurrence, host_factors, motif_factors, occurrences, count_occurrences,
    has_motif, motif_key, canonical_motif, MOTIF_LIBRARY, motif, motif_names,
    MotifCount, motif_census
# Drawing (pure-Julia DOT in core; `BayesianNetworks.to_graphviz` in extension)
export to_dot
# Qualitative stability, through ResilienceCore (re-exported: ResilienceCore owns them)
export SignPattern, quasi_sign_stability, press_sign_determinacy
# Qualitative press-perturbation management actions, scenarios, and EcologicalInterfaces verbs
export AbstractEcologicalAction, NoIntervention, no_intervention, with_parameters,
    apply_action, simulate, outcome
export PressAction, LinkIntervention, ResolveEdgeUncertainty, CompositeCLDAction,
    CLDDecisionProblem, CLDSimulation, indeterminate_edges, cld_utility,
    cld_decision_problem, edge_sign_study, edge_sign_experiment
# Ordinal edge-strength rankings and order-polytope sampling
export RankedLinkSpec, ranked_link, RankedCausalLoopDiagram, ranked_causal_loop_diagram,
    link_rank, rank_matrix, OrderPolytopeConstraint, order_polytope_constraints,
    sample_rank_magnitudes, verify_rank_order
# Exceptions (ADR 0013): the root and the four concrete types under it
export CausalLoopDiagramsError, UnknownFactorError, NotALoopError, TooManyLoopsError,
    TooManyOccurrencesError

include("polarity.jl")
include("errors.jl")
include("diagram.jl")
include("loops.jl")
include("morphisms.jl")
include("motifs.jl")
include("open.jl")
include("graphics.jl")
include("resilience.jl")
include("decision.jl")
include("ranked.jl")

end # module
