# The polarities a link can carry, and how a conditional probability table is read as one.
#
# Baez labels the edges of a causal loop diagram by elements of a monoid [Baez2024](@cite):
# the basic case is the sign group {+, -}, and adding an element for "indeterminate" gives
# the three-element monoid {+, 0, -}. Composition along a path multiplies.
#
# This package uses four polarities rather than three, because a conditional probability
# table distinguishes two cases that monoid writes alike: a table that does not depend on a
# parent at all (`NO_EFFECT`) and one that depends on it in no consistent direction
# (`INDETERMINATE`). The four are the subsets {0}, {+}, {-} and {0, +, -} of the sign
# hyperfield, which are closed under its multiplication and its (multivalued) addition, so
# they form a commutative rig: a sub-rig of the power-set rig Baez constructs from the sign
# hyperfield. Multiplication composes links along a path; addition combines parallel links,
# which is what coarsening a diagram needs (`coarsen`, `collapse_lags`).

"""
    Polarity

The label on a link of a [`CausalLoopDiagram`](@ref): one of the four core polarities
[`NO_EFFECT`](@ref), [`POSITIVE`](@ref), [`NEGATIVE`](@ref) and [`INDETERMINATE`](@ref),
or the two weak-monotonicity polarities [`NONNEGATIVE`](@ref) and [`NONPOSITIVE`](@ref).

The six values are the six non-empty addition-closed subsets `{0}`, `{+}`, `{-}`,
`{0, +}`, `{0, -}` and `{0, +, -}` of the sign hyperfield. They form a commutative
idempotent rig under its operations [Baez2024](@cite) (`*` / [`sign_mul`](@ref) composes
links along a path with unit `one(Polarity) == POSITIVE`, and `+` / [`sign_add`](@ref)
combines links in parallel with unit `zero(Polarity) == NO_EFFECT`), as well as a
join-semilattice under subset inclusion ([`sign_leq`](@ref) / `issubset`, with least upper
bound [`sign_join`](@ref) and top [`INDETERMINATE`](@ref)). The four core polarities
([`polarities`](@ref)) form a closed sub-rig. Negation is multiplication by `NEGATIVE`.

`show` prints the symbol ([`polarity_symbol`](@ref)), so a vector of polarities reads as
a row of signs.

```jldoctest
julia> POSITIVE * NEGATIVE
-

julia> NEGATIVE * NEGATIVE
+

julia> POSITIVE + NEGATIVE
?

julia> (one(Polarity), zero(Polarity))
(+, 0)
```
"""
struct Polarity
    code::UInt8
    function Polarity(code::Integer)
        0 <= code <= 5 ||
            throw(ArgumentError("a Polarity code is 0 to 5; got $(code). Use NO_EFFECT, " *
                                "POSITIVE, NEGATIVE, INDETERMINATE, NONNEGATIVE or " *
                                "NONPOSITIVE."))
        return new(UInt8(code))
    end
end

"""
    NO_EFFECT

The polarity of a link along which nothing moves: the table of the child does not depend
on this parent at all (`{0}`). It is the additive unit of [`Polarity`](@ref)
(`zero(Polarity)`) and absorbing for `*`, and prints as `0`.

Baez's three-element monoid `{+, 0, -}` writes `0` for an *indeterminate* sign and has no
element for this one; here the two are [`INDETERMINATE`](@ref) and `NO_EFFECT`
respectively, because a conditional probability table tells them apart.
"""
const NO_EFFECT = Polarity(0)

"""
    POSITIVE

The polarity of a link along which the child moves the same way as the parent (`{+}`):
raising the parent raises the child in the sense of stochastic dominance (see
[`polarity`](@ref polarity(::FiniteKernel, ::Integer))). It is the multiplicative unit of
[`Polarity`](@ref) (`one(Polarity)`) and prints as `+`.
"""
const POSITIVE = Polarity(1)

"""
    NEGATIVE

The polarity of a link along which the child moves the opposite way to the parent (`{-}`).
Prints as `-`.
"""
const NEGATIVE = Polarity(2)

"""
    INDETERMINATE

The polarity of a link with no consistent direction (`{0, +, -}`): the child depends on the
parent, but whether it rises or falls depends on the other parents, or on which pair of
parent levels is compared. Prints as `?`.

This is the top element of the six-element sign poset, the value a genuine interaction
takes, and the honest label for a link out of a variable whose states carry no order at
all (a treatment with several incomparable options, say);
[`causal_loop_diagram`](@ref causal_loop_diagram(::BayesModel)) takes an `unordered`
keyword that marks such variables.
"""
const INDETERMINATE = Polarity(3)

"""
    NONNEGATIVE

The weak-monotonicity polarity `{0, +}`: the child never falls as the parent rises, and
may remain flat. Prints as `0+`.

`NONNEGATIVE` is the least upper bound `sign_join(NO_EFFECT, POSITIVE)` in the six-element
sign poset. Weak monotonicity is closed under composition (`NONNEGATIVE * NONNEGATIVE ==
NONNEGATIVE`), which is the lax-functorial sign domain for multi-state kernels where two
strictly `POSITIVE` steps can compose to `NO_EFFECT`.
"""
const NONNEGATIVE = Polarity(4)

"""
    NONPOSITIVE

The weak-monotonicity polarity `{0, -}`: the child never rises as the parent rises, and
may remain flat. Prints as `0-`.

`NONPOSITIVE` is the least upper bound `sign_join(NO_EFFECT, NEGATIVE)` in the six-element
sign poset, and `-NONNEGATIVE == NONPOSITIVE`.
"""
const NONPOSITIVE = Polarity(5)

"""
    polarities() -> NTuple{4, Polarity}

The four core polarities in the order [`NO_EFFECT`](@ref), [`POSITIVE`](@ref),
[`NEGATIVE`](@ref), [`INDETERMINATE`](@ref). See [`sign_polarities`](@ref) for all six
elements of the weak/strict sign poset.
"""
polarities() = (NO_EFFECT, POSITIVE, NEGATIVE, INDETERMINATE)

"""
    sign_polarities() -> NTuple{6, Polarity}

All six elements of the weak/strict sign poset in the order [`NO_EFFECT`](@ref),
[`POSITIVE`](@ref), [`NEGATIVE`](@ref), [`NONNEGATIVE`](@ref), [`NONPOSITIVE`](@ref),
[`INDETERMINATE`](@ref).
"""
function sign_polarities()
    return (NO_EFFECT, POSITIVE, NEGATIVE, NONNEGATIVE, NONPOSITIVE, INDETERMINATE)
end

# Multiplication (composition along a path), addition (parallel links), join (least upper
# bound in the subset poset), and subset inclusion (`<=`), as 6x6 tables indexed by
# `code + 1` (0 = NO_EFFECT, 1 = POSITIVE, 2 = NEGATIVE, 3 = INDETERMINATE,
# 4 = NONNEGATIVE, 5 = NONPOSITIVE). Written out explicitly so that the Lean project's
# tables in `proofs/CausalLoopDiagramsProofs/SignPoset6.lean` can be compared line by line.
const _TIMES = Polarity[NO_EFFECT NO_EFFECT NO_EFFECT NO_EFFECT NO_EFFECT NO_EFFECT
                        NO_EFFECT POSITIVE NEGATIVE INDETERMINATE NONNEGATIVE NONPOSITIVE
                        NO_EFFECT NEGATIVE POSITIVE INDETERMINATE NONPOSITIVE NONNEGATIVE
                        NO_EFFECT INDETERMINATE INDETERMINATE INDETERMINATE INDETERMINATE INDETERMINATE
                        NO_EFFECT NONNEGATIVE NONPOSITIVE INDETERMINATE NONNEGATIVE NONPOSITIVE
                        NO_EFFECT NONPOSITIVE NONNEGATIVE INDETERMINATE NONPOSITIVE NONNEGATIVE]

const _PLUS = Polarity[NO_EFFECT POSITIVE NEGATIVE INDETERMINATE NONNEGATIVE NONPOSITIVE
                       POSITIVE POSITIVE INDETERMINATE INDETERMINATE POSITIVE INDETERMINATE
                       NEGATIVE INDETERMINATE NEGATIVE INDETERMINATE INDETERMINATE NEGATIVE
                       INDETERMINATE INDETERMINATE INDETERMINATE INDETERMINATE INDETERMINATE INDETERMINATE
                       NONNEGATIVE POSITIVE INDETERMINATE INDETERMINATE NONNEGATIVE INDETERMINATE
                       NONPOSITIVE INDETERMINATE NEGATIVE INDETERMINATE INDETERMINATE NONPOSITIVE]

const _JOIN = Polarity[NO_EFFECT NONNEGATIVE NONPOSITIVE INDETERMINATE NONNEGATIVE NONPOSITIVE
                       NONNEGATIVE POSITIVE INDETERMINATE INDETERMINATE NONNEGATIVE INDETERMINATE
                       NONPOSITIVE INDETERMINATE NEGATIVE INDETERMINATE INDETERMINATE NONPOSITIVE
                       INDETERMINATE INDETERMINATE INDETERMINATE INDETERMINATE INDETERMINATE INDETERMINATE
                       NONNEGATIVE NONNEGATIVE INDETERMINATE INDETERMINATE NONNEGATIVE INDETERMINATE
                       NONPOSITIVE INDETERMINATE NONPOSITIVE INDETERMINATE INDETERMINATE NONPOSITIVE]

const _LEQ = Bool[true false false true true true
                  false true false true true false
                  false false true true false true
                  false false false true false false
                  false false false true true false
                  false false false true false true]

Base.:*(a::Polarity, b::Polarity) = _TIMES[Int(a.code) + 1, Int(b.code) + 1]
Base.:+(a::Polarity, b::Polarity) = _PLUS[Int(a.code) + 1, Int(b.code) + 1]
Base.:-(a::Polarity) = a * NEGATIVE
Base.one(::Type{Polarity}) = POSITIVE
Base.one(::Polarity) = POSITIVE
Base.zero(::Type{Polarity}) = NO_EFFECT
Base.zero(::Polarity) = NO_EFFECT

"""
    sign_mul(a::Polarity, b::Polarity) -> Polarity

Compose two polarities along a path in the six-element sign rig. Identical to `a * b`.
"""
sign_mul(a::Polarity, b::Polarity) = a * b

"""
    sign_add(a::Polarity, b::Polarity) -> Polarity

Combine two parallel polarities in the six-element sign hyperfield rig. Identical to
`a + b`: e.g. `sign_add(NONNEGATIVE, POSITIVE) === POSITIVE` and
`sign_add(NONNEGATIVE, NEGATIVE) === INDETERMINATE`.
"""
sign_add(a::Polarity, b::Polarity) = a + b

"""
    sign_leq(a::Polarity, b::Polarity) -> Bool

Subset-inclusion partial order `a ⊑ b` in the six-element weak/strict sign poset:
`{0}`, `{+}` and `{-}` are the minimal atoms, `{0}` and `{+}` sit below
[`NONNEGATIVE`](@ref) (`{0, +}`), `{0}` and `{-}` sit below [`NONPOSITIVE`](@ref)
(`{0, -}`), and every element sits below [`INDETERMINATE`](@ref) (`{0, +, -}`).

Identical to `issubset(a, b)`.
"""
sign_leq(a::Polarity, b::Polarity) = _LEQ[Int(a.code) + 1, Int(b.code) + 1]

"""
    sign_join(a::Polarity, b::Polarity) -> Polarity
    sign_join(a::Polarity, b::Polarity, rest::Polarity...) -> Polarity

Least upper bound (join) in the six-element sign poset ordered by [`sign_leq`](@ref).
For example `sign_join(NO_EFFECT, POSITIVE) === NONNEGATIVE`,
`sign_join(NO_EFFECT, NEGATIVE) === NONPOSITIVE`, and
`sign_join(POSITIVE, NEGATIVE) === INDETERMINATE`.
"""
sign_join(a::Polarity, b::Polarity) = _JOIN[Int(a.code) + 1, Int(b.code) + 1]
function sign_join(a::Polarity, b::Polarity, rest::Polarity...)
    return foldl(sign_join, rest; init=sign_join(a, b))
end

"""
    weaken_sign(p::Polarity) -> Polarity

Adjoin zero to a sign: `sign_join(p, NO_EFFECT)`. Maps [`POSITIVE`](@ref) to
[`NONNEGATIVE`](@ref), [`NEGATIVE`](@ref) to [`NONPOSITIVE`](@ref), and leaves
[`NO_EFFECT`](@ref), [`NONNEGATIVE`](@ref), [`NONPOSITIVE`](@ref) and
[`INDETERMINATE`](@ref) unchanged.
"""
weaken_sign(p::Polarity) = sign_join(p, NO_EFFECT)

"""
    is_strict_sign(p::Polarity) -> Bool

Whether `p` is a strictly signed polarity admitting no zero: [`POSITIVE`](@ref) or
[`NEGATIVE`](@ref).
"""
is_strict_sign(p::Polarity) = p == POSITIVE || p == NEGATIVE

"""
    is_weak_sign(p::Polarity) -> Bool

Whether `p` is one of the two weak-monotonicity polarities admitting zero and one sign:
[`NONNEGATIVE`](@ref) or [`NONPOSITIVE`](@ref).
"""
is_weak_sign(p::Polarity) = p == NONNEGATIVE || p == NONPOSITIVE

"""
    is_definite_sign(p::Polarity) -> Bool

Whether `p` is a singleton polarity: [`NO_EFFECT`](@ref), [`POSITIVE`](@ref) or
[`NEGATIVE`](@ref). Path composition over definite signs is strictly functorial.
"""
is_definite_sign(p::Polarity) = p == NO_EFFECT || p == POSITIVE || p == NEGATIVE

"""
    path_polarity(ps::AbstractVector{Polarity}) -> Polarity

The polarity of a sequence of link polarities along a path: their product in the
six-element sign rig, with `one(Polarity) == POSITIVE` for the empty path.
"""
path_polarity(ps::AbstractVector{Polarity}) = reduce(sign_mul, ps; init=one(Polarity))

"""
    issubset(a::Polarity, b::Polarity) -> Bool

Whether every sign `a` admits is a sign `b` admits, in the subset order on the six-element
sign poset (see [`sign_leq`](@ref)): `{0}`, `{+}` and `{-}` are the three atoms,
`{0}, {+} ⊆ {0, +}` ([`NONNEGATIVE`](@ref)), `{0}, {-} ⊆ {0, -}` ([`NONPOSITIVE`](@ref)),
and all six sit below `{0, +, -}` ([`INDETERMINATE`](@ref)). On the four core polarities
this reduces to `a == b || b == INDETERMINATE`.

This is the order a motif matches along (see [`occurrences`](@ref)), and the direction
matters: a motif link matches a diagram's link when `issubset(diagram_label,
motif_label)`, the label found being one of the signs the motif will admit. So a motif link
labelled `INDETERMINATE` matches any sign, one labelled `NONNEGATIVE` matches `NO_EFFECT`,
`POSITIVE` or `NONNEGATIVE`, and one labelled `POSITIVE` matches a positive link alone.

```jldoctest
julia> issubset(POSITIVE, INDETERMINATE)
true

julia> issubset(INDETERMINATE, POSITIVE)
false

julia> issubset(POSITIVE, NEGATIVE)
false
```
"""
Base.issubset(a::Polarity, b::Polarity) = sign_leq(a, b)

const _SYMBOLS = ("0", "+", "-", "?", "0+", "0-")
const _NAMES = (:no_effect, :positive, :negative, :indeterminate, :nonnegative,
                :nonpositive)

"""
    polarity_symbol(p::Polarity) -> String

The short symbol of a polarity, as the figures and tables print it: `"0"`, `"+"`, `"-"`,
`"?"`, `"0+"` or `"0-"`.
"""
polarity_symbol(p::Polarity) = _SYMBOLS[Int(p.code) + 1]

"""
    polarity_name(p::Polarity) -> Symbol

The polarity as a word: `:no_effect`, `:positive`, `:negative`, `:indeterminate`,
`:nonnegative` or `:nonpositive`.
"""
polarity_name(p::Polarity) = _NAMES[Int(p.code) + 1]

Base.show(io::IO, p::Polarity) = print(io, polarity_symbol(p))

# Reading a polarity off a conditional probability table
########################################################

"""
    polarity(k::FiniteKernel, position::Integer; atol = DEFAULT_ATOL) -> Polarity
    polarity(k::FiniteKernel, parent::Symbol; atol = DEFAULT_ATOL) -> Polarity

The polarity of the dependence of a kernel's child on one of its parents, named or given
by its position in the domain: the direction in which the child's distribution moves as
that parent rises through its states, with the other parents held fixed.

The test is **stochastic monotonicity** in the declared order of the states. Writing
`F(j | x)` for the probability that the child is in state `j` or later given parent level
`x`, the kernel is increasing in that parent when `F(j | x)` never decreases as `x` rises,
for every `j` and every configuration of the other parents, and decreasing when it never
increases. So

  - [`POSITIVE`](@ref) -- increasing and not constant,
  - [`NEGATIVE`](@ref) -- decreasing and not constant,
  - [`NO_EFFECT`](@ref) -- the child's distribution does not depend on this parent,
  - [`INDETERMINATE`](@ref) -- neither, which is what an interaction with another parent
    looks like.

`atol` is the slack allowed in each comparison; it defaults to FiniteKernels'
`DEFAULT_ATOL`.

Weak stochastic monotonicity is preserved by composition: if the child's distribution is
weakly increasing (`{0, +}`) in the parent and a further kernel is weakly monotone in the
child, the composite is weakly monotone in the direction predicted by `Polarity`
multiplication (`POSITIVE` or `NO_EFFECT` for `+ ⋅ +` and `- ⋅ -`; `NEGATIVE` or
`NO_EFFECT` for `+ ⋅ -` and `- ⋅ +`), and a constant (`NO_EFFECT`) link on either side
makes the composite `NO_EFFECT`. That weak-monotonicity composition theorem is proved for
one-parent kernels in exact arithmetic in
`proofs/CausalLoopDiagramsProofs/Theory/Composition.lean` (`reads_comp` and
`polarity_comp`, where `Increasing` and `Decreasing` are weak monotonicity and include
constant kernels). Strict `POSITIVE`/`NEGATIVE` polarities are **not** strictly
functorial on three or more states: two `POSITIVE` kernels whose non-constant regions do
not overlap can compose to `NO_EFFECT`, and an `INDETERMINATE` kernel composed with a
`POSITIVE` kernel can collapse to `POSITIVE` (a strict subset of `INDETERMINATE` in the
subset order). On two-state kernels every non-constant kernel is strictly monotone on the
single step, so `POSITIVE` and `NEGATIVE` multiply strictly there. The direction depends on
the order the states were *declared* in; a variable whose states run from best to worst
reads backwards, which is what the `reversed` keyword of
[`causal_loop_diagram`](@ref causal_loop_diagram(::BayesModel)) is for.

Both state orders matter, so a kernel over unordered states has no meaningful polarity;
nothing here can detect that, and it is the caller's business to say so.

```jldoctest
julia> X = FiniteAxis(:Rain, [:dry, :wet]);

julia> Y = FiniteAxis(:Grass, [:brown, :green]);

julia> polarity(cpt(X, Y, [0.9 0.1; 0.2 0.8]), :Rain)
+

julia> polarity(cpt(X, Y, [0.5 0.5; 0.5 0.5]), :Rain)
0
```
"""
function polarity(k::FiniteKernel, position::Integer; atol::Real=DEFAULT_ATOL)
    ndims(k.codom) == 1 ||
        throw(ArgumentError("polarity needs a kernel with one child axis; this one has " *
                            "$(ndims(k.codom))."))
    table = cpt(k)
    nparents = ndims(table) - 1
    1 <= position <= nparents ||
        throw(ArgumentError("position $(position) is outside the $(nparents) parents of " *
                            "the kernel."))
    # Bring the parent of interest to the front and flatten the others, so that the scan
    # below is over (level, other configuration, child state) whatever the rank.
    rest = filter(!=(Int(position)), 1:nparents)
    block = reshape(permutedims(table, (Int(position), rest..., nparents + 1)),
                    size(table, position), :, size(table, nparents + 1))
    nlevels = size(block, 1)
    nlevels <= 1 && return NO_EFFECT
    T = float(eltype(block))
    tails = Vector{T}(undef, nlevels)
    up = true
    down = true
    # Compare every level against the running prefix max/min of earlier levels' tail
    # probabilities, which is equivalent to checking all pairs l1 < l2 and prevents
    # cumulative sub-`atol` drift across many parent levels from being missed.
    for other in axes(block, 2)
        fill!(tails, zero(T))
        for j in reverse(axes(block, 3))     # tail probabilities, from the top state down
            for level in 1:nlevels
                tails[level] += block[level, other, j]
            end
            max_prev = tails[1]
            min_prev = tails[1]
            for level in 2:nlevels
                t = tails[level]
                t < max_prev - atol && (up = false)
                t > min_prev + atol && (down = false)
                up || down || return INDETERMINATE
                t > max_prev && (max_prev = t)
                t < min_prev && (min_prev = t)
            end
        end
    end
    up && down && return NO_EFFECT           # every level gives the same distribution
    return up ? POSITIVE : NEGATIVE
end

function polarity(k::FiniteKernel, parent::Symbol; atol::Real=DEFAULT_ATOL)
    names = axis_names(k.dom)
    position = findfirst(==(parent), names)
    position === nothing &&
        throw(ArgumentError("the kernel has no parent $(repr(parent)); its parents are " *
                            "$(names)."))
    return polarity(k, position; atol=atol)
end
