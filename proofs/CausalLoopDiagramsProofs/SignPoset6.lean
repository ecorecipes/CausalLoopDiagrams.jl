import CausalLoopDiagramsProofs.Basic

/-!
# The 6-element weak/strict sign poset and lax functoriality

This module formalises the six-element weak/strict sign poset `Sign6`:

  - `zero`   = `{0}`
  - `pos`    = `{+}`
  - `neg`    = `{-}`
  - `nonneg` = `{0, +}`
  - `nonpos` = `{0, -}`
  - `ambig`  = `{-, 0, +}`

ordered by subset inclusion `le` (`⊑`). These are the six non-empty addition-closed
subsets of the sign hyperfield. Together they form:

1. A **partial order** with greatest element `ambig` and a **join-semilattice** under
   least upper bound `join` (`le_join_left`, `le_join_right`, `join_le`).
2. A **commutative idempotent rig** under path multiplication `mul` and parallel
   hyperfield addition `add`, both **sound** with respect to integer concretisation
   `toSet : Sign6 → Int → Prop` (`mul_sound`, `add_sound`) and **monotone** in `le`
   (`mul_mono`, `add_mono`).
3. The target of a **lax functor** for path polarities:
   - on a single sign path, `pathSign (p ++ q) = mul (pathSign p) (pathSign q)` (and hence
     `le (pathSign (p ++ q)) (mul (pathSign p) (pathSign q)) = true`), with strict equality
     preserving definite signs `{zero, pos, neg}`;
   - under `join`-aggregation of correlated path realisations, composition is strictly lax:
     `aggPathSign (p ++ q) ⊑ mul (aggPathSign p) (aggPathSign q)`, with explicit strict
     inequality witnesses for both weak (`zero ⊏ nonneg`) and ambiguous (`pos ⊏ ambig`)
     composition;
   - for monotone endomaps `Fin n → Fin n`, weak sign reading is laxly functorial across
     arbitrary path concatenation `pathMapSign (fs ++ gs) ⊑ mul (pathMapSign fs) (pathMapSign gs)`,
     strictly functorial on 2-state maps (`strictMapSign2_comp_eq`), and strictly lax on
     3-state maps (`weakMapSign_strict_witness`).

Mathlib-free by design (ADR 0026 / ADR 0028): every proof uses only Lean 4 core.
-/

set_option autoImplicit false

namespace CausalLoopDiagrams

/-- The six-element weak/strict sign poset: the six non-empty addition-closed subsets of
the sign hyperfield `{-1, 0, +1}`. -/
inductive Sign6 where
  /-- `{0}`: identically zero / no effect. -/
  | zero : Sign6
  /-- `{+}`: strictly positive. -/
  | pos : Sign6
  /-- `{-}`: strictly negative. -/
  | neg : Sign6
  /-- `{0, +}`: weakly positive (nonnegative). -/
  | nonneg : Sign6
  /-- `{0, -}`: weakly negative (nonpositive). -/
  | nonpos : Sign6
  /-- `{-, 0, +}`: ambiguous / indeterminate. -/
  | ambig : Sign6
  deriving DecidableEq, Repr, Inhabited

namespace Sign6

/-- Concretisation into subsets of the integers (`Int → Prop`). -/
def toSet : Sign6 → Int → Prop
  | zero, z => z = 0
  | pos, z => z > 0
  | neg, z => z < 0
  | nonneg, z => z ≥ 0
  | nonpos, z => z ≤ 0
  | ambig, _ => True

/-- Concretisation into subsets of the three-element sign set `{-1, 0, +1}`, indexed by
`Fin 3` (`0 ↦ -1`, `1 ↦ 0`, `2 ↦ +1`). -/
def toSign3 : Sign6 → Fin 3 → Bool
  | zero, ⟨0, _⟩ => false
  | zero, ⟨1, _⟩ => true
  | zero, ⟨2, _⟩ => false
  | pos, ⟨0, _⟩ => false
  | pos, ⟨1, _⟩ => false
  | pos, ⟨2, _⟩ => true
  | neg, ⟨0, _⟩ => true
  | neg, ⟨1, _⟩ => false
  | neg, ⟨2, _⟩ => false
  | nonneg, ⟨0, _⟩ => false
  | nonneg, ⟨1, _⟩ => true
  | nonneg, ⟨2, _⟩ => true
  | nonpos, ⟨0, _⟩ => true
  | nonpos, ⟨1, _⟩ => true
  | nonpos, ⟨2, _⟩ => false
  | ambig, _ => true

/-- Subset-inclusion partial order `a ⊑ b`, matching `_LEQ` in `src/polarity.jl`. -/
def le : Sign6 → Sign6 → Bool
  | zero, zero => true
  | zero, pos => false
  | zero, neg => false
  | zero, nonneg => true
  | zero, nonpos => true
  | zero, ambig => true
  | pos, zero => false
  | pos, pos => true
  | pos, neg => false
  | pos, nonneg => true
  | pos, nonpos => false
  | pos, ambig => true
  | neg, zero => false
  | neg, pos => false
  | neg, neg => true
  | neg, nonneg => false
  | neg, nonpos => true
  | neg, ambig => true
  | nonneg, zero => false
  | nonneg, pos => false
  | nonneg, neg => false
  | nonneg, nonneg => true
  | nonneg, nonpos => false
  | nonneg, ambig => true
  | nonpos, zero => false
  | nonpos, pos => false
  | nonpos, neg => false
  | nonpos, nonneg => false
  | nonpos, nonpos => true
  | nonpos, ambig => true
  | ambig, zero => false
  | ambig, pos => false
  | ambig, neg => false
  | ambig, nonneg => false
  | ambig, nonpos => false
  | ambig, ambig => true

/-- Least upper bound (join) in `(Sign6, le)`, matching `_JOIN` in `src/polarity.jl`. -/
def join : Sign6 → Sign6 → Sign6
  | zero, zero => zero
  | zero, pos => nonneg
  | zero, neg => nonpos
  | zero, nonneg => nonneg
  | zero, nonpos => nonpos
  | zero, ambig => ambig
  | pos, zero => nonneg
  | pos, pos => pos
  | pos, neg => ambig
  | pos, nonneg => nonneg
  | pos, nonpos => ambig
  | pos, ambig => ambig
  | neg, zero => nonpos
  | neg, pos => ambig
  | neg, neg => neg
  | neg, nonneg => ambig
  | neg, nonpos => nonpos
  | neg, ambig => ambig
  | nonneg, zero => nonneg
  | nonneg, pos => nonneg
  | nonneg, neg => ambig
  | nonneg, nonneg => nonneg
  | nonneg, nonpos => ambig
  | nonneg, ambig => ambig
  | nonpos, zero => nonpos
  | nonpos, pos => ambig
  | nonpos, neg => nonpos
  | nonpos, nonneg => ambig
  | nonpos, nonpos => nonpos
  | nonpos, ambig => ambig
  | ambig, _ => ambig

/-- Composition along a path in `Sign6`, matching `_TIMES` in `src/polarity.jl`. -/
def mul : Sign6 → Sign6 → Sign6
  | zero, _ => zero
  | _, zero => zero
  | pos, b => b
  | neg, pos => neg
  | neg, neg => pos
  | neg, nonneg => nonpos
  | neg, nonpos => nonneg
  | neg, ambig => ambig
  | nonneg, pos => nonneg
  | nonneg, neg => nonpos
  | nonneg, nonneg => nonneg
  | nonneg, nonpos => nonpos
  | nonneg, ambig => ambig
  | nonpos, pos => nonpos
  | nonpos, neg => nonneg
  | nonpos, nonneg => nonpos
  | nonpos, nonpos => nonneg
  | nonpos, ambig => ambig
  | ambig, pos => ambig
  | ambig, neg => ambig
  | ambig, nonneg => ambig
  | ambig, nonpos => ambig
  | ambig, ambig => ambig

/-- Parallel combination in the sign hyperfield rig, matching `_PLUS` in `src/polarity.jl`. -/
def add : Sign6 → Sign6 → Sign6
  | zero, b => b
  | a, zero => a
  | pos, pos => pos
  | pos, neg => ambig
  | pos, nonneg => pos
  | pos, nonpos => ambig
  | pos, ambig => ambig
  | neg, pos => ambig
  | neg, neg => neg
  | neg, nonneg => ambig
  | neg, nonpos => neg
  | neg, ambig => ambig
  | nonneg, pos => pos
  | nonneg, neg => ambig
  | nonneg, nonneg => nonneg
  | nonneg, nonpos => ambig
  | nonneg, ambig => ambig
  | nonpos, pos => ambig
  | nonpos, neg => neg
  | nonpos, nonneg => ambig
  | nonpos, nonpos => nonpos
  | nonpos, ambig => ambig
  | ambig, pos => ambig
  | ambig, neg => ambig
  | ambig, nonneg => ambig
  | ambig, nonpos => ambig
  | ambig, ambig => ambig

/-- Multiplicative unit (`pos`). -/
def one : Sign6 := pos

/-- Sign negation: multiplication by `neg`. -/
def negSign (a : Sign6) : Sign6 := mul a neg

/-- Adjoin zero to a sign: closure operator `a ↦ join a zero`. -/
def weaken (a : Sign6) : Sign6 := join a zero

/-- Strictly signed (non-zero singleton): `pos` or `neg`. -/
def isStrict : Sign6 → Bool
  | pos => true
  | neg => true
  | _ => false

/-- Weakly signed (includes zero and one direction): `nonneg` or `nonpos`. -/
def isWeak : Sign6 → Bool
  | nonneg => true
  | nonpos => true
  | _ => false

/-- Singleton (definite) sign: `zero`, `pos`, or `neg`. -/
def isDefinite : Sign6 → Bool
  | zero => true
  | pos => true
  | neg => true
  | _ => false

/-- Canonical embedding of the four-element `Polarity` rig into `Sign6`. -/
def fromPolarity : Polarity → Sign6
  | Polarity.noEffect => zero
  | Polarity.positive => pos
  | Polarity.negative => neg
  | Polarity.indeterminate => ambig

instance : Mul Sign6 := ⟨mul⟩
instance : Add Sign6 := ⟨add⟩

/-! ## Partial order and concretisation -/

theorem le_refl (a : Sign6) : le a a = true := by
  cases a <;> rfl

theorem le_top (a : Sign6) : le a ambig = true := by
  cases a <;> rfl

theorem le_antisymm (a b : Sign6) (hab : le a b = true) (hba : le b a = true) : a = b := by
  revert hab hba
  cases a <;> cases b <;> decide

theorem le_trans (a b c : Sign6) (hab : le a b = true) (hbc : le b c = true) :
    le a c = true := by
  revert hab hbc
  cases a <;> cases b <;> cases c <;> decide

theorem le_iff_toSign3 (a b : Sign6) :
    le a b = true ↔ ∀ i : Fin 3, toSign3 a i = true → toSign3 b i = true := by
  cases a <;> cases b <;> decide

/-- Representative integer for each slot of `Fin 3`: `0 ↦ -1`, `1 ↦ 0`, `2 ↦ +1`. -/
def signVal : Fin 3 → Int
  | ⟨0, _⟩ => -1
  | ⟨1, _⟩ => 0
  | ⟨2, _⟩ => 1

theorem toSign3_iff_toSet (a : Sign6) (i : Fin 3) :
    toSign3 a i = true ↔ toSet a (signVal i) := by
  rcases i with ⟨v, hv⟩
  match v, hv with
  | 0, _ | 1, _ | 2, _ => cases a <;> simp [toSign3, toSet, signVal]

theorem le_iff_toSet (a b : Sign6) :
    le a b = true ↔ ∀ z : Int, toSet a z → toSet b z := by
  constructor
  · intro h z hz
    cases a <;> cases b <;> simp only [le, toSet] at h hz ⊢
    all_goals first | trivial | omega | cases h
  · intro h
    rw [le_iff_toSign3]
    intro i hi
    exact (toSign3_iff_toSet b i).mpr (h (signVal i) ((toSign3_iff_toSet a i).mp hi))

/-! ## Join-semilattice -/

theorem le_join_left (a b : Sign6) : le a (join a b) = true := by
  cases a <;> cases b <;> decide

theorem le_join_right (a b : Sign6) : le b (join a b) = true := by
  cases a <;> cases b <;> decide

theorem join_le (a b c : Sign6) (ha : le a c = true) (hb : le b c = true) :
    le (join a b) c = true := by
  revert ha hb
  cases a <;> cases b <;> cases c <;> decide

theorem join_comm (a b : Sign6) : join a b = join b a := by
  cases a <;> cases b <;> rfl

theorem join_assoc (a b c : Sign6) : join (join a b) c = join a (join b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem join_idem (a : Sign6) : join a a = a := by
  cases a <;> rfl

theorem join_mono (a a' b b' : Sign6) (ha : le a a' = true) (hb : le b b' = true) :
    le (join a b) (join a' b') = true := by
  exact join_le a b (join a' b')
    (le_trans a a' (join a' b') ha (le_join_left a' b'))
    (le_trans b b' (join a' b') hb (le_join_right a' b'))

theorem join_sound (a b : Sign6) (z : Int) (h : toSet a z ∨ toSet b z) :
    toSet (join a b) z := by
  rcases h with ha | hb
  · exact (le_iff_toSet a (join a b)).mp (le_join_left a b) z ha
  · exact (le_iff_toSet b (join a b)).mp (le_join_right a b) z hb

theorem weaken_ge (a : Sign6) : le a (weaken a) = true := le_join_left a zero

theorem weaken_idem (a : Sign6) : weaken (weaken a) = weaken a := by
  cases a <;> rfl

theorem weaken_mono (a b : Sign6) (hab : le a b = true) :
    le (weaken a) (weaken b) = true :=
  join_mono a b zero zero hab (le_refl zero)

/-! ## Commutative idempotent rig laws, monotonicity, and integer soundness -/

theorem mul_comm (a b : Sign6) : mul a b = mul b a := by
  cases a <;> cases b <;> rfl

theorem mul_assoc (a b c : Sign6) : mul (mul a b) c = mul a (mul b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem one_mul (a : Sign6) : mul one a = a := by cases a <;> rfl

theorem mul_one (a : Sign6) : mul a one = a := by cases a <;> rfl

theorem zero_mul (a : Sign6) : mul zero a = zero := by cases a <;> rfl

theorem mul_zero (a : Sign6) : mul a zero = zero := by cases a <;> rfl

theorem add_comm (a b : Sign6) : add a b = add b a := by
  cases a <;> cases b <;> rfl

theorem add_assoc (a b c : Sign6) : add (add a b) c = add a (add b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem zero_add (a : Sign6) : add zero a = a := by cases a <;> rfl

theorem add_zero (a : Sign6) : add a zero = a := by cases a <;> rfl

theorem add_idem (a : Sign6) : add a a = a := by cases a <;> rfl

theorem left_distrib (a b c : Sign6) :
    mul a (add b c) = add (mul a b) (mul a c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem right_distrib (a b c : Sign6) :
    mul (add a b) c = add (mul a c) (mul b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem negSign_negSign (a : Sign6) : negSign (negSign a) = a := by
  cases a <;> rfl

theorem negSign_mul (a b : Sign6) : negSign (mul a b) = mul (negSign a) b := by
  cases a <;> cases b <;> rfl

theorem mul_mono (a a' b b' : Sign6) (ha : le a a' = true) (hb : le b b' = true) :
    le (mul a b) (mul a' b') = true := by
  revert ha hb
  cases a <;> cases a' <;> cases b <;> cases b' <;> decide

theorem add_mono (a a' b b' : Sign6) (ha : le a a' = true) (hb : le b b' = true) :
    le (add a b) (add a' b') = true := by
  revert ha hb
  cases a <;> cases a' <;> cases b <;> cases b' <;> decide

theorem mul_join_distrib (a b c : Sign6) :
    mul a (join b c) = join (mul a b) (mul a c) := by
  cases a <;> cases b <;> cases c <;> rfl

private theorem int_mul_pos_of_neg_of_neg {x y : Int} (hx : x < 0) (hy : y < 0) :
    x * y > 0 := by
  have h1 : -x > 0 := by omega
  have h2 : -y > 0 := by omega
  have h3 : (-x) * (-y) > 0 := Int.mul_pos h1 h2
  rw [Int.neg_mul_neg] at h3
  exact h3

private theorem int_mul_neg_of_pos_of_neg {x y : Int} (hx : x > 0) (hy : y < 0) :
    x * y < 0 := by
  have h2 : -y > 0 := by omega
  have h3 : x * (-y) > 0 := Int.mul_pos hx h2
  rw [Int.mul_neg] at h3
  omega

private theorem int_mul_neg_of_neg_of_pos {x y : Int} (hx : x < 0) (hy : y > 0) :
    x * y < 0 := by
  rw [Int.mul_comm]
  exact int_mul_neg_of_pos_of_neg hy hx

private theorem int_mul_nonneg_of_nonpos_of_nonpos {x y : Int} (hx : x ≤ 0) (hy : y ≤ 0) :
    x * y ≥ 0 := by
  have h1 : -x ≥ 0 := by omega
  have h2 : -y ≥ 0 := by omega
  have h3 : (-x) * (-y) ≥ 0 := Int.mul_nonneg h1 h2
  rw [Int.neg_mul_neg] at h3
  exact h3

private theorem int_mul_nonpos_of_nonneg_of_nonpos {x y : Int} (hx : x ≥ 0) (hy : y ≤ 0) :
    x * y ≤ 0 := by
  have h2 : -y ≥ 0 := by omega
  have h3 : x * (-y) ≥ 0 := Int.mul_nonneg hx h2
  rw [Int.mul_neg] at h3
  omega

private theorem int_mul_nonpos_of_nonpos_of_nonneg {x y : Int} (hx : x ≤ 0) (hy : y ≥ 0) :
    x * y ≤ 0 := by
  rw [Int.mul_comm]
  exact int_mul_nonpos_of_nonneg_of_nonpos hy hx

/-- Soundness of `Sign6.mul` with respect to integer multiplication. -/
theorem mul_sound (a b : Sign6) (x y : Int) (hx : toSet a x) (hy : toSet b y) :
    toSet (mul a b) (x * y) := by
  cases a <;> cases b <;> simp only [mul, toSet] at hx hy ⊢
  all_goals first
    | trivial
    | (subst hx; simp)
    | (subst hy; simp)
    | exact Int.mul_pos hx hy
    | exact int_mul_pos_of_neg_of_neg hx hy
    | exact int_mul_neg_of_pos_of_neg hx hy
    | exact int_mul_neg_of_neg_of_pos hx hy
    | exact Int.mul_nonneg (by omega) (by omega)
    | exact int_mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
    | exact int_mul_nonpos_of_nonneg_of_nonpos (by omega) (by omega)
    | exact int_mul_nonpos_of_nonpos_of_nonneg (by omega) (by omega)

/-- Soundness of `Sign6.add` with respect to integer addition. -/
theorem add_sound (a b : Sign6) (x y : Int) (hx : toSet a x) (hy : toSet b y) :
    toSet (add a b) (x + y) := by
  cases a <;> cases b <;> simp only [add, toSet] at hx hy ⊢
  all_goals first | trivial | omega

/-- Embedding of the four-element `Polarity` rig into `Sign6` preserves `mul`. -/
theorem fromPolarity_mul (a b : Polarity) :
    fromPolarity (Polarity.mul a b) = mul (fromPolarity a) (fromPolarity b) := by
  cases a <;> cases b <;> rfl

/-- Embedding of the four-element `Polarity` rig into `Sign6` preserves `add`. -/
theorem fromPolarity_add (a b : Polarity) :
    fromPolarity (Polarity.add a b) = add (fromPolarity a) (fromPolarity b) := by
  cases a <;> cases b <;> rfl

/-- Embedding of the four-element `Polarity` rig into `Sign6` preserves the subset order. -/
theorem fromPolarity_le (a b : Polarity) :
    Polarity.subset a b = le (fromPolarity a) (fromPolarity b) := by
  cases a <;> cases b <;> rfl

/-! ## Lax functoriality of path polarity -/

/-- The polarity of a path of `Sign6` edge labels, as their product in order. -/
def pathSign : List Sign6 → Sign6
  | [] => one
  | s :: ss => mul s (pathSign ss)

@[simp] theorem pathSign_nil : pathSign [] = one := rfl

@[simp] theorem pathSign_cons (s : Sign6) (ss : List Sign6) :
    pathSign (s :: ss) = mul s (pathSign ss) := rfl

/-- Path composition multiplies path polarities. -/
theorem pathSign_append (p q : List Sign6) :
    pathSign (p ++ q) = mul (pathSign p) (pathSign q) := by
  induction p with
  | nil => simp [one_mul]
  | cons s ss ih => simp [ih, mul_assoc]

/-- Lax functoriality inequality for single-path polarity composition. -/
theorem pathSign_append_le (p q : List Sign6) :
    le (pathSign (p ++ q)) (mul (pathSign p) (pathSign q)) = true := by
  rw [pathSign_append]
  exact le_refl _

/-- Loop polarity is invariant under cyclic rotation of the path. -/
theorem pathSign_rotate (p q : List Sign6) :
    pathSign (p ++ q) = pathSign (q ++ p) := by
  rw [pathSign_append, pathSign_append, mul_comm]

/-- Definite signs `{zero, pos, neg}` are closed under `mul`. -/
theorem isDefinite_mul (a b : Sign6) (ha : isDefinite a = true) (hb : isDefinite b = true) :
    isDefinite (mul a b) = true := by
  revert ha hb
  cases a <;> cases b <;> decide

/-- A path of definite signs has a definite path polarity, and concatenating two definite
paths satisfies strict equality `pathSign (p ++ q) = mul (pathSign p) (pathSign q)`. -/
theorem isDefinite_pathSign :
    ∀ (p : List Sign6), (∀ s ∈ p, isDefinite s = true) → isDefinite (pathSign p) = true
  | [], _ => rfl
  | s :: ss, h => by
      have hs : isDefinite s = true := h s (List.mem_cons_self ..)
      have hss : isDefinite (pathSign ss) = true :=
        isDefinite_pathSign ss fun t ht => h t (List.mem_cons_of_mem _ ht)
      exact isDefinite_mul s (pathSign ss) hs hss

theorem pathSign_definite_eq (p q : List Sign6)
    (hp : ∀ s ∈ p, isDefinite s = true) (hq : ∀ s ∈ q, isDefinite s = true) :
    pathSign (p ++ q) = mul (pathSign p) (pathSign q) ∧
      isDefinite (pathSign (p ++ q)) = true := by
  refine ⟨pathSign_append p q, ?_⟩
  rw [pathSign_append]
  exact isDefinite_mul _ _ (isDefinite_pathSign p hp) (isDefinite_pathSign q hq)

/-- Pointwise order on equal-length sign paths. -/
inductive PathLe : List Sign6 → List Sign6 → Prop where
  | nil : PathLe [] []
  | cons {a b : Sign6} {as bs : List Sign6} :
      le a b = true → PathLe as bs → PathLe (a :: as) (b :: bs)

/-- Path polarity is monotone in each edge label under `Sign6.le`. -/
theorem pathSign_mono :
    ∀ {p q : List Sign6}, PathLe p q → le (pathSign p) (pathSign q) = true
  | [], [], PathLe.nil => le_refl one
  | a :: as, b :: bs, PathLe.cons hab hrest =>
      mul_mono a b (pathSign as) (pathSign bs) hab (pathSign_mono hrest)

/-! ### Lax functoriality under `join`-aggregation of correlated path families -/

/-- Least upper bound of a non-empty list of signs, given as head and tail. -/
def joinAll (x : Sign6) : List Sign6 → Sign6
  | [] => x
  | y :: ys => join x (joinAll y ys)

theorem le_joinAll_head (x : Sign6) (xs : List Sign6) : le x (joinAll x xs) = true := by
  cases xs with
  | nil => exact le_refl x
  | cons y ys => exact le_join_left x (joinAll y ys)

theorem le_joinAll_of_mem :
    ∀ (x : Sign6) (xs : List Sign6) (z : Sign6),
      (z = x ∨ z ∈ xs) → le z (joinAll x xs) = true
  | x, [], z, h => by
      rcases h with rfl | hmem
      · exact le_refl z
      · simp at hmem
  | x, y :: ys, z, h => by
      rcases h with rfl | hmem
      · exact le_join_left z (joinAll y ys)
      · rcases List.mem_cons.mp hmem with rfl | htail
        · exact le_trans z (joinAll z ys) (join x (joinAll z ys))
            (le_joinAll_head z ys) (le_join_right x (joinAll z ys))
        · exact le_trans z (joinAll y ys) (join x (joinAll y ys))
            (le_joinAll_of_mem y ys z (Or.inr htail)) (le_join_right x (joinAll y ys))

theorem joinAll_le :
    ∀ (x : Sign6) (xs : List Sign6) (u : Sign6),
      le x u = true → (∀ y ∈ xs, le y u = true) → le (joinAll x xs) u = true
  | x, [], _, hx, _ => hx
  | x, y :: ys, u, hx, hxs => by
      have hy : le y u = true := hxs y (List.mem_cons_self ..)
      have hys : le (joinAll y ys) u = true :=
        joinAll_le y ys u hy fun z hz => hxs z (List.mem_cons_of_mem _ hz)
      exact join_le x (joinAll y ys) u hx hys

theorem joinAll_const :
    ∀ (c : Sign6) (xs : List Sign6), (∀ y ∈ xs, y = c) → joinAll c xs = c
  | _, [], _ => rfl
  | c, y :: ys, h => by
      have hy : y = c := h y (List.mem_cons_self ..)
      have hys : joinAll c ys = c :=
        joinAll_const c ys fun z hz => h z (List.mem_cons_of_mem _ hz)
      simp [joinAll, hy, hys, join_idem]

/-- Aggregate sign of a non-empty family of path realisations via `join`. -/
def aggPathSign (p0 : List Sign6) (ps : List (List Sign6)) : Sign6 :=
  joinAll (pathSign p0) (ps.map pathSign)

/-- **Lax functoriality of join-aggregated path composition.**
Given any non-empty correlated family of paired paths `(pᵢ, qᵢ)`, the aggregated sign of
the concatenated paths `pᵢ ++ qᵢ` lies below the product of the separately aggregated
path signs. -/
theorem aggPathSign_append_le (pq0 : List Sign6 × List Sign6)
    (pqs : List (List Sign6 × List Sign6)) :
    le (aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2))
       (mul (aggPathSign pq0.1 (pqs.map Prod.fst))
            (aggPathSign pq0.2 (pqs.map Prod.snd))) = true := by
  unfold aggPathSign
  apply joinAll_le
  · rw [pathSign_append]
    exact mul_mono _ _ _ _ (le_joinAll_head _ _) (le_joinAll_head _ _)
  · intro s hs
    simp only [List.mem_map] at hs
    rcases hs with ⟨_, ⟨pq, hpq, rfl⟩, rfl⟩
    rw [pathSign_append]
    have h1 : pathSign pq.1 ∈ (pqs.map Prod.fst).map pathSign := by
      simp only [List.mem_map]
      exact ⟨pq.1, ⟨pq, hpq, rfl⟩, rfl⟩
    have h2 : pathSign pq.2 ∈ (pqs.map Prod.snd).map pathSign := by
      simp only [List.mem_map]
      exact ⟨pq.2, ⟨pq, hpq, rfl⟩, rfl⟩
    exact mul_mono _ _ _ _
      (le_joinAll_of_mem _ _ _ (Or.inr h1))
      (le_joinAll_of_mem _ _ _ (Or.inr h2))

/-- Strict equality holds for aggregated paths whenever every realisation carries the same
definite path sign for each segment. -/
theorem aggPathSign_definite_eq (pq0 : List Sign6 × List Sign6)
    (pqs : List (List Sign6 × List Sign6))
    (hp : ∀ pq ∈ pqs, pathSign pq.1 = pathSign pq0.1)
    (hq : ∀ pq ∈ pqs, pathSign pq.2 = pathSign pq0.2) :
    aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2) =
      mul (aggPathSign pq0.1 (pqs.map Prod.fst))
          (aggPathSign pq0.2 (pqs.map Prod.snd)) := by
  unfold aggPathSign
  have h1 : joinAll (pathSign pq0.1) ((pqs.map Prod.fst).map pathSign) = pathSign pq0.1 := by
    apply joinAll_const
    intro y hy
    simp only [List.mem_map] at hy
    rcases hy with ⟨_, ⟨pq, hpq, rfl⟩, rfl⟩
    exact hp pq hpq
  have h2 : joinAll (pathSign pq0.2) ((pqs.map Prod.snd).map pathSign) = pathSign pq0.2 := by
    apply joinAll_const
    intro y hy
    simp only [List.mem_map] at hy
    rcases hy with ⟨_, ⟨pq, hpq, rfl⟩, rfl⟩
    exact hq pq hpq
  have h12 :
      joinAll (pathSign (pq0.1 ++ pq0.2)) ((pqs.map fun pq => pq.1 ++ pq.2).map pathSign) =
        pathSign (pq0.1 ++ pq0.2) := by
    apply joinAll_const
    intro y hy
    simp only [List.mem_map] at hy
    rcases hy with ⟨_, ⟨pq, hpq, rfl⟩, rfl⟩
    rw [pathSign_append, pathSign_append, hp pq hpq, hq pq hpq]
  rw [h1, h2, h12, pathSign_append]

/-- **Strict laxness witness (weak signs):** composing two correlated families whose
marginal signs are both `nonneg` (`join zero pos = nonneg`) can collapse to `zero`,
giving strict inequality `zero ⊏ nonneg = mul nonneg nonneg`. -/
theorem lax_strict_witness_weak :
    let pq0 : List Sign6 × List Sign6 := ([zero], [pos])
    let pqs : List (List Sign6 × List Sign6) := [([pos], [zero])]
    let lhs := aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2)
    let rhs := mul (aggPathSign pq0.1 (pqs.map Prod.fst))
                   (aggPathSign pq0.2 (pqs.map Prod.snd))
    lhs = zero ∧ rhs = nonneg ∧ le lhs rhs = true ∧ lhs ≠ rhs := by
  decide

/-- **Strict laxness witness (ambiguous signs):** composing two correlated families whose
marginal signs are both `ambig` (`join pos neg = ambig`) can yield `pos`,
giving strict inequality `pos ⊏ ambig = mul ambig ambig`. -/
theorem lax_strict_witness_ambig :
    let pq0 : List Sign6 × List Sign6 := ([pos], [pos])
    let pqs : List (List Sign6 × List Sign6) := [([neg], [neg])]
    let lhs := aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2)
    let rhs := mul (aggPathSign pq0.1 (pqs.map Prod.fst))
                   (aggPathSign pq0.2 (pqs.map Prod.snd))
    lhs = pos ∧ rhs = ambig ∧ le lhs rhs = true ∧ lhs ≠ rhs := by
  decide

/-! ### Lax functoriality for monotone maps on finite ordered state spaces -/

/-- Weak sign of a map `f : Fin n → Fin n` on an `n`-state ordered variable:
`zero` if constant, `nonneg` if weakly increasing (and non-constant), `nonpos` if weakly
decreasing (and non-constant), and `ambig` otherwise. -/
def weakMapSign {n : Nat} (f : Fin n → Fin n) : Sign6 :=
  if ∀ x y : Fin n, f x = f y then
    zero
  else if ∀ x y : Fin n, x ≤ y → f x ≤ f y then
    nonneg
  else if ∀ x y : Fin n, x ≤ y → f y ≤ f x then
    nonpos
  else
    ambig

private theorem weakMapSign_eq_zero_of_const {n : Nat} {f : Fin n → Fin n}
    (hc : ∀ x y : Fin n, f x = f y) : weakMapSign f = zero := by
  unfold weakMapSign
  rw [if_pos hc]

private theorem weakMapSign_le_nonneg_of_inc {n : Nat} {f : Fin n → Fin n}
    (hi : ∀ x y : Fin n, x ≤ y → f x ≤ f y) : le (weakMapSign f) nonneg = true := by
  unfold weakMapSign
  split
  · rfl
  · simp [le]

private theorem weakMapSign_le_nonpos_of_dec {n : Nat} {f : Fin n → Fin n}
    (hd : ∀ x y : Fin n, x ≤ y → f y ≤ f x) : le (weakMapSign f) nonpos = true := by
  unfold weakMapSign
  split
  · rfl
  · rename_i hnc
    split
    · rename_i hi
      exfalso
      apply hnc
      intro x y
      rcases Nat.le_total x.val y.val with hxy | hyx
      · exact Fin.le_antisymm (hi x y hxy) (hd x y hxy)
      · exact Fin.le_antisymm (hd y x hyx) (hi y x hyx)
    · simp [le]

/-- **Lax functoriality of weak sign reading for finite-state maps:**
for any `n` and any maps `f, g : Fin n → Fin n`,
`weakMapSign (g ∘ f) ⊑ mul (weakMapSign g) (weakMapSign f)`. -/
theorem weakMapSign_comp_le {n : Nat} (f g : Fin n → Fin n) :
    le (weakMapSign (g ∘ f)) (mul (weakMapSign g) (weakMapSign f)) = true := by
  by_cases hgc : ∀ x y : Fin n, g x = g y
  · rw [weakMapSign_eq_zero_of_const hgc,
        weakMapSign_eq_zero_of_const (f := g ∘ f) (fun x y => hgc (f x) (f y)), zero_mul]
    exact le_refl zero
  · by_cases hfc : ∀ x y : Fin n, f x = f y
    · rw [weakMapSign_eq_zero_of_const hfc,
          weakMapSign_eq_zero_of_const (f := g ∘ f) (fun x y => congrArg g (hfc x y)), mul_zero]
      exact le_refl zero
    · by_cases hgi : ∀ x y : Fin n, x ≤ y → g x ≤ g y
      · have hg : weakMapSign g = nonneg := by
          unfold weakMapSign; rw [if_neg hgc, if_pos hgi]
        by_cases hfi : ∀ x y : Fin n, x ≤ y → f x ≤ f y
        · have hf : weakMapSign f = nonneg := by
            unfold weakMapSign; rw [if_neg hfc, if_pos hfi]
          rw [hg, hf]
          exact weakMapSign_le_nonneg_of_inc fun x y hxy => hgi (f x) (f y) (hfi x y hxy)
        · by_cases hfd : ∀ x y : Fin n, x ≤ y → f y ≤ f x
          · have hf : weakMapSign f = nonpos := by
              unfold weakMapSign; rw [if_neg hfc, if_neg hfi, if_pos hfd]
            rw [hg, hf]
            exact weakMapSign_le_nonpos_of_dec fun x y hxy => hgi (f y) (f x) (hfd x y hxy)
          · have hf : weakMapSign f = ambig := by
              unfold weakMapSign; rw [if_neg hfc, if_neg hfi, if_neg hfd]
            rw [hg, hf]; exact le_top _
      · by_cases hgd : ∀ x y : Fin n, x ≤ y → g y ≤ g x
        · have hg : weakMapSign g = nonpos := by
            unfold weakMapSign; rw [if_neg hgc, if_neg hgi, if_pos hgd]
          by_cases hfi : ∀ x y : Fin n, x ≤ y → f x ≤ f y
          · have hf : weakMapSign f = nonneg := by
              unfold weakMapSign; rw [if_neg hfc, if_pos hfi]
            rw [hg, hf]
            exact weakMapSign_le_nonpos_of_dec fun x y hxy => hgd (f x) (f y) (hfi x y hxy)
          · by_cases hfd : ∀ x y : Fin n, x ≤ y → f y ≤ f x
            · have hf : weakMapSign f = nonpos := by
                unfold weakMapSign; rw [if_neg hfc, if_neg hfi, if_pos hfd]
              rw [hg, hf]
              exact weakMapSign_le_nonneg_of_inc fun x y hxy => hgd (f y) (f x) (hfd x y hxy)
            · have hf : weakMapSign f = ambig := by
                unfold weakMapSign; rw [if_neg hfc, if_neg hfi, if_neg hfd]
              rw [hg, hf]; exact le_top _
        · have hg : weakMapSign g = ambig := by
            unfold weakMapSign; rw [if_neg hgc, if_neg hgi, if_neg hgd]
          have hfnz : weakMapSign f ≠ zero := by
            unfold weakMapSign
            rw [if_neg hfc]
            split
            · decide
            · split <;> decide
          rw [hg]
          cases hwf : weakMapSign f
          · exact absurd hwf hfnz
          all_goals exact le_top _

/-- Compose a path of state-space maps from left to right. -/
def composeMaps {n : Nat} : List (Fin n → Fin n) → (Fin n → Fin n)
  | [] => id
  | f :: fs => composeMaps fs ∘ f

theorem composeMaps_append {n : Nat} (fs gs : List (Fin n → Fin n)) :
    composeMaps (fs ++ gs) = composeMaps gs ∘ composeMaps fs := by
  induction fs with
  | nil => rfl
  | cons f fs ih =>
      funext x
      simp [composeMaps, ih]

/-- Weak sign of a composed path of finite-state maps. -/
def pathMapSign {n : Nat} (fs : List (Fin n → Fin n)) : Sign6 :=
  weakMapSign (composeMaps fs)

/-- **Path-level lax functoriality:** composing two paths of finite-state maps satisfies
`pathMapSign (fs ++ gs) ⊑ mul (pathMapSign fs) (pathMapSign gs)`. -/
theorem pathMapSign_append_le {n : Nat} (fs gs : List (Fin n → Fin n)) :
    le (pathMapSign (fs ++ gs)) (mul (pathMapSign fs) (pathMapSign gs)) = true := by
  unfold pathMapSign
  rw [composeMaps_append, mul_comm]
  exact weakMapSign_comp_le (composeMaps fs) (composeMaps gs)

/-- **Three-state strict laxness witness:** two non-constant weakly increasing maps on
`Fin 3` whose non-constant regions do not overlap compose to a constant (`zero`) map,
strictly below `mul nonneg nonneg = nonneg`. -/
theorem weakMapSign_strict_witness :
    let f : Fin 3 → Fin 3 := fun x => if x.val = 0 then ⟨0, by decide⟩ else ⟨1, by decide⟩
    let g : Fin 3 → Fin 3 := fun x => if x.val = 2 then ⟨2, by decide⟩ else ⟨0, by decide⟩
    weakMapSign f = nonneg ∧
      weakMapSign g = nonneg ∧
      weakMapSign (g ∘ f) = zero ∧
      le (weakMapSign (g ∘ f)) (mul (weakMapSign g) (weakMapSign f)) = true ∧
      weakMapSign (g ∘ f) ≠ mul (weakMapSign g) (weakMapSign f) := by
  decide

/-- Strict sign reading on 2-state maps `Fin 2 → Fin 2`: every non-constant map is
strictly increasing (`pos`) or strictly decreasing (`neg`). -/
def strictMapSign2 (f : Fin 2 → Fin 2) : Sign6 :=
  if f 0 = f 1 then
    zero
  else if f 0 ≤ f 1 then
    pos
  else
    neg

private theorem strictMapSign2_aux (f0 f1 g0 g1 : Fin 2) :
    let evalG (x : Fin 2) : Fin 2 := if x = 0 then g0 else g1
    let signOf (a b : Fin 2) : Sign6 := if a = b then zero else if a ≤ b then pos else neg
    signOf (evalG f0) (evalG f1) = mul (signOf g0 g1) (signOf f0 f1) := by
  decide +revert

private theorem fin2_eval (g : Fin 2 → Fin 2) (x : Fin 2) :
    g x = if x = 0 then g 0 else g 1 := by
  rcases x with ⟨v, hv⟩
  match v, hv with
  | 0, _ => rfl
  | 1, _ => rfl

/-- On 2-state maps, strict sign reading is **strictly functorial** (equality, not just
lax inequality), matching `test/test_polarity.jl`. -/
theorem strictMapSign2_comp_eq (f g : Fin 2 → Fin 2) :
    strictMapSign2 (g ∘ f) = mul (strictMapSign2 g) (strictMapSign2 f) := by
  unfold strictMapSign2
  simp only [Function.comp, fin2_eval g (f 0), fin2_eval g (f 1)]
  exact strictMapSign2_aux (f 0) (f 1) (g 0) (g 1)

end Sign6

end CausalLoopDiagrams
