import CausalLoopDiagramsProofs.Loops

/-!
# SA-PASS shadow module: Path polarity functoriality and loop rotation invariance

Claim `cld.path-loop-polarity`, from `Loops.lean`. Decomposes path and loop labelling into:
1. Functoriality under path concatenation (`pathPolarity_append`).
2. Cyclic rotation invariance of loops (`pathPolarity_rotate`).
3. Absorbing `noEffect` links and purely reinforcing (`positive`) paths.
-/

set_option autoImplicit false

namespace CausalLoopDiagramsProofs.Shadows.PathAndLoopPolarity

open CausalLoopDiagrams
open CausalLoopDiagrams.Polarity

abbrev Candidate : Prop :=
  (∀ xs ys : List Polarity, pathPolarity (xs ++ ys) = mul (pathPolarity xs) (pathPolarity ys)) ∧
  (∀ xs ys : List Polarity, pathPolarity (xs ++ ys) = pathPolarity (ys ++ xs)) ∧
  (∀ xs : List Polarity, zero ∈ xs → pathPolarity xs = zero) ∧
  (∀ xs : List Polarity, (∀ p ∈ xs, p = one) → pathPolarity xs = one)

/-- Concatenation of paths multiplies their polarities. -/
abbrev Shadow1 : Prop :=
  ∀ xs ys : List Polarity, pathPolarity (xs ++ ys) = mul (pathPolarity xs) (pathPolarity ys)

/-- Cutting a loop at any link leaves its polarity invariant. -/
abbrev Shadow2 : Prop :=
  ∀ xs ys : List Polarity, pathPolarity (xs ++ ys) = pathPolarity (ys ++ xs)

/-- A `noEffect` edge annihilates the path polarity, while all-`positive` edges yield `positive`. -/
abbrev Shadow3 : Prop :=
  (∀ xs : List Polarity, noEffect ∈ xs → pathPolarity xs = noEffect) ∧
  (∀ xs : List Polarity, (∀ p ∈ xs, p = positive) → pathPolarity xs = positive)

theorem forward1 : Candidate → Shadow1 := fun hc => hc.1
theorem forward2 : Candidate → Shadow2 := fun hc => hc.2.1
theorem forward3 : Candidate → Shadow3 := fun hc => ⟨hc.2.2.1, hc.2.2.2⟩

theorem backward : Shadow1 → Shadow2 → Shadow3 → Candidate := by
  intro s1 s2 s3
  exact ⟨s1, s2, s3.1, s3.2⟩

/-- SA-PASS anchor: `Loops.lean` proves `Candidate`. -/
theorem anchor : Candidate :=
  ⟨pathPolarity_append, pathPolarity_rotate,
    pathPolarity_eq_zero_of_mem_zero, pathPolarity_eq_one_of_all_one⟩

end CausalLoopDiagramsProofs.Shadows.PathAndLoopPolarity
