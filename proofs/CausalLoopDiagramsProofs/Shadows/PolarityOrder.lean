import CausalLoopDiagramsProofs.Order

/-!
# SA-PASS shadow module: The subset partial order on Polarity and rig monotonicity

Claim `cld.polarity-order`, from `Order.lean`. Separates:
1. Partial order axioms with greatest element `indeterminate`.
2. Non-totality (`positive` and `negative` are incomparable).
3. Monotonicity of both `mul` and `add` with respect to `subset`.
-/

set_option autoImplicit false

namespace CausalLoopDiagramsProofs.Shadows.PolarityOrder

open CausalLoopDiagrams
open CausalLoopDiagrams.Polarity

abbrev Candidate : Prop :=
  (∀ a : Polarity, subset a a = true ∧ subset a indeterminate = true) ∧
  (∀ a b c : Polarity, subset a b = true → subset b c = true → subset a c = true) ∧
  (∀ a b : Polarity, subset a b = true → subset b a = true → a = b) ∧
  (subset positive negative = false ∧ subset negative positive = false) ∧
  (∀ a a' b b' : Polarity, subset a a' = true → subset b b' = true →
    subset (mul a b) (mul a' b') = true ∧ subset (add a b) (add a' b') = true)

/-- `subset` is a partial order on `Polarity` with top element `indeterminate`. -/
abbrev Shadow1 : Prop :=
  (∀ a : Polarity, subset a a = true ∧ subset a indeterminate = true) ∧
  (∀ a b c : Polarity, subset a b = true → subset b c = true → subset a c = true) ∧
  (∀ a b : Polarity, subset a b = true → subset b a = true → a = b)

/-- `positive` and `negative` are incomparable under `subset`. -/
abbrev Shadow2 : Prop :=
  subset positive negative = false ∧ subset negative positive = false

/-- Both `mul` and `add` are monotone in each argument under `subset`. -/
abbrev Shadow3 : Prop :=
  ∀ a a' b b' : Polarity, subset a a' = true → subset b b' = true →
    subset (mul a b) (mul a' b') = true ∧ subset (add a b) (add a' b') = true

theorem forward1 : Candidate → Shadow1 := fun hc => ⟨hc.1, hc.2.1, hc.2.2.1⟩
theorem forward2 : Candidate → Shadow2 := fun hc => hc.2.2.2.1
theorem forward3 : Candidate → Shadow3 := fun hc => hc.2.2.2.2

theorem backward : Shadow1 → Shadow2 → Shadow3 → Candidate := by
  intro s1 s2 s3
  exact ⟨s1.1, s1.2.1, s1.2.2, s2, s3⟩

/-- SA-PASS anchor: `Order.lean` proves `Candidate`. -/
theorem anchor : Candidate := by
  refine ⟨fun a => ⟨subset_refl a, subset_top a⟩, subset_trans, subset_antisymm,
    positive_negative_incomparable, ?_⟩
  intro a a' b b' ha hb
  exact ⟨mul_subset_mul a a' b b' ha hb, add_subset_add a a' b b' ha hb⟩

end CausalLoopDiagramsProofs.Shadows.PolarityOrder
