import CausalLoopDiagramsProofs.Rig

/-!
# SA-PASS shadow module: The four-element Polarity commutative idempotent rig

Claim `cld.polarity-rig`, from `Rig.lean`. Decomposes the commutative idempotent rig
structure on `Polarity` into four atomic shadows:
1. Multiplicative commutative monoid with absorbing `noEffect`.
2. Additive commutative idempotent monoid with cancellation of `positive` and `negative`
   into `indeterminate`.
3. Left and right distributivity of path composition over parallel addition.
4. Involution and multiplicative compatibility of sign negation.
-/

set_option autoImplicit false

namespace CausalLoopDiagramsProofs.Shadows.PolarityRig

open CausalLoopDiagrams
open CausalLoopDiagrams.Polarity

abbrev Candidate : Prop :=
  (∀ a b c : Polarity,
    mul a b = mul b a ∧
    mul (mul a b) c = mul a (mul b c) ∧
    mul one a = a ∧
    mul a one = a ∧
    mul zero a = zero ∧
    mul a zero = zero) ∧
  (∀ a b c : Polarity,
    add a b = add b a ∧
    add (add a b) c = add a (add b c) ∧
    add zero a = a ∧
    add a zero = a ∧
    add a a = a) ∧
  (add positive negative = indeterminate) ∧
  (∀ a b c : Polarity,
    mul a (add b c) = add (mul a b) (mul a c) ∧
    mul (add a b) c = add (mul a c) (mul b c)) ∧
  (∀ a b : Polarity,
    neg (neg a) = a ∧
    neg (mul a b) = mul (neg a) b)

/-- Multiplicative commutative monoid with unit `positive` and absorbing `noEffect`. -/
abbrev Shadow1 : Prop :=
  ∀ a b c : Polarity,
    mul a b = mul b a ∧
    mul (mul a b) c = mul a (mul b c) ∧
    mul positive a = a ∧
    mul a positive = a ∧
    mul noEffect a = noEffect ∧
    mul a noEffect = noEffect

/-- Additive commutative idempotent monoid with unit `noEffect` and opposing signs combining to `indeterminate`. -/
abbrev Shadow2 : Prop :=
  (∀ a b c : Polarity,
    add a b = add b a ∧
    add (add a b) c = add a (add b c) ∧
    add noEffect a = a ∧
    add a noEffect = a ∧
    add a a = a) ∧
  add positive negative = indeterminate

/-- Left and right distributivity of composition over parallel combination. -/
abbrev Shadow3 : Prop :=
  ∀ a b c : Polarity,
    mul a (add b c) = add (mul a b) (mul a c) ∧
    mul (add a b) c = add (mul a c) (mul b c)

/-- Negation (multiplying by `negative`) is an involution compatible with `mul`. -/
abbrev Shadow4 : Prop :=
  ∀ a b : Polarity,
    mul (mul a negative) negative = a ∧
    mul (mul a b) negative = mul (mul a negative) b

theorem forward1 : Candidate → Shadow1 := fun hc => hc.1
theorem forward2 : Candidate → Shadow2 := fun hc => ⟨hc.2.1, hc.2.2.1⟩
theorem forward3 : Candidate → Shadow3 := fun hc => hc.2.2.2.1
theorem forward4 : Candidate → Shadow4 := fun hc => hc.2.2.2.2

theorem backward : Shadow1 → Shadow2 → Shadow3 → Shadow4 → Candidate := by
  intro s1 s2 s3 s4
  exact ⟨s1, s2.1, s2.2, s3, s4⟩

/-- SA-PASS anchor: `Rig.lean` proves `Candidate`. -/
theorem anchor : Candidate := by
  refine ⟨?_, ?_, positive_add_negative, ?_, ?_⟩
  · intro a b c
    exact ⟨mul_comm a b, mul_assoc a b c, one_mul a, mul_one a, zero_mul a, mul_zero a⟩
  · intro a b c
    exact ⟨add_comm a b, add_assoc a b c, zero_add a, add_zero a, add_idem a⟩
  · intro a b c
    exact ⟨left_distrib a b c, right_distrib a b c⟩
  · intro a b
    exact ⟨neg_neg a, neg_mul a b⟩

end CausalLoopDiagramsProofs.Shadows.PolarityRig
