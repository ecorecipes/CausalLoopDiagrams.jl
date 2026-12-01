import CausalLoopDiagramsProofs.SignPoset6

/-!
# SA-PASS shadow module: Sign6 commutative idempotent rig, integer soundness, and Polarity embedding

Claim `cld.sign6-rig-soundness`, from `SignPoset6.lean`. Decomposes the algebraic and
semantic properties of `Sign6` into four atomic shadows:
1. Commutative idempotent rig laws with involution negation.
2. Order monotonicity of `mul` and `add` and distributivity of `mul` over `join`.
3. Integer-arithmetic soundness of `mul` and `add` under `toSet`.
4. Order-preserving rig homomorphism `fromPolarity : Polarity → Sign6`.
-/

set_option autoImplicit false

namespace CausalLoopDiagramsProofs.Shadows.SignPoset6RigAndSoundness

open CausalLoopDiagrams
open CausalLoopDiagrams.Sign6

abbrev Candidate : Prop :=
  (∀ a b c : Sign6,
    mul a b = mul b a ∧
    mul (mul a b) c = mul a (mul b c) ∧
    mul one a = a ∧ mul a one = a ∧
    mul zero a = zero ∧ mul a zero = zero ∧
    add a b = add b a ∧
    add (add a b) c = add a (add b c) ∧
    add zero a = a ∧ add a zero = a ∧ add a a = a ∧
    mul a (add b c) = add (mul a b) (mul a c) ∧
    mul (add a b) c = add (mul a c) (mul b c) ∧
    negSign (negSign a) = a ∧
    negSign (mul a b) = mul (negSign a) b) ∧
  ((∀ a a' b b' : Sign6, le a a' = true → le b b' = true →
      le (mul a b) (mul a' b') = true ∧ le (add a b) (add a' b') = true) ∧
   (∀ a b c : Sign6, mul a (join b c) = join (mul a b) (mul a c))) ∧
  (∀ a b : Sign6, ∀ x y : Int, toSet a x → toSet b y →
    toSet (mul a b) (x * y) ∧ toSet (add a b) (x + y)) ∧
  (∀ a b : Polarity,
    fromPolarity (Polarity.mul a b) = mul (fromPolarity a) (fromPolarity b) ∧
    fromPolarity (Polarity.add a b) = add (fromPolarity a) (fromPolarity b) ∧
    Polarity.subset a b = le (fromPolarity a) (fromPolarity b))

/-- Commutative idempotent rig axioms on `Sign6` with unit `pos`, zero `zero`, and involution `negSign`. -/
abbrev Shadow1 : Prop :=
  ∀ a b c : Sign6,
    mul a b = mul b a ∧
    mul (mul a b) c = mul a (mul b c) ∧
    mul pos a = a ∧ mul a pos = a ∧
    mul zero a = zero ∧ mul a zero = zero ∧
    add a b = add b a ∧
    add (add a b) c = add a (add b c) ∧
    add zero a = a ∧ add a zero = a ∧ add a a = a ∧
    mul a (add b c) = add (mul a b) (mul a c) ∧
    mul (add a b) c = add (mul a c) (mul b c) ∧
    mul (mul a neg) neg = a ∧
    mul (mul a b) neg = mul (mul a neg) b

/-- Monotonicity of `mul` and `add` in `le`, plus distributivity of `mul` over `join`. -/
abbrev Shadow2 : Prop :=
  (∀ a a' b b' : Sign6, le a a' = true → le b b' = true →
    le (mul a b) (mul a' b') = true ∧ le (add a b) (add a' b') = true) ∧
  (∀ a b c : Sign6, mul a (join b c) = join (mul a b) (mul a c))

/-- Soundness of abstract multiplication and addition with respect to `Int`. -/
abbrev Shadow3 : Prop :=
  ∀ a b : Sign6, ∀ x y : Int, toSet a x → toSet b y →
    toSet (mul a b) (x * y) ∧ toSet (add a b) (x + y)

/-- Canonical embedding `fromPolarity` preserves `mul`, `add`, and the subset order. -/
abbrev Shadow4 : Prop :=
  ∀ a b : Polarity,
    fromPolarity (Polarity.mul a b) = mul (fromPolarity a) (fromPolarity b) ∧
    fromPolarity (Polarity.add a b) = add (fromPolarity a) (fromPolarity b) ∧
    Polarity.subset a b = le (fromPolarity a) (fromPolarity b)

theorem forward1 : Candidate → Shadow1 := fun hc => hc.1
theorem forward2 : Candidate → Shadow2 := fun hc => hc.2.1
theorem forward3 : Candidate → Shadow3 := fun hc => hc.2.2.1
theorem forward4 : Candidate → Shadow4 := fun hc => hc.2.2.2

theorem backward : Shadow1 → Shadow2 → Shadow3 → Shadow4 → Candidate := by
  intro s1 s2 s3 s4
  exact ⟨s1, s2, s3, s4⟩

/-- SA-PASS anchor: `SignPoset6.lean` proves `Candidate`. -/
theorem anchor : Candidate := by
  refine ⟨?_, ⟨?_, mul_join_distrib⟩, ?_, ?_⟩
  · intro a b c
    exact ⟨mul_comm a b, mul_assoc a b c, one_mul a, mul_one a, zero_mul a, mul_zero a,
      add_comm a b, add_assoc a b c, zero_add a, add_zero a, add_idem a,
      left_distrib a b c, right_distrib a b c, negSign_negSign a, negSign_mul a b⟩
  · intro a a' b b' ha hb
    exact ⟨mul_mono a a' b b' ha hb, add_mono a a' b b' ha hb⟩
  · intro a b x y hx hy
    exact ⟨mul_sound a b x y hx hy, add_sound a b x y hx hy⟩
  · intro a b
    exact ⟨fromPolarity_mul a b, fromPolarity_add a b, fromPolarity_le a b⟩

end CausalLoopDiagramsProofs.Shadows.SignPoset6RigAndSoundness
