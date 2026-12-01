import CausalLoopDiagramsProofs.SignPoset6

/-!
# SA-PASS shadow module: Sign6 partial order, concretisation, join-semilattice, and closure

Claim `cld.sign6-order-join`, from `SignPoset6.lean`. Decomposes the order-theoretic
structure of `Sign6` into four atomic shadows:
1. Partial order axioms with greatest element `ambig`.
2. Order isomorphism with subset inclusion in both `Fin 3 → Bool` and `Int → Prop`.
3. Join-semilattice universal property and concretisation soundness.
4. Closure operator axioms for `weaken` (`a ↦ join a zero`).
-/

set_option autoImplicit false

namespace CausalLoopDiagramsProofs.Shadows.SignPoset6OrderAndJoin

open CausalLoopDiagrams
open CausalLoopDiagrams.Sign6

abbrev Candidate : Prop :=
  ((∀ a : Sign6, le a a = true ∧ le a ambig = true) ∧
   (∀ a b : Sign6, le a b = true → le b a = true → a = b) ∧
   (∀ a b c : Sign6, le a b = true → le b c = true → le a c = true)) ∧
  ((∀ a b : Sign6, le a b = true ↔ ∀ i : Fin 3, toSign3 a i = true → toSign3 b i = true) ∧
   (∀ a b : Sign6, le a b = true ↔ ∀ z : Int, toSet a z → toSet b z)) ∧
  ((∀ a b : Sign6, le a (join a b) = true ∧ le b (join a b) = true) ∧
   (∀ a b c : Sign6, le a c = true → le b c = true → le (join a b) c = true) ∧
   (∀ a b : Sign6, ∀ z : Int, (toSet a z ∨ toSet b z) → toSet (join a b) z)) ∧
  ((∀ a : Sign6, le a (weaken a) = true ∧ weaken (weaken a) = weaken a) ∧
   (∀ a b : Sign6, le a b = true → le (weaken a) (weaken b) = true))

/-- Partial order axioms on `(Sign6, le)` with top element `ambig`. -/
abbrev Shadow1 : Prop :=
  (∀ a : Sign6, le a a = true ∧ le a ambig = true) ∧
  (∀ a b : Sign6, le a b = true → le b a = true → a = b) ∧
  (∀ a b c : Sign6, le a b = true → le b c = true → le a c = true)

/-- Faithful concretisation: `le` matches inclusion both in `Fin 3` and in `Int`. -/
abbrev Shadow2 : Prop :=
  (∀ a b : Sign6, le a b = true ↔ ∀ i : Fin 3, toSign3 a i = true → toSign3 b i = true) ∧
  (∀ a b : Sign6, le a b = true ↔ ∀ z : Int, toSet a z → toSet b z)

/-- Least upper bound universal property of `join` and integer-set soundness. -/
abbrev Shadow3 : Prop :=
  (∀ a b : Sign6, le a (join a b) = true ∧ le b (join a b) = true) ∧
  (∀ a b c : Sign6, le a c = true → le b c = true → le (join a b) c = true) ∧
  (∀ a b : Sign6, ∀ z : Int, (toSet a z ∨ toSet b z) → toSet (join a b) z)

/-- `weaken a = join a zero` is an extensive, idempotent, monotone closure operator. -/
abbrev Shadow4 : Prop :=
  (∀ a : Sign6, le a (join a zero) = true ∧ join (join a zero) zero = join a zero) ∧
  (∀ a b : Sign6, le a b = true → le (join a zero) (join b zero) = true)

theorem forward1 : Candidate → Shadow1 := fun hc => hc.1
theorem forward2 : Candidate → Shadow2 := fun hc => hc.2.1
theorem forward3 : Candidate → Shadow3 := fun hc => hc.2.2.1
theorem forward4 : Candidate → Shadow4 := fun hc => hc.2.2.2

theorem backward : Shadow1 → Shadow2 → Shadow3 → Shadow4 → Candidate := by
  intro s1 s2 s3 s4
  exact ⟨s1, s2, s3, s4⟩

/-- SA-PASS anchor: `SignPoset6.lean` proves `Candidate`. -/
theorem anchor : Candidate := by
  refine ⟨⟨fun a => ⟨le_refl a, le_top a⟩, le_antisymm, le_trans⟩,
    ⟨le_iff_toSign3, le_iff_toSet⟩,
    ⟨fun a b => ⟨le_join_left a b, le_join_right a b⟩, join_le, join_sound⟩,
    ⟨fun a => ⟨weaken_ge a, weaken_idem a⟩, weaken_mono⟩⟩

end CausalLoopDiagramsProofs.Shadows.SignPoset6OrderAndJoin
