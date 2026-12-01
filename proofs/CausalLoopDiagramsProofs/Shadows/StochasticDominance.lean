import CausalLoopDiagramsProofs.Theory.Dominance

/-!
# SA-PASS shadow module: First-order stochastic dominance and expectation ordering

Claim `cld.stochastic-dominance`, from `Theory/Dominance.lean`. Separates:
1. Preorder axioms of `Dominates` and upper-tail splitting / subtraction identities.
2. Monotone expectation inequality via Abel summation by parts (`sum_mul_le_of_dominates`).
3. Antitone expectation inequality (`sum_mul_le_of_dominates_antitone`).
-/

set_option autoImplicit false

namespace CausalLoopDiagramsProofs.Shadows.StochasticDominance

open Finset
open CausalLoopDiagrams.Theory

abbrev Candidate : Prop :=
  ((∀ n p, Dominates n p p) ∧
   (∀ {n : ℕ} {p q r : ℕ → ℝ}, Dominates n p q → Dominates n q r → Dominates n p r) ∧
   (∀ (p : ℕ → ℝ) {n k : ℕ}, k ≤ n → (∑ i ∈ range k, p i) + tail n p k = ∑ i ∈ range n, p i) ∧
   (∀ (p q : ℕ → ℝ) (n k : ℕ), tail n (fun i => q i - p i) k = tail n q k - tail n p k)) ∧
  (∀ {n : ℕ} {p q f : ℕ → ℝ}, Monotone f →
    ∑ i ∈ range n, p i = ∑ i ∈ range n, q i → Dominates n p q →
    ∑ i ∈ range n, p i * f i ≤ ∑ i ∈ range n, q i * f i) ∧
  (∀ {n : ℕ} {p q f : ℕ → ℝ}, Antitone f →
    ∑ i ∈ range n, p i = ∑ i ∈ range n, q i → Dominates n p q →
    ∑ i ∈ range n, q i * f i ≤ ∑ i ∈ range n, p i * f i)

/-- Preorder laws for upper-tail dominance and additive tail identities. -/
abbrev Shadow1 : Prop :=
  (∀ (n : ℕ) (p : ℕ → ℝ), ∀ k, ∑ i ∈ Ico k n, p i ≤ ∑ i ∈ Ico k n, p i) ∧
  (∀ {n : ℕ} {p q r : ℕ → ℝ},
    (∀ k, tail n p k ≤ tail n q k) → (∀ k, tail n q k ≤ tail n r k) →
    ∀ k, tail n p k ≤ tail n r k) ∧
  (∀ (p : ℕ → ℝ) {n k : ℕ}, k ≤ n → (∑ i ∈ range k, p i) + ∑ i ∈ Ico k n, p i = ∑ i ∈ range n, p i) ∧
  (∀ (p q : ℕ → ℝ) (n k : ℕ), ∑ i ∈ Ico k n, (q i - p i) = (∑ i ∈ Ico k n, q i) - ∑ i ∈ Ico k n, p i)

/-- A stochastically higher distribution gives every monotone function a larger expectation. -/
abbrev Shadow2 : Prop :=
  ∀ {n : ℕ} {p q f : ℕ → ℝ}, Monotone f →
    ∑ i ∈ range n, p i = ∑ i ∈ range n, q i → (∀ k, tail n p k ≤ tail n q k) →
    ∑ i ∈ range n, p i * f i ≤ ∑ i ∈ range n, q i * f i

/-- A stochastically higher distribution gives every antitone function a smaller expectation. -/
abbrev Shadow3 : Prop :=
  ∀ {n : ℕ} {p q f : ℕ → ℝ}, Antitone f →
    ∑ i ∈ range n, p i = ∑ i ∈ range n, q i → (∀ k, tail n p k ≤ tail n q k) →
    ∑ i ∈ range n, q i * f i ≤ ∑ i ∈ range n, p i * f i

theorem forward1 : Candidate → Shadow1 := fun hc => hc.1
theorem forward2 : Candidate → Shadow2 := fun hc => hc.2.1
theorem forward3 : Candidate → Shadow3 := fun hc => hc.2.2

theorem backward : Shadow1 → Shadow2 → Shadow3 → Candidate := by
  intro s1 s2 s3
  exact ⟨s1, s2, s3⟩

/-- SA-PASS anchor: `Theory/Dominance.lean` proves `Candidate`. -/
theorem anchor : Candidate :=
  ⟨⟨dominates_refl, fun h1 h2 => dominates_trans h1 h2,
    fun p {_ _} h => sum_range_add_tail p h, tail_sub⟩,
   fun hf ht hd => sum_mul_le_of_dominates hf ht hd,
   fun hf ht hd => sum_mul_le_of_dominates_antitone hf ht hd⟩

end CausalLoopDiagramsProofs.Shadows.StochasticDominance
