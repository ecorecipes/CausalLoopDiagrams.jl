import CausalLoopDiagramsProofs.Theory.Composition

/-!
# SA-PASS shadow module: Composition of stochastically monotone Markov kernels

Claim `cld.kernel-composition`, from `Theory/Composition.lean`. Decomposes the composition
theorem into four atomic shadows and reconstructs `reads_comp` and `polarity_comp` inside
`backward`:
1. Kernel closure under composition, composite tail expectation identity, and tail injectivity.
2. Constancy of bi-monotone kernels and left/right absorption of constant kernels.
3. The four monotone sign-composition rules (`↑∘↑=↑`, `↑∘↓=↓`, `↓∘↑=↓`, `↓∘↓=↑`).
4. Compatibility of `Direction.mul` with `Polarity.mul`.
-/

set_option autoImplicit false

namespace CausalLoopDiagramsProofs.Shadows.MonotoneKernelComposition

open Finset
open CausalLoopDiagrams
open CausalLoopDiagrams.Theory

abbrev Candidate : Prop :=
  ((∀ {n : ℕ} {K L : ℕ → ℕ → ℝ}, IsKernel n K → IsKernel n L → IsKernel n (comp n K L)) ∧
   (∀ (n : ℕ) (K L : ℕ → ℕ → ℝ) (a k : ℕ),
      tail n (comp n K L a) k = ∑ i ∈ range n, K a i * tail n (L i) k) ∧
   (∀ {n : ℕ} {p q : ℕ → ℝ}, (∀ k, tail n p k = tail n q k) → ∀ {i : ℕ}, i < n → p i = q i)) ∧
  ((∀ {n : ℕ} {K : ℕ → ℕ → ℝ}, Increasing n K → Decreasing n K → Constant n K) ∧
   (∀ {n : ℕ} {K L : ℕ → ℕ → ℝ}, Constant n K → Constant n (comp n K L)) ∧
   (∀ {n : ℕ} {K L : ℕ → ℕ → ℝ}, IsKernel n K → Constant n L → Constant n (comp n K L))) ∧
  (∀ d e : Direction, (d.mul e).polarity = Polarity.mul d.polarity e.polarity) ∧
  (∀ {n : ℕ} {K L : ℕ → ℕ → ℝ}, IsKernel n K → ∀ {d e : Direction},
    Reads n K d → Reads n L e →
    Reads n (comp n K L) (d.mul e) ∧
    ∃ g : Direction, Reads n (comp n K L) g ∧ g.polarity = Polarity.mul d.polarity e.polarity)

/-- Kernel closure, composite upper-tail expectation identity, and tail injectivity. -/
abbrev Shadow1 : Prop :=
  (∀ {n : ℕ} {K L : ℕ → ℕ → ℝ}, IsKernel n K → IsKernel n L → IsKernel n (comp n K L)) ∧
  (∀ (n : ℕ) (K L : ℕ → ℕ → ℝ) (a k : ℕ),
    tail n (comp n K L a) k = ∑ i ∈ range n, K a i * tail n (L i) k) ∧
  (∀ {n : ℕ} {p q : ℕ → ℝ}, (∀ k, tail n p k = tail n q k) → ∀ {i : ℕ}, i < n → p i = q i)

/-- Bi-monotone kernels are constant, and constant kernels absorb composition on both sides. -/
abbrev Shadow2 : Prop :=
  (∀ {n : ℕ} {K : ℕ → ℕ → ℝ}, Increasing n K → Decreasing n K → Constant n K) ∧
  (∀ {n : ℕ} {K L : ℕ → ℕ → ℝ}, Constant n K → Constant n (comp n K L)) ∧
  (∀ {n : ℕ} {K L : ℕ → ℕ → ℝ}, IsKernel n K → Constant n L → Constant n (comp n K L))

/-- The four explicit monotone composition laws (`+·+=+`, `+·-=-`, `-·+=-`, `-·-=+`). -/
abbrev Shadow3 : Prop :=
  (∀ {n : ℕ} {K L : ℕ → ℕ → ℝ}, IsKernel n K → Increasing n K → Increasing n L →
    Increasing n (comp n K L)) ∧
  (∀ {n : ℕ} {K L : ℕ → ℕ → ℝ}, IsKernel n K → Increasing n K → Decreasing n L →
    Decreasing n (comp n K L)) ∧
  (∀ {n : ℕ} {K L : ℕ → ℕ → ℝ}, IsKernel n K → Decreasing n K → Increasing n L →
    Decreasing n (comp n K L)) ∧
  (∀ {n : ℕ} {K L : ℕ → ℕ → ℝ}, IsKernel n K → Decreasing n K → Decreasing n L →
    Increasing n (comp n K L))

/-- Direction multiplication agrees with the `Polarity.mul` rig table. -/
abbrev Shadow4 : Prop :=
  ∀ d e : Direction, (d.mul e).polarity = Polarity.mul d.polarity e.polarity

theorem forward1 : Candidate → Shadow1 := fun hc => hc.1
theorem forward2 : Candidate → Shadow2 := fun hc => hc.2.1

theorem forward3 : Candidate → Shadow3 := by
  intro hc
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro n K L hK hKi hLi
    exact (hc.2.2.2 hK (d := Direction.up) (e := Direction.up) hKi hLi).1
  · intro n K L hK hKi hLd
    exact (hc.2.2.2 hK (d := Direction.up) (e := Direction.down) hKi hLd).1
  · intro n K L hK hKd hLi
    exact (hc.2.2.2 hK (d := Direction.down) (e := Direction.up) hKd hLi).1
  · intro n K L hK hKd hLd
    exact (hc.2.2.2 hK (d := Direction.down) (e := Direction.down) hKd hLd).1

theorem forward4 : Candidate → Shadow4 := fun hc => hc.2.2.1

theorem backward : Shadow1 → Shadow2 → Shadow3 → Shadow4 → Candidate := by
  intro s1 s2 s3 s4
  refine ⟨s1, s2, s4, ?_⟩
  intro n K L hK d e hd he
  have hcomp : Reads n (comp n K L) (d.mul e) := by
    cases d <;> cases e
    · exact s3.1 hK hd he
    · exact s3.2.1 hK hd he
    · exact s3.2.2.1 hK hd he
    · exact s3.2.2.2 hK hd he
  exact ⟨hcomp, ⟨d.mul e, hcomp, s4 d e⟩⟩

/-- SA-PASS anchor: `Theory/Composition.lean` proves `Candidate`. -/
theorem anchor : Candidate := by
  refine ⟨⟨fun hK hL => isKernel_comp hK hL, tail_comp, fun {_ _ _} h {_} hi => eq_of_tail_eq h hi⟩,
    ⟨fun hi hd => constant_of_increasing_of_decreasing hi hd,
     fun hc => constant_comp_of_constant_left hc,
     fun hK hc => constant_comp_of_constant_right hK hc⟩,
    Direction.polarity_mul,
    ?_⟩
  intro n K L hK d e hd he
  exact ⟨reads_comp hK hd he, polarity_comp hK hd he⟩

end CausalLoopDiagramsProofs.Shadows.MonotoneKernelComposition
