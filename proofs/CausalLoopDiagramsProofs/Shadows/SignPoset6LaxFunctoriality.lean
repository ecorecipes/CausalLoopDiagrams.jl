import CausalLoopDiagramsProofs.SignPoset6

/-!
# SA-PASS shadow module: Lax functoriality of Sign6 path polarities and finite-state maps

Claim `cld.sign6-lax-functoriality`, from `SignPoset6.lean`. Decomposes path and map
functoriality into four atomic shadows:
1. Single-path functoriality, cyclic rotation, definite closure, and pointwise monotonicity.
2. Correlated family `aggPathSign` lax functoriality and constant-segment strictness.
3. Strict laxness witnesses for correlated weak (`zero ⊏ nonneg`) and ambiguous (`pos ⊏ ambig`) families.
4. Finite-state map reading: lax functoriality on `Fin n`, 3-state strict witness, and 2-state strictness.
-/

set_option autoImplicit false

namespace CausalLoopDiagramsProofs.Shadows.SignPoset6LaxFunctoriality

open CausalLoopDiagrams
open CausalLoopDiagrams.Sign6

abbrev Candidate : Prop :=
  ((∀ p q : List Sign6, pathSign (p ++ q) = mul (pathSign p) (pathSign q)) ∧
   (∀ p q : List Sign6, pathSign (p ++ q) = pathSign (q ++ p)) ∧
   (∀ p q : List Sign6, (∀ s ∈ p, isDefinite s = true) → (∀ s ∈ q, isDefinite s = true) →
      pathSign (p ++ q) = mul (pathSign p) (pathSign q) ∧ isDefinite (pathSign (p ++ q)) = true) ∧
   (∀ {p q : List Sign6}, PathLe p q → le (pathSign p) (pathSign q) = true)) ∧
  ((∀ pq0 : List Sign6 × List Sign6, ∀ pqs : List (List Sign6 × List Sign6),
      le (aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2))
         (mul (aggPathSign pq0.1 (pqs.map Prod.fst))
              (aggPathSign pq0.2 (pqs.map Prod.snd))) = true) ∧
   (∀ pq0 : List Sign6 × List Sign6, ∀ pqs : List (List Sign6 × List Sign6),
      (∀ pq ∈ pqs, pathSign pq.1 = pathSign pq0.1) →
      (∀ pq ∈ pqs, pathSign pq.2 = pathSign pq0.2) →
      aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2) =
        mul (aggPathSign pq0.1 (pqs.map Prod.fst))
            (aggPathSign pq0.2 (pqs.map Prod.snd)))) ∧
  ((let pq0 : List Sign6 × List Sign6 := ([zero], [pos])
    let pqs : List (List Sign6 × List Sign6) := [([pos], [zero])]
    let lhs := aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2)
    let rhs := mul (aggPathSign pq0.1 (pqs.map Prod.fst)) (aggPathSign pq0.2 (pqs.map Prod.snd))
    lhs = zero ∧ rhs = nonneg ∧ le lhs rhs = true ∧ lhs ≠ rhs) ∧
   (let pq0 : List Sign6 × List Sign6 := ([pos], [pos])
    let pqs : List (List Sign6 × List Sign6) := [([neg], [neg])]
    let lhs := aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2)
    let rhs := mul (aggPathSign pq0.1 (pqs.map Prod.fst)) (aggPathSign pq0.2 (pqs.map Prod.snd))
    lhs = pos ∧ rhs = ambig ∧ le lhs rhs = true ∧ lhs ≠ rhs)) ∧
  ((∀ {n : Nat} (f g : Fin n → Fin n),
      le (weakMapSign (g ∘ f)) (mul (weakMapSign g) (weakMapSign f)) = true) ∧
   (∀ {n : Nat} (fs gs : List (Fin n → Fin n)),
      le (pathMapSign (fs ++ gs)) (mul (pathMapSign fs) (pathMapSign gs)) = true) ∧
   (let f : Fin 3 → Fin 3 := fun x => if x.val = 0 then ⟨0, by decide⟩ else ⟨1, by decide⟩
    let g : Fin 3 → Fin 3 := fun x => if x.val = 2 then ⟨2, by decide⟩ else ⟨0, by decide⟩
    weakMapSign f = nonneg ∧ weakMapSign g = nonneg ∧ weakMapSign (g ∘ f) = zero ∧
      le (weakMapSign (g ∘ f)) (mul (weakMapSign g) (weakMapSign f)) = true ∧
      weakMapSign (g ∘ f) ≠ mul (weakMapSign g) (weakMapSign f)) ∧
   (∀ f g : Fin 2 → Fin 2, strictMapSign2 (g ∘ f) = mul (strictMapSign2 g) (strictMapSign2 f)))

/-- Single-path composition, loop rotation, definite preservation, and pointwise monotonicity. -/
abbrev Shadow1 : Prop :=
  (∀ p q : List Sign6, pathSign (p ++ q) = mul (pathSign p) (pathSign q)) ∧
  (∀ p q : List Sign6, pathSign (p ++ q) = pathSign (q ++ p)) ∧
  (∀ p q : List Sign6, (∀ s ∈ p, isDefinite s = true) → (∀ s ∈ q, isDefinite s = true) →
    pathSign (p ++ q) = mul (pathSign p) (pathSign q) ∧ isDefinite (pathSign (p ++ q)) = true) ∧
  (∀ {p q : List Sign6}, PathLe p q → le (pathSign p) (pathSign q) = true)

/-- Lax functoriality of `join`-aggregated correlated path families and strictness on uniform segments. -/
abbrev Shadow2 : Prop :=
  (∀ pq0 : List Sign6 × List Sign6, ∀ pqs : List (List Sign6 × List Sign6),
    le (aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2))
       (mul (aggPathSign pq0.1 (pqs.map Prod.fst))
            (aggPathSign pq0.2 (pqs.map Prod.snd))) = true) ∧
  (∀ pq0 : List Sign6 × List Sign6, ∀ pqs : List (List Sign6 × List Sign6),
    (∀ pq ∈ pqs, pathSign pq.1 = pathSign pq0.1) →
    (∀ pq ∈ pqs, pathSign pq.2 = pathSign pq0.2) →
    aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2) =
      mul (aggPathSign pq0.1 (pqs.map Prod.fst))
          (aggPathSign pq0.2 (pqs.map Prod.snd)))

/-- Explicit strict laxness witnesses for correlated weak (`zero ⊏ nonneg`) and ambiguous (`pos ⊏ ambig`) families. -/
abbrev Shadow3 : Prop :=
  (let pq0 : List Sign6 × List Sign6 := ([zero], [pos])
   let pqs : List (List Sign6 × List Sign6) := [([pos], [zero])]
   let lhs := aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2)
   let rhs := mul (aggPathSign pq0.1 (pqs.map Prod.fst)) (aggPathSign pq0.2 (pqs.map Prod.snd))
   lhs = zero ∧ rhs = nonneg ∧ le lhs rhs = true ∧ lhs ≠ rhs) ∧
  (let pq0 : List Sign6 × List Sign6 := ([pos], [pos])
   let pqs : List (List Sign6 × List Sign6) := [([neg], [neg])]
   let lhs := aggPathSign (pq0.1 ++ pq0.2) (pqs.map fun pq => pq.1 ++ pq.2)
   let rhs := mul (aggPathSign pq0.1 (pqs.map Prod.fst)) (aggPathSign pq0.2 (pqs.map Prod.snd))
   lhs = pos ∧ rhs = ambig ∧ le lhs rhs = true ∧ lhs ≠ rhs)

/-- Finite-state map reading: lax composition on `Fin n`, 3-state strict witness, and 2-state strict functoriality. -/
abbrev Shadow4 : Prop :=
  (∀ {n : Nat} (f g : Fin n → Fin n),
    le (weakMapSign (g ∘ f)) (mul (weakMapSign g) (weakMapSign f)) = true) ∧
  (∀ {n : Nat} (fs gs : List (Fin n → Fin n)),
    le (weakMapSign (composeMaps (fs ++ gs)))
       (mul (weakMapSign (composeMaps fs)) (weakMapSign (composeMaps gs))) = true) ∧
  (let f : Fin 3 → Fin 3 := fun x => if x.val = 0 then ⟨0, by decide⟩ else ⟨1, by decide⟩
   let g : Fin 3 → Fin 3 := fun x => if x.val = 2 then ⟨2, by decide⟩ else ⟨0, by decide⟩
   weakMapSign f = nonneg ∧ weakMapSign g = nonneg ∧ weakMapSign (g ∘ f) = zero ∧
     le (weakMapSign (g ∘ f)) (mul (weakMapSign g) (weakMapSign f)) = true ∧
     weakMapSign (g ∘ f) ≠ mul (weakMapSign g) (weakMapSign f)) ∧
  (∀ f g : Fin 2 → Fin 2, strictMapSign2 (g ∘ f) = mul (strictMapSign2 g) (strictMapSign2 f))

theorem forward1 : Candidate → Shadow1 := fun hc => hc.1
theorem forward2 : Candidate → Shadow2 := fun hc => hc.2.1
theorem forward3 : Candidate → Shadow3 := fun hc => hc.2.2.1
theorem forward4 : Candidate → Shadow4 := fun hc => hc.2.2.2

theorem backward : Shadow1 → Shadow2 → Shadow3 → Shadow4 → Candidate := by
  intro s1 s2 s3 s4
  exact ⟨s1, s2, s3, s4⟩

/-- SA-PASS anchor: `SignPoset6.lean` proves `Candidate`. -/
theorem anchor : Candidate :=
  ⟨⟨pathSign_append, pathSign_rotate, pathSign_definite_eq, @pathSign_mono⟩,
   ⟨aggPathSign_append_le, aggPathSign_definite_eq⟩,
   ⟨lax_strict_witness_weak, lax_strict_witness_ambig⟩,
   ⟨@weakMapSign_comp_le, @pathMapSign_append_le, weakMapSign_strict_witness,
    strictMapSign2_comp_eq⟩⟩

end CausalLoopDiagramsProofs.Shadows.SignPoset6LaxFunctoriality
