import CausalLoopDiagramsProofs

/-!
The axioms every headline theorem of this project depends on. Run with `make audit`
(`lake env lean Audit.lean`).

Expected output: the ten rig laws and the six order theorems depend on **no axioms at all**,
because each is a finite case split closed by `rfl` or `decide`. The three path and loop
theorems depend on `propext` alone, which `simp` introduces in the list inductions. Nothing
here uses `Classical.choice` or `Quot.sound`.
-/

open CausalLoopDiagrams.Polarity

#print axioms mul_comm
#print axioms mul_assoc
#print axioms one_mul
#print axioms zero_mul
#print axioms add_comm
#print axioms add_assoc
#print axioms zero_add
#print axioms left_distrib
#print axioms right_distrib
#print axioms neg_neg
#print axioms subset_refl
#print axioms subset_top
#print axioms subset_trans
#print axioms subset_antisymm
#print axioms mul_subset_mul
#print axioms add_subset_add
#print axioms pathPolarity_append
#print axioms pathPolarity_rotate
#print axioms pathPolarity_eq_zero_of_mem_zero

#print axioms CausalLoopDiagrams.Sign6.le_refl
#print axioms CausalLoopDiagrams.Sign6.le_top
#print axioms CausalLoopDiagrams.Sign6.le_antisymm
#print axioms CausalLoopDiagrams.Sign6.le_trans
#print axioms CausalLoopDiagrams.Sign6.le_iff_toSign3
#print axioms CausalLoopDiagrams.Sign6.le_iff_toSet
#print axioms CausalLoopDiagrams.Sign6.le_join_left
#print axioms CausalLoopDiagrams.Sign6.le_join_right
#print axioms CausalLoopDiagrams.Sign6.join_le
#print axioms CausalLoopDiagrams.Sign6.join_sound
#print axioms CausalLoopDiagrams.Sign6.mul_comm
#print axioms CausalLoopDiagrams.Sign6.mul_assoc
#print axioms CausalLoopDiagrams.Sign6.add_comm
#print axioms CausalLoopDiagrams.Sign6.add_assoc
#print axioms CausalLoopDiagrams.Sign6.left_distrib
#print axioms CausalLoopDiagrams.Sign6.right_distrib
#print axioms CausalLoopDiagrams.Sign6.mul_mono
#print axioms CausalLoopDiagrams.Sign6.add_mono
#print axioms CausalLoopDiagrams.Sign6.mul_sound
#print axioms CausalLoopDiagrams.Sign6.add_sound
#print axioms CausalLoopDiagrams.Sign6.pathSign_append
#print axioms CausalLoopDiagrams.Sign6.pathSign_append_le
#print axioms CausalLoopDiagrams.Sign6.pathSign_definite_eq
#print axioms CausalLoopDiagrams.Sign6.aggPathSign_append_le
#print axioms CausalLoopDiagrams.Sign6.aggPathSign_definite_eq
#print axioms CausalLoopDiagrams.Sign6.lax_strict_witness_weak
#print axioms CausalLoopDiagrams.Sign6.lax_strict_witness_ambig
#print axioms CausalLoopDiagrams.Sign6.weakMapSign_comp_le
#print axioms CausalLoopDiagrams.Sign6.pathMapSign_append_le
#print axioms CausalLoopDiagrams.Sign6.weakMapSign_strict_witness
#print axioms CausalLoopDiagrams.Sign6.strictMapSign2_comp_eq
