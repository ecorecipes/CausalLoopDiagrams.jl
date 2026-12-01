import CausalLoopDiagramsProofs

/-!
The axioms every headline theorem of this project depends on. Run with `make audit-core`
or `make audit`.

Expected output: the rig and order theorems depend on **no axioms at all**, because each is
a finite case split closed by `rfl` or `decide`. The path, loop, and `Sign6` theorems depend
on at most `propext` and `Quot.sound` (no `Classical.choice`).
-/

open CausalLoopDiagrams.Polarity

-- Basic.lean
#print axioms mem_all

-- Rig.lean
#print axioms mul_comm
#print axioms mul_assoc
#print axioms one_mul
#print axioms mul_one
#print axioms zero_mul
#print axioms mul_zero
#print axioms add_comm
#print axioms add_assoc
#print axioms zero_add
#print axioms add_zero
#print axioms left_distrib
#print axioms right_distrib
#print axioms add_idem
#print axioms positive_add_negative
#print axioms neg_neg
#print axioms neg_mul

-- Order.lean
#print axioms subset_refl
#print axioms subset_top
#print axioms subset_trans
#print axioms subset_antisymm
#print axioms positive_negative_incomparable
#print axioms mul_subset_mul
#print axioms add_subset_add

-- Loops.lean
#print axioms pathPolarity_append
#print axioms pathPolarity_rotate
#print axioms pathPolarity_eq_zero_of_mem_zero
#print axioms pathPolarity_eq_one_of_all_one

-- SignPoset6.lean
#print axioms CausalLoopDiagrams.Sign6.le_refl
#print axioms CausalLoopDiagrams.Sign6.le_top
#print axioms CausalLoopDiagrams.Sign6.le_antisymm
#print axioms CausalLoopDiagrams.Sign6.le_trans
#print axioms CausalLoopDiagrams.Sign6.le_iff_toSign3
#print axioms CausalLoopDiagrams.Sign6.toSign3_iff_toSet
#print axioms CausalLoopDiagrams.Sign6.le_iff_toSet
#print axioms CausalLoopDiagrams.Sign6.le_join_left
#print axioms CausalLoopDiagrams.Sign6.le_join_right
#print axioms CausalLoopDiagrams.Sign6.join_le
#print axioms CausalLoopDiagrams.Sign6.join_comm
#print axioms CausalLoopDiagrams.Sign6.join_assoc
#print axioms CausalLoopDiagrams.Sign6.join_idem
#print axioms CausalLoopDiagrams.Sign6.join_mono
#print axioms CausalLoopDiagrams.Sign6.join_sound
#print axioms CausalLoopDiagrams.Sign6.weaken_ge
#print axioms CausalLoopDiagrams.Sign6.weaken_idem
#print axioms CausalLoopDiagrams.Sign6.weaken_mono
#print axioms CausalLoopDiagrams.Sign6.mul_comm
#print axioms CausalLoopDiagrams.Sign6.mul_assoc
#print axioms CausalLoopDiagrams.Sign6.one_mul
#print axioms CausalLoopDiagrams.Sign6.mul_one
#print axioms CausalLoopDiagrams.Sign6.zero_mul
#print axioms CausalLoopDiagrams.Sign6.mul_zero
#print axioms CausalLoopDiagrams.Sign6.add_comm
#print axioms CausalLoopDiagrams.Sign6.add_assoc
#print axioms CausalLoopDiagrams.Sign6.zero_add
#print axioms CausalLoopDiagrams.Sign6.add_zero
#print axioms CausalLoopDiagrams.Sign6.add_idem
#print axioms CausalLoopDiagrams.Sign6.left_distrib
#print axioms CausalLoopDiagrams.Sign6.right_distrib
#print axioms CausalLoopDiagrams.Sign6.negSign_negSign
#print axioms CausalLoopDiagrams.Sign6.negSign_mul
#print axioms CausalLoopDiagrams.Sign6.mul_mono
#print axioms CausalLoopDiagrams.Sign6.add_mono
#print axioms CausalLoopDiagrams.Sign6.mul_join_distrib
#print axioms CausalLoopDiagrams.Sign6.mul_sound
#print axioms CausalLoopDiagrams.Sign6.add_sound
#print axioms CausalLoopDiagrams.Sign6.fromPolarity_mul
#print axioms CausalLoopDiagrams.Sign6.fromPolarity_add
#print axioms CausalLoopDiagrams.Sign6.fromPolarity_le
#print axioms CausalLoopDiagrams.Sign6.pathSign_append
#print axioms CausalLoopDiagrams.Sign6.pathSign_append_le
#print axioms CausalLoopDiagrams.Sign6.pathSign_rotate
#print axioms CausalLoopDiagrams.Sign6.isDefinite_mul
#print axioms CausalLoopDiagrams.Sign6.isDefinite_pathSign
#print axioms CausalLoopDiagrams.Sign6.pathSign_definite_eq
#print axioms CausalLoopDiagrams.Sign6.pathSign_mono
#print axioms CausalLoopDiagrams.Sign6.le_joinAll_head
#print axioms CausalLoopDiagrams.Sign6.le_joinAll_of_mem
#print axioms CausalLoopDiagrams.Sign6.joinAll_le
#print axioms CausalLoopDiagrams.Sign6.joinAll_const
#print axioms CausalLoopDiagrams.Sign6.aggPathSign_append_le
#print axioms CausalLoopDiagrams.Sign6.aggPathSign_definite_eq
#print axioms CausalLoopDiagrams.Sign6.lax_strict_witness_weak
#print axioms CausalLoopDiagrams.Sign6.lax_strict_witness_ambig
#print axioms CausalLoopDiagrams.Sign6.weakMapSign_comp_le
#print axioms CausalLoopDiagrams.Sign6.composeMaps_append
#print axioms CausalLoopDiagrams.Sign6.pathMapSign_append_le
#print axioms CausalLoopDiagrams.Sign6.weakMapSign_strict_witness
#print axioms CausalLoopDiagrams.Sign6.strictMapSign2_comp_eq
