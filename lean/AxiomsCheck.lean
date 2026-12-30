/-
  AxiomsCheck.lean: verifies that every theorem in BabySkyrmionSpectrum
  uses only standard Lean axioms (propext, Classical.choice, Quot.sound).
-/
import BabySkyrmionSpectrum

#print axioms BabySkyrmionSpectrum.skyrme_schur_identity
#print axioms BabySkyrmionSpectrum.skyrme_schur_ge_one
#print axioms BabySkyrmionSpectrum.completing_square_nonneg
#print axioms BabySkyrmionSpectrum.mat2_add_pos_psd
#print axioms BabySkyrmionSpectrum.mat2_cutoff_step
#print axioms BabySkyrmionSpectrum.mat2_cutoff_all_nat
#print axioms BabySkyrmionSpectrum.zero_mode_isolation
#print axioms BabySkyrmionSpectrum.simple_bound_state_isolation
#print axioms BabySkyrmionSpectrum.baby_skyrmion_complete_spectrum
#print axioms BabySkyrmionSpectrum.concrete_rat_consistency_witness
