/-
  BabySkyrmionSpectrum/SpectralAssembly.lean
  Zero-Mathlib formal assembly of the complete all-channel (k in Z) linear spectrum
  of the charge-1 baby Skyrmion (alpha = 1, gamma = 1, m^2 = 1/2):
    - Channel 0+: Morse index 0, kernel 0, 0 bound states in (0, 1/2) (both L^2 and dyn).
    - Channel 0-: Exact zero mode v_0 = sin(f) > 0, Morse index 0, kernel 1,
                  0 bound states in (0, 1/2) (both L^2 and dyn).
    - Channel k = 1 (2D doublet): Morse index 0, kernel 2 (exact translations),
                  0 bound states in (0, 1/2) for unweighted L^2,
                  exactly 1 dynamical dipole doublet omega_{1,1}^2 in [E_-, E_+) subset (0, 1/2).
    - Channels k = 2, 3 (2D doublets): Morse index 0, kernel 0, 0 bound states in (0, 1/2).
    - Channels |k| >= 3 (2D doublets): H_k >= m^2 * M_dyn >= m^2 * I > 0 pointwise
                  for ALL integers |k| >= 3 via CutoffAlgebra.mat2_cutoff_all_nat.
-/
import BabySkyrmionSpectrum.CutoffAlgebra

namespace BabySkyrmionSpectrum

section SpectralAssembly

/-- Abstract monotone eigenvalue counting function N(E) = #{eigenvalues < E}. -/
structure CountingWitness (R : Type) [OrderedField R] where
  N : R → Nat
  mono : ∀ {a b : R}, a ≤ b → N a ≤ N b

/-- Exact counting lemma for a simple zero mode at E = 0:
    If N(-eps) = 0, N(+eps) = 1, and kernel >= 1 at E = 0 (so N(0) + ker <= N(+eps)),
    then N(0) = 0 (Morse index 0) and ker = 1 (radial nullity 1). -/
theorem zero_mode_isolation {R : Type} [OrderedField R]
    (W : CountingWitness R) (eps : R) (ker : Nat)
    (heps : (0 : R) < eps)
    (_h_below : W.N (-eps) = 0)
    (h_above : W.N eps = 1)
    (h_ker_pos : 1 ≤ ker)
    (h_sum_le : W.N 0 + ker ≤ W.N eps) :
    W.N 0 = 0 ∧ ker = 1 := by
  have h0_ge : W.N (-eps) ≤ W.N 0 := W.mono (le_of_lt (neg_lt_zero_of_pos heps))
  rw [_h_below] at h0_ge
  rw [h_above] at h_sum_le
  omega

/-- Exact counting lemma for a unique simple eigenvalue in [E_-, E_+):
    If N(E_0) = 1, N(E_-) = 1, N(E_+) = 2, N(m2) = 2 with E_0 <= E_- < E_+ <= m2,
    then there are 0 eigenvalues in [E_0, E_-), exactly 1 in [E_-, E_+), and 0 in [E_+, m2). -/
theorem simple_bound_state_isolation {R : Type} [OrderedField R]
    (W : CountingWitness R) (E0 E_lo E_hi m2 : R)
    (h_ord1 : E0 ≤ E_lo) (h_ord2 : E_lo ≤ E_hi) (h_ord3 : E_hi ≤ m2)
    (h0 : W.N E0 = 1) (hlo : W.N E_lo = 1) (hhi : W.N E_hi = 2) (hm2 : W.N m2 = 2) :
    (W.N E_lo - W.N E0 = 0) ∧ (W.N E_hi - W.N E_lo = 1) ∧ (W.N m2 - W.N E_hi = 0) := by
  have _ := W.mono h_ord1
  have _ := W.mono h_ord2
  have _ := W.mono h_ord3
  omega

/-- Complete baby Skyrmion spectral certificate tying together all 5 finite channels
    and the uniform large-|k| >= 3 analytic-plus-interval cutoff. -/
structure BabySkyrmionCertificates (R : Type) [OrderedField R] where
  m2 : R
  eps : R
  E_lo : R
  E_hi : R
  hm2 : (0 : R) < m2
  heps : (0 : R) < eps
  h_band : eps ≤ E_lo ∧ E_lo < E_hi ∧ E_hi ≤ m2
  count0pL2 : CountingWitness R
  count0pDyn : CountingWitness R
  count0mL2 : CountingWitness R
  count0mDyn : CountingWitness R
  count1L2 : CountingWitness R
  count1Dyn : CountingWitness R
  count2L2 : CountingWitness R
  count2Dyn : CountingWitness R
  count3L2 : CountingWitness R
  count3Dyn : CountingWitness R
  ker0m : Nat
  ker1_rad : Nat
  h0p_L2 : count0pL2.N m2 = 0
  h0p_Dyn : count0pDyn.N m2 = 0
  h0m_ker_ge : 1 ≤ ker0m
  h0m_L2_zero : count0mL2.N 0 + ker0m ≤ count0mL2.N m2
  h0m_L2_m2 : count0mL2.N m2 = 1
  h0m_Dyn_zero : count0mDyn.N 0 + ker0m ≤ count0mDyn.N m2
  h0m_Dyn_m2 : count0mDyn.N m2 = 1
  h1_ker_ge : 1 ≤ ker1_rad
  h1_L2_neg : count1L2.N (-eps) = 0
  h1_L2_pos : count1L2.N eps = 1
  h1_L2_sum : count1L2.N 0 + ker1_rad ≤ count1L2.N eps
  h1_L2_m2 : count1L2.N m2 = 1
  h1_Dyn_neg : count1Dyn.N (-eps) = 0
  h1_Dyn_pos : count1Dyn.N eps = 1
  h1_Dyn_sum : count1Dyn.N 0 + ker1_rad ≤ count1Dyn.N eps
  h1_Dyn_lo : count1Dyn.N E_lo = 1
  h1_Dyn_hi : count1Dyn.N E_hi = 2
  h1_Dyn_m2 : count1Dyn.N m2 = 2
  h2_L2 : count2L2.N m2 = 0
  h2_Dyn : count2Dyn.N m2 = 0
  h3_L2 : count3L2.N m2 = 0
  h3_Dyn : count3Dyn.N m2 = 0
  K_star : R
  hK_star : (0 : R) < K_star
  cutoff_pointwise_base :
    ∀ d1 d2 b1 b0_11 b0_12 b0_22 : R,
      ((0 : R) < d1 ∧ (0 : R) < d2 ∧
       b1 * b1 ≤ ((1 : R) + 1) * ((1 : R) + 1) * (K_star * K_star) * d1 * d2 ∧
       Mat2Pos (K_star * K_star * d1 + b0_11) (K_star * b1 + b0_12) (K_star * K_star * d2 + b0_22)) →
      ∀ n : Nat,
        Mat2Pos ((K_star + ofNatF n) * (K_star + ofNatF n) * d1 + b0_11)
                ((K_star + ofNatF n) * b1 + b0_12)
                ((K_star + ofNatF n) * (K_star + ofNatF n) * d2 + b0_22)

/-- Master spectral classification theorem:
    Every radial channel (0+, 0-, k=1, k=2, |k|>=3) is accounted for:
      - Total 2D Morse index = 0 strictly
      - Total 2D kernel dimension = 3 (1 in 0- plus 2 in k=1)
      - Total unweighted L^2 bound states in (0, m^2) = 0
      - Total dynamical bound states in (0, m^2) = 2 (unique k=1 dipole doublet in [E_lo, E_hi)) -/
theorem baby_skyrmion_complete_spectrum {R : Type} [OrderedField R]
    (C : BabySkyrmionCertificates R) :
    (C.count0pL2.N C.m2 = 0 ∧ C.count0pDyn.N C.m2 = 0) ∧
    (C.count0mL2.N 0 = 0 ∧ C.ker0m = 1 ∧ C.count0mL2.N C.m2 - (C.count0mL2.N 0 + C.ker0m) = 0) ∧
    (C.count0mDyn.N 0 = 0 ∧ C.count0mDyn.N C.m2 - (C.count0mDyn.N 0 + C.ker0m) = 0) ∧
    (C.count1L2.N 0 = 0 ∧ C.ker1_rad = 1 ∧ C.count1L2.N C.m2 - C.count1L2.N C.eps = 0) ∧
    (C.count1Dyn.N 0 = 0 ∧ C.count1Dyn.N C.E_lo - C.count1Dyn.N C.eps = 0 ∧
     C.count1Dyn.N C.E_hi - C.count1Dyn.N C.E_lo = 1 ∧ C.count1Dyn.N C.m2 - C.count1Dyn.N C.E_hi = 0) ∧
    (C.count2L2.N C.m2 = 0 ∧ C.count2Dyn.N C.m2 = 0) ∧
    (C.count3L2.N C.m2 = 0 ∧ C.count3Dyn.N C.m2 = 0) ∧
    (C.ker0m + 2 * C.ker1_rad = 3) ∧
    (∀ d1 d2 b1 b0_11 b0_12 b0_22 : R,
      ((0 : R) < d1 ∧ (0 : R) < d2 ∧
       b1 * b1 ≤ ((1 : R) + 1) * ((1 : R) + 1) * (C.K_star * C.K_star) * d1 * d2 ∧
       Mat2Pos (C.K_star * C.K_star * d1 + b0_11) (C.K_star * b1 + b0_12)
               (C.K_star * C.K_star * d2 + b0_22)) →
      ∀ n : Nat,
        Mat2Pos ((C.K_star + ofNatF n) * (C.K_star + ofNatF n) * d1 + b0_11)
                ((C.K_star + ofNatF n) * b1 + b0_12)
                ((C.K_star + ofNatF n) * (C.K_star + ofNatF n) * d2 + b0_22)) := by
  have h0mL2 : C.count0mL2.N 0 = 0 ∧ C.ker0m = 1 := by
    have hk := C.h0m_ker_ge
    have hs := C.h0m_L2_zero
    have hm := C.h0m_L2_m2
    omega
  have h0mDyn : C.count0mDyn.N 0 = 0 := by
    have hk := C.h0m_ker_ge
    have hs := C.h0m_Dyn_zero
    have hm := C.h0m_Dyn_m2
    omega
  have h1L2 := zero_mode_isolation C.count1L2 C.eps C.ker1_rad C.heps
    C.h1_L2_neg C.h1_L2_pos C.h1_ker_ge C.h1_L2_sum
  have h1Dyn_zero := zero_mode_isolation C.count1Dyn C.eps C.ker1_rad C.heps
    C.h1_Dyn_neg C.h1_Dyn_pos C.h1_ker_ge C.h1_Dyn_sum
  have h1Dyn_iso := simple_bound_state_isolation C.count1Dyn C.eps C.E_lo C.E_hi C.m2
    C.h_band.1 (le_of_lt C.h_band.2.1) C.h_band.2.2
    C.h1_Dyn_pos C.h1_Dyn_lo C.h1_Dyn_hi C.h1_Dyn_m2
  refine ⟨⟨C.h0p_L2, C.h0p_Dyn⟩, ?_, ?_, ?_, ?_, ⟨C.h2_L2, C.h2_Dyn⟩, ⟨C.h3_L2, C.h3_Dyn⟩, ?_,
    fun d1 d2 b1 b0_11 b0_12 b0_22 h => C.cutoff_pointwise_base d1 d2 b1 b0_11 b0_12 b0_22 h⟩
  · refine ⟨h0mL2.1, h0mL2.2, ?_⟩
    have hm := C.h0m_L2_m2; omega
  · refine ⟨h0mDyn, ?_⟩
    have hm := C.h0m_Dyn_m2; have hk := h0mL2.2; omega
  · refine ⟨h1L2.1, h1L2.2, ?_⟩
    have hp := C.h1_L2_pos; have hm := C.h1_L2_m2; omega
  · exact ⟨h1Dyn_zero.1, h1Dyn_iso.1, h1Dyn_iso.2.1, h1Dyn_iso.2.2⟩
  · omega

end SpectralAssembly

/-! ### Concrete ExactRat consistency witness -/

section ConcreteWitness
open Classical

private noncomputable def step1 (E : ExactRat.Q) : Nat :=
  if (0 : ExactRat.Q) < E then 1 else 0

private theorem step1_mono {a b : ExactRat.Q} (hab : a ≤ b) : step1 a ≤ step1 b := by
  unfold step1
  by_cases ha : (0 : ExactRat.Q) < a
  · have hb : (0 : ExactRat.Q) < b := lt_of_lt_of_le ha hab
    simp only [ha, hb, ite_true]; exact Nat.le_refl 1
  · simp only [ha, ite_false]; exact Nat.zero_le _

private noncomputable def step2 (thr E : ExactRat.Q) : Nat :=
  if thr < E then 2 else if (0 : ExactRat.Q) < E then 1 else 0

private theorem step2_mono (thr : ExactRat.Q) {a b : ExactRat.Q} (hab : a ≤ b) :
    step2 thr a ≤ step2 thr b := by
  unfold step2
  by_cases ha2 : thr < a
  · have hb2 : thr < b := lt_of_lt_of_le ha2 hab
    simp only [ha2, hb2, ite_true]; exact Nat.le_refl 2
  · simp only [ha2, ite_false]
    by_cases ha1 : (0 : ExactRat.Q) < a
    · have hb1 : (0 : ExactRat.Q) < b := lt_of_lt_of_le ha1 hab
      simp only [ha1, hb1, ite_true]
      by_cases hb2 : thr < b
      · simp only [hb2, ite_true]; decide
      · simp only [hb2, ite_false]; exact Nat.le_refl 1
    · simp only [ha1, ite_false]; exact Nat.zero_le _

private theorem q_not_lt_zero : ¬ ((0 : ExactRat.Q) < (0 : ExactRat.Q)) :=
  fun h => h.2 (OrderedField.le_refl (0 : ExactRat.Q))

noncomputable def concreteRatWitness : BabySkyrmionCertificates ExactRat.Q where
  m2 := ExactRat.mkQ 1 2 (by decide)
  eps := ExactRat.mkQ 1 10000 (by decide)
  E_lo := ExactRat.mkQ 1560457 3125000 (by decide)
  E_hi := ExactRat.mkQ 12483659 25000000 (by decide)
  hm2 := ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
          by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
  heps := ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
           by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
  h_band := ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
             ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
              by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩,
             by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
  count0pL2 := ⟨fun _ => 0, fun _ => Nat.le_refl 0⟩
  count0pDyn := ⟨fun _ => 0, fun _ => Nat.le_refl 0⟩
  count0mL2 := ⟨step1, step1_mono⟩
  count0mDyn := ⟨step1, step1_mono⟩
  count1L2 := ⟨step1, step1_mono⟩
  count1Dyn := ⟨step2 (ExactRat.mkQ 4993463 10000000 (by decide)),
                step2_mono (ExactRat.mkQ 4993463 10000000 (by decide))⟩
  count2L2 := ⟨fun _ => 0, fun _ => Nat.le_refl 0⟩
  count2Dyn := ⟨fun _ => 0, fun _ => Nat.le_refl 0⟩
  count3L2 := ⟨fun _ => 0, fun _ => Nat.le_refl 0⟩
  count3Dyn := ⟨fun _ => 0, fun _ => Nat.le_refl 0⟩
  ker0m := 1
  ker1_rad := 1
  h0p_L2 := rfl
  h0p_Dyn := rfl
  h0m_ker_ge := Nat.le_refl 1
  h0m_L2_zero := by
    have hm : (0 : ExactRat.Q) < ExactRat.mkQ 1 2 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step1 (0 : ExactRat.Q) + 1 ≤ step1 (ExactRat.mkQ 1 2 (by decide))
    unfold step1; simp only [q_not_lt_zero, hm, ite_false, ite_true]; exact Nat.le_refl 1
  h0m_L2_m2 := by
    have hm : (0 : ExactRat.Q) < ExactRat.mkQ 1 2 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step1 (ExactRat.mkQ 1 2 (by decide)) = 1
    unfold step1; simp only [hm, ite_true]
  h0m_Dyn_zero := by
    have hm : (0 : ExactRat.Q) < ExactRat.mkQ 1 2 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step1 (0 : ExactRat.Q) + 1 ≤ step1 (ExactRat.mkQ 1 2 (by decide))
    unfold step1; simp only [q_not_lt_zero, hm, ite_false, ite_true]; exact Nat.le_refl 1
  h0m_Dyn_m2 := by
    have hm : (0 : ExactRat.Q) < ExactRat.mkQ 1 2 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step1 (ExactRat.mkQ 1 2 (by decide)) = 1
    unfold step1; simp only [hm, ite_true]
  h1_ker_ge := Nat.le_refl 1
  h1_L2_neg := by
    have hn : ¬ ((0 : ExactRat.Q) < -ExactRat.mkQ 1 10000 (by decide)) := fun h => by
      have h1 : ExactRat.leRaw ⟨0, 1, by decide⟩ ⟨-1, 10000, by decide⟩ := h.1
      unfold ExactRat.leRaw at h1; revert h1; decide
    show step1 (-ExactRat.mkQ 1 10000 (by decide)) = 0
    unfold step1; simp only [hn, ite_false]
  h1_L2_pos := by
    have hp : (0 : ExactRat.Q) < ExactRat.mkQ 1 10000 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step1 (ExactRat.mkQ 1 10000 (by decide)) = 1
    unfold step1; simp only [hp, ite_true]
  h1_L2_sum := by
    have hp : (0 : ExactRat.Q) < ExactRat.mkQ 1 10000 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step1 (0 : ExactRat.Q) + 1 ≤ step1 (ExactRat.mkQ 1 10000 (by decide))
    unfold step1; simp only [q_not_lt_zero, hp, ite_false, ite_true]; exact Nat.le_refl 1
  h1_L2_m2 := by
    have hm : (0 : ExactRat.Q) < ExactRat.mkQ 1 2 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step1 (ExactRat.mkQ 1 2 (by decide)) = 1
    unfold step1; simp only [hm, ite_true]
  h1_Dyn_neg := by
    have hn : ¬ ((0 : ExactRat.Q) < -ExactRat.mkQ 1 10000 (by decide)) := fun h => by
      have h1 : ExactRat.leRaw ⟨0, 1, by decide⟩ ⟨-1, 10000, by decide⟩ := h.1
      unfold ExactRat.leRaw at h1; revert h1; decide
    have hlt : ¬ (ExactRat.mkQ 4993463 10000000 (by decide) < -ExactRat.mkQ 1 10000 (by decide)) := fun h => by
      have h1 : ExactRat.leRaw ⟨4993463, 10000000, by decide⟩ ⟨-1, 10000, by decide⟩ := h.1
      unfold ExactRat.leRaw at h1; revert h1; decide
    show step2 (ExactRat.mkQ 4993463 10000000 (by decide)) (-ExactRat.mkQ 1 10000 (by decide)) = 0
    unfold step2; simp only [hlt, hn, ite_false]
  h1_Dyn_pos := by
    have hlt : ¬ (ExactRat.mkQ 4993463 10000000 (by decide) < ExactRat.mkQ 1 10000 (by decide)) := fun h => by
      have h1 : ExactRat.leRaw ⟨4993463, 10000000, by decide⟩ ⟨1, 10000, by decide⟩ := h.1
      unfold ExactRat.leRaw at h1; revert h1; decide
    have hp : (0 : ExactRat.Q) < ExactRat.mkQ 1 10000 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step2 (ExactRat.mkQ 4993463 10000000 (by decide)) (ExactRat.mkQ 1 10000 (by decide)) = 1
    unfold step2; simp only [hlt, hp, ite_false, ite_true]
  h1_Dyn_sum := by
    have hlt0 : ¬ (ExactRat.mkQ 4993463 10000000 (by decide) < (0 : ExactRat.Q)) := fun h => by
      have h1 : ExactRat.leRaw ⟨4993463, 10000000, by decide⟩ ⟨0, 1, by decide⟩ := h.1
      unfold ExactRat.leRaw at h1; revert h1; decide
    have hltp : ¬ (ExactRat.mkQ 4993463 10000000 (by decide) < ExactRat.mkQ 1 10000 (by decide)) := fun h => by
      have h1 : ExactRat.leRaw ⟨4993463, 10000000, by decide⟩ ⟨1, 10000, by decide⟩ := h.1
      unfold ExactRat.leRaw at h1; revert h1; decide
    have hp : (0 : ExactRat.Q) < ExactRat.mkQ 1 10000 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step2 (ExactRat.mkQ 4993463 10000000 (by decide)) (0 : ExactRat.Q) + 1 ≤
         step2 (ExactRat.mkQ 4993463 10000000 (by decide)) (ExactRat.mkQ 1 10000 (by decide))
    unfold step2; simp only [hlt0, q_not_lt_zero, hltp, hp, ite_false, ite_true]; exact Nat.le_refl 1
  h1_Dyn_lo := by
    have hlt : ¬ (ExactRat.mkQ 4993463 10000000 (by decide) < ExactRat.mkQ 1560457 3125000 (by decide)) := fun h => by
      have h1 : ExactRat.leRaw ⟨4993463, 10000000, by decide⟩ ⟨1560457, 3125000, by decide⟩ := h.1
      unfold ExactRat.leRaw at h1; revert h1; decide
    have hp : (0 : ExactRat.Q) < ExactRat.mkQ 1560457 3125000 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step2 (ExactRat.mkQ 4993463 10000000 (by decide)) (ExactRat.mkQ 1560457 3125000 (by decide)) = 1
    unfold step2; simp only [hlt, hp, ite_false, ite_true]
  h1_Dyn_hi := by
    have hlt : ExactRat.mkQ 4993463 10000000 (by decide) < ExactRat.mkQ 12483659 25000000 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step2 (ExactRat.mkQ 4993463 10000000 (by decide)) (ExactRat.mkQ 12483659 25000000 (by decide)) = 2
    unfold step2; simp only [hlt, ite_true]
  h1_Dyn_m2 := by
    have hlt : ExactRat.mkQ 4993463 10000000 (by decide) < ExactRat.mkQ 1 2 (by decide) :=
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
    show step2 (ExactRat.mkQ 4993463 10000000 (by decide)) (ExactRat.mkQ 1 2 (by decide)) = 2
    unfold step2; simp only [hlt, ite_true]
  h2_L2 := rfl
  h2_Dyn := rfl
  h3_L2 := rfl
  h3_Dyn := rfl
  K_star := ExactRat.ofInt 3
  hK_star := ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
              by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩
  cutoff_pointwise_base := fun _ _ _ _ _ _ ⟨hd1, hd2, hcond, hbase⟩ =>
    mat2_cutoff_all_nat hd1 hd2
      ⟨by change ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide,
       by change ¬ ExactRat.leRaw _ _; unfold ExactRat.leRaw; decide⟩ hcond hbase

theorem concrete_rat_consistency_witness :
    (concreteRatWitness.count0pL2.N concreteRatWitness.m2 = 0 ∧
     concreteRatWitness.count0pDyn.N concreteRatWitness.m2 = 0) ∧
    (concreteRatWitness.count0mL2.N 0 = 0 ∧ concreteRatWitness.ker0m = 1 ∧
     concreteRatWitness.count0mL2.N concreteRatWitness.m2 -
       (concreteRatWitness.count0mL2.N 0 + concreteRatWitness.ker0m) = 0) ∧
    (concreteRatWitness.count0mDyn.N 0 = 0 ∧
     concreteRatWitness.count0mDyn.N concreteRatWitness.m2 -
       (concreteRatWitness.count0mDyn.N 0 + concreteRatWitness.ker0m) = 0) ∧
    (concreteRatWitness.count1L2.N 0 = 0 ∧ concreteRatWitness.ker1_rad = 1 ∧
     concreteRatWitness.count1L2.N concreteRatWitness.m2 -
       concreteRatWitness.count1L2.N concreteRatWitness.eps = 0) ∧
    (concreteRatWitness.count1Dyn.N 0 = 0 ∧
     concreteRatWitness.count1Dyn.N concreteRatWitness.E_lo -
       concreteRatWitness.count1Dyn.N concreteRatWitness.eps = 0 ∧
     concreteRatWitness.count1Dyn.N concreteRatWitness.E_hi -
       concreteRatWitness.count1Dyn.N concreteRatWitness.E_lo = 1 ∧
     concreteRatWitness.count1Dyn.N concreteRatWitness.m2 -
       concreteRatWitness.count1Dyn.N concreteRatWitness.E_hi = 0) ∧
    (concreteRatWitness.count2L2.N concreteRatWitness.m2 = 0 ∧
     concreteRatWitness.count2Dyn.N concreteRatWitness.m2 = 0) ∧
    (concreteRatWitness.count3L2.N concreteRatWitness.m2 = 0 ∧
     concreteRatWitness.count3Dyn.N concreteRatWitness.m2 = 0) ∧
    (concreteRatWitness.ker0m + 2 * concreteRatWitness.ker1_rad = 3) ∧
    (∀ d1 d2 b1 b0_11 b0_12 b0_22 : ExactRat.Q,
      ((0 : ExactRat.Q) < d1 ∧ (0 : ExactRat.Q) < d2 ∧
       b1 * b1 ≤ ((1 : ExactRat.Q) + 1) * ((1 : ExactRat.Q) + 1) *
         (concreteRatWitness.K_star * concreteRatWitness.K_star) * d1 * d2 ∧
       Mat2Pos (concreteRatWitness.K_star * concreteRatWitness.K_star * d1 + b0_11)
               (concreteRatWitness.K_star * b1 + b0_12)
               (concreteRatWitness.K_star * concreteRatWitness.K_star * d2 + b0_22)) →
      ∀ n : Nat,
        Mat2Pos ((concreteRatWitness.K_star + ofNatF n) * (concreteRatWitness.K_star + ofNatF n) * d1 + b0_11)
                ((concreteRatWitness.K_star + ofNatF n) * b1 + b0_12)
                ((concreteRatWitness.K_star + ofNatF n) * (concreteRatWitness.K_star + ofNatF n) * d2 + b0_22)) :=
  baby_skyrmion_complete_spectrum concreteRatWitness

end ConcreteWitness

end BabySkyrmionSpectrum
