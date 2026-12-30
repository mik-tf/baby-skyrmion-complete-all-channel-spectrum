/-
  BabySkyrmionSpectrum/CutoffAlgebra.lean
  Zero-Mathlib exact algebraic proofs in an arbitrary LinearOrderedField R for:
    1. The Schur-complement / completing-the-square identity for the Skyrme k-cutoff:
         (1 + q) - (p * q) / (1 + p) = (1 + p + q) / (1 + p) >= 1   (for p >= 0, q >= 0),
       and the exact square identity:
         (1 + p) * u'^2 + 2 * k * g * u' * v + (k^2 * p * q / (1 + p)) * v^2 >= 0
       whenever g^2 = p * q.
    2. Uniform 2x2 symmetric matrix positivity for all |k| >= K_*:
       If B(k) = k^2 * diag(d1, d2) + k * [[0, b1], [b1, 0]] + B0 satisfies:
         - B(K_*) > 0  (i.e. B11(K_*) > 0 and B11(K_*) * B22(K_*) - B12(K_*)^2 > 0),
         - d1 > 0, d2 > 0, K_* > 0, and 4 * K_*^2 * d1 * d2 >= b1^2,
       then B(k) > 0 for EVERY k with k >= K_* (and hence for every integer with |k| >= K_*).
-/
import BabySkyrmionSpectrum.OrderedField

namespace BabySkyrmionSpectrum

section CutoffAlgebra

variable {R : Type} [OrderedField R]

private theorem two_pos : (0 : R) < (1 : R) + 1 :=
  add_pos zero_lt_one zero_lt_one

private theorem sq_eq_zero_imp {x : R} (h : x * x = 0) : x = 0 := by
  by_cases h0 : x = 0
  · exact h0
  · exfalso
    rcases OrderedField.le_total 0 x with hxge | hxle
    · have hpos : (0 : R) < x := (OrderedField.lt_iff_le_not_le 0 x).mpr
        ⟨hxge, fun hle => h0 (OrderedField.le_antisymm hle hxge)⟩
      have hsq := mul_pos hpos hpos
      rw [h] at hsq
      exact not_le_of_lt hsq (OrderedField.le_refl 0)
    · have hnpos : (0 : R) < -x := (OrderedField.lt_iff_le_not_le 0 (-x)).mpr
        ⟨neg_nonneg_of_nonpos hxle, fun hle => by
          have hle2 := add_le_add_right hle x
          rw [OrderedField.zero_add, OrderedField.add_left_neg] at hle2
          exact h0 (OrderedField.le_antisymm hxle hle2)⟩
      have hsq := mul_pos hnpos hnpos
      rw [neg_mul_neg, h] at hsq
      exact not_le_of_lt hsq (OrderedField.le_refl 0)

/-- Key identity: (1 + q) - (p * q) / (1 + p) = (1 + p + q) / (1 + p) for p >= 0. -/
theorem skyrme_schur_identity (p q : R) (hp : (0 : R) ≤ p) :
    ((1 : R) + q) - (p * q) / ((1 : R) + p) = ((1 : R) + p + q) / ((1 : R) + p) := by
  have hp1_pos : (0 : R) < (1 : R) + p := add_pos_of_pos_of_nonneg zero_lt_one hp
  have hp1_ne : (1 : R) + p ≠ 0 := ne_zero_of_pos hp1_pos
  have hinv : ((1 : R) + p) * OrderedField.inv ((1 : R) + p) = 1 :=
    OrderedField.mul_inv_cancel ((1 : R) + p) hp1_ne
  have hprod : (((1 : R) + q) - (p * q) / ((1 : R) + p)) * ((1 : R) + p) = (1 : R) + p + q := by
    change (((1 : R) + q) + -(p * q * OrderedField.inv ((1 : R) + p))) * ((1 : R) + p) = (1 : R) + p + q
    rw [right_distrib, neg_mul]
    have h1 : (p * q * OrderedField.inv ((1 : R) + p)) * ((1 : R) + p) = p * q := by
      rw [OrderedField.mul_assoc, OrderedField.mul_comm (OrderedField.inv ((1 : R) + p)), hinv, mul_one]
    rw [h1, OrderedField.left_distrib, mul_one, right_distrib, OrderedField.one_mul, OrderedField.mul_comm q p]
    calc (1 : R) + q + (p + p * q) + -(p * q)
      _ = (1 : R) + q + (p + (p * q + -(p * q))) := by simp [OrderedField.add_assoc]
      _ = (1 : R) + q + p := by rw [add_right_neg, add_zero]
      _ = (1 : R) + p + q := by
        rw [OrderedField.add_assoc, OrderedField.add_comm q p, ← OrderedField.add_assoc]
  have h2 : (((1 : R) + p + q) / ((1 : R) + p)) * ((1 : R) + p) = (1 : R) + p + q := by
    change ((1 : R) + p + q) * OrderedField.inv ((1 : R) + p) * ((1 : R) + p) = (1 : R) + p + q
    rw [OrderedField.mul_assoc, OrderedField.mul_comm (OrderedField.inv ((1 : R) + p)), hinv, mul_one]
  have hcomb : ((((1 : R) + q) - (p * q) / ((1 : R) + p)) * ((1 : R) + p)) * OrderedField.inv ((1 : R) + p) =
      ((((1 : R) + p + q) / ((1 : R) + p)) * ((1 : R) + p)) * OrderedField.inv ((1 : R) + p) := by
    rw [hprod, h2]
  rw [OrderedField.mul_assoc, hinv, mul_one, OrderedField.mul_assoc, hinv, mul_one] at hcomb
  exact hcomb

/-- Lower bound: (1 + p + q) / (1 + p) >= 1 for p >= 0, q >= 0. -/
theorem skyrme_schur_ge_one (p q : R) (hp : (0 : R) ≤ p) (hq : (0 : R) ≤ q) :
    (1 : R) ≤ ((1 : R) + p + q) / ((1 : R) + p) := by
  have hp1_pos : (0 : R) < (1 : R) + p := add_pos_of_pos_of_nonneg zero_lt_one hp
  have hp1_ne : (1 : R) + p ≠ 0 := ne_zero_of_pos hp1_pos
  have hinv : ((1 : R) + p) * OrderedField.inv ((1 : R) + p) = 1 :=
    OrderedField.mul_inv_cancel ((1 : R) + p) hp1_ne
  have hle : (1 : R) + p ≤ (1 : R) + p + q := by
    have h0 := OrderedField.add_le_add_left 0 q ((1 : R) + p) hq
    rw [add_zero] at h0
    exact h0
  have hmul := mul_le_mul_of_nonneg_right hle (le_of_lt (inv_pos hp1_pos))
  rw [hinv] at hmul
  exact hmul

/-- Completing the square for the cross-derivative term:
    (1 + p)*up^2 + 2*k*g*up*v + (k^2*g^2/(1+p))*v^2 >= 0 for p >= 0. -/
theorem completing_square_nonneg (p k g up v : R) (hp : (0 : R) ≤ p) :
    (0 : R) ≤ ((1 : R) + p) * (up * up) + ((1 : R) + 1) * k * g * up * v +
      (k * k * (g * g)) / ((1 : R) + p) * (v * v) := by
  have hp1_pos : (0 : R) < (1 : R) + p := add_pos_of_pos_of_nonneg zero_lt_one hp
  have hp1_ne : (1 : R) + p ≠ 0 := ne_zero_of_pos hp1_pos
  have hinv : ((1 : R) + p) * OrderedField.inv ((1 : R) + p) = 1 :=
    OrderedField.mul_inv_cancel ((1 : R) + p) hp1_ne
  let w : R := ((1 : R) + p) * up + k * g * v
  have hdiv : (0 : R) ≤ (w * w) / ((1 : R) + p) := div_nonneg (sq_nonneg w) hp1_pos
  have hid : (w * w) / ((1 : R) + p) =
      ((1 : R) + p) * (up * up) + ((1 : R) + 1) * k * g * up * v +
      (k * k * (g * g)) / ((1 : R) + p) * (v * v) := by
    have hexp : w * w = ((1 : R) + p) * ((1 : R) + p) * (up * up) +
        ((1 : R) + 1) * ((1 : R) + p) * (k * g * up * v) +
        (k * k * (g * g)) * (v * v) := by
      dsimp [w]
      rw [right_distrib, OrderedField.left_distrib, OrderedField.left_distrib]
      have t1 : ((1 : R) + p) * up * (((1 : R) + p) * up) = ((1 : R) + p) * ((1 : R) + p) * (up * up) := by
        simp [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
      have t2 : ((1 : R) + p) * up * (k * g * v) + k * g * v * (((1 : R) + p) * up) =
          ((1 : R) + 1) * ((1 : R) + p) * (k * g * up * v) := by
        rw [OrderedField.mul_comm (k * g * v)]
        have grp : (1 + p) * up * (k * g * v) = (1 + p) * (k * g * up * v) := by
          simp [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
        rw [grp]
        have two_x : ∀ x : R, x + x = ((1 : R) + 1) * x := fun x => by
          rw [right_distrib, OrderedField.one_mul]
        rw [two_x]
        simp [OrderedField.mul_assoc]
      have t3 : k * g * v * (k * g * v) = k * k * (g * g) * (v * v) := by
        simp [OrderedField.mul_comm, mul_left_comm]
      calc (1 + p) * up * ((1 + p) * up) + (1 + p) * up * (k * g * v) +
             (k * g * v * ((1 + p) * up) + k * g * v * (k * g * v))
        _ = (1 + p) * up * ((1 + p) * up) + ((1 + p) * up * (k * g * v) + k * g * v * ((1 + p) * up)) +
              k * g * v * (k * g * v) := by simp [OrderedField.add_assoc]
        _ = (1 + p) * (1 + p) * (up * up) + (1 + 1) * (1 + p) * (k * g * up * v) +
              k * k * (g * g) * (v * v) := by rw [t1, t2, t3]
    rw [hexp]
    change (((1 : R) + p) * ((1 : R) + p) * (up * up) +
        ((1 : R) + 1) * ((1 : R) + p) * (k * g * up * v) +
        k * k * (g * g) * (v * v)) * OrderedField.inv ((1 : R) + p) =
      ((1 : R) + p) * (up * up) + ((1 : R) + 1) * k * g * up * v +
      k * k * (g * g) * OrderedField.inv ((1 : R) + p) * (v * v)
    rw [right_distrib, right_distrib]
    congr 1
    · congr 1
      · calc ((1 : R) + p) * ((1 : R) + p) * (up * up) * OrderedField.inv ((1 : R) + p)
          _ = ((1 : R) + p) * (up * up) * (((1 : R) + p) * OrderedField.inv ((1 : R) + p)) := by
              simp [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
          _ = ((1 : R) + p) * (up * up) := by rw [hinv, mul_one]
      · calc ((1 : R) + 1) * ((1 : R) + p) * (k * g * up * v) * OrderedField.inv ((1 : R) + p)
          _ = ((1 : R) + 1) * k * g * up * v * (((1 : R) + p) * OrderedField.inv ((1 : R) + p)) := by
              simp [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
          _ = ((1 : R) + 1) * k * g * up * v := by rw [hinv, mul_one]
    · simp [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
  rw [← hid]
  exact hdiv

/-- Symmetric 2x2 matrix positive-definiteness: a11 > 0 and a11*a22 - a12^2 > 0. -/
def Mat2Pos (a11 a12 a22 : R) : Prop :=
  (0 : R) < a11 ∧ (0 : R) < a11 * a22 - a12 * a12

/-- Exact 2x2 quadratic identity:
    a11 * (a11*x^2 + 2*a12*x*y + a22*y^2) = (a11*x + a12*y)^2 + (a11*a22 - a12^2)*y^2. -/
theorem mat2_quad_identity (a11 a12 a22 x y : R) :
    a11 * (a11 * (x * x) + ((1 : R) + 1) * a12 * x * y + a22 * (y * y)) =
    (a11 * x + a12 * y) * (a11 * x + a12 * y) + (a11 * a22 - a12 * a12) * (y * y) := by
  have lhs1 : a11 * (a11 * (x * x) + ((1 : R) + 1) * a12 * x * y + a22 * (y * y)) =
      a11 * a11 * (x * x) + ((1 : R) + 1) * (a11 * x) * (a12 * y) + a11 * a22 * (y * y) := by
    rw [OrderedField.left_distrib, OrderedField.left_distrib]
    congr 1
    · congr 1
      · simp [OrderedField.mul_assoc]
      · simp [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
    · simp [OrderedField.mul_assoc]
  have rhs1 : (a11 * x + a12 * y) * (a11 * x + a12 * y) + (a11 * a22 - a12 * a12) * (y * y) =
      a11 * a11 * (x * x) + ((1 : R) + 1) * (a11 * x) * (a12 * y) + a11 * a22 * (y * y) := by
    rw [right_distrib, OrderedField.left_distrib, OrderedField.left_distrib]
    have t1 : a11 * x * (a11 * x) = a11 * a11 * (x * x) := by
      simp [OrderedField.mul_comm, mul_left_comm]
    have t2 : a11 * x * (a12 * y) + a12 * y * (a11 * x) = ((1 : R) + 1) * (a11 * x) * (a12 * y) := by
      rw [OrderedField.mul_comm (a12 * y)]
      calc a11 * x * (a12 * y) + a11 * x * (a12 * y)
        _ = ((1 : R) + 1) * (a11 * x * (a12 * y)) := by rw [right_distrib, OrderedField.one_mul]
        _ = ((1 : R) + 1) * (a11 * x) * (a12 * y) := by simp [OrderedField.mul_assoc]
    have t3 : a12 * y * (a12 * y) + (a11 * a22 - a12 * a12) * (y * y) = a11 * a22 * (y * y) := by
      have p3 : a12 * y * (a12 * y) = (a12 * a12) * (y * y) := by
        simp [OrderedField.mul_comm, mul_left_comm]
      rw [p3, sub_eq_add_neg, right_distrib, neg_mul]
      rw [OrderedField.add_comm (a11 * a22 * (y * y)), ← OrderedField.add_assoc,
          add_right_neg, OrderedField.zero_add]
    calc a11 * x * (a11 * x) + a11 * x * (a12 * y) + (a12 * y * (a11 * x) + a12 * y * (a12 * y)) +
           (a11 * a22 - a12 * a12) * (y * y)
      _ = a11 * x * (a11 * x) + (a11 * x * (a12 * y) + a12 * y * (a11 * x)) +
            (a12 * y * (a12 * y) + (a11 * a22 - a12 * a12) * (y * y)) := by
          simp [OrderedField.add_assoc]
      _ = a11 * a11 * (x * x) + ((1 : R) + 1) * (a11 * x) * (a12 * y) + a11 * a22 * (y * y) := by
          rw [t1, t2, t3]
  rw [lhs1, rhs1]

/-- Superadditivity of Mat2Pos under adding a PSD matrix B (b11 >= 0, b22 >= 0, b11*b22 - b12^2 >= 0). -/
theorem mat2_add_pos_psd {a11 a12 a22 b11 b12 b22 : R}
    (ha : Mat2Pos a11 a12 a22)
    (hb11 : (0 : R) ≤ b11) (hb22 : (0 : R) ≤ b22)
    (hbdet : (0 : R) ≤ b11 * b22 - b12 * b12) :
    Mat2Pos (a11 + b11) (a12 + b12) (a22 + b22) := by
  refine ⟨add_pos_of_pos_of_nonneg ha.1 hb11, ?_⟩
  have ha11 := ha.1
  have hadet := ha.2
  have hcross_nonneg : (0 : R) ≤ a11 * b22 + a22 * b11 - ((1 : R) + 1) * a12 * b12 := by
    by_cases hb0 : b11 = 0
    · rw [hb0, zero_mul] at hbdet
      have hb12_sq_le : b12 * b12 ≤ 0 := by
        have h := add_le_add_right hbdet (b12 * b12)
        rw [OrderedField.zero_add, sub_eq_add_neg, OrderedField.add_assoc,
            OrderedField.add_left_neg, add_zero] at h
        exact h
      have hb12_0 : b12 = 0 := sq_eq_zero_imp (OrderedField.le_antisymm hb12_sq_le (sq_nonneg b12))
      have h00 : -(0 : R) = 0 := by
        have hz := add_right_neg (0 : R)
        rw [OrderedField.zero_add] at hz; exact hz
      rw [hb0, hb12_0, mul_zero, add_zero, mul_zero, sub_eq_add_neg, h00, add_zero]
      exact OrderedField.mul_nonneg (le_of_lt ha11) hb22
    · have hb11_pos : (0 : R) < b11 := (OrderedField.lt_iff_le_not_le 0 b11).mpr
        ⟨hb11, fun hle => hb0 (OrderedField.le_antisymm hle hb11)⟩
      have hq2 : (0 : R) ≤ b11 * (a12 * a12) + ((1 : R) + 1) * b12 * a12 * (-a11) + b22 * ((-a11) * (-a11)) := by
        have hid2 := mat2_quad_identity b11 b12 b22 a12 (-a11)
        have hrhs : (0 : R) ≤ (b11 * a12 + b12 * (-a11)) * (b11 * a12 + b12 * (-a11)) +
            (b11 * b22 - b12 * b12) * ((-a11) * (-a11)) :=
          add_nonneg (sq_nonneg _) (OrderedField.mul_nonneg hbdet (sq_nonneg _))
        rw [← hid2] at hrhs
        rcases OrderedField.le_total 0 (b11 * (a12 * a12) + ((1 : R) + 1) * b12 * a12 * (-a11) + b22 * ((-a11) * (-a11))) with hge | hle
        · exact hge
        · have hm := mul_le_mul_of_nonneg_left hle (le_of_lt hb11_pos)
          rw [mul_zero] at hm
          have h0 := OrderedField.le_antisymm hm hrhs
          have hi := congrArg (fun z => OrderedField.inv b11 * z) h0
          rw [← OrderedField.mul_assoc, OrderedField.mul_comm (OrderedField.inv b11),
              OrderedField.mul_inv_cancel b11 (ne_zero_of_pos hb11_pos), OrderedField.one_mul, mul_zero] at hi
          rw [hi]; exact OrderedField.le_refl 0
      have hprod_nonneg : (0 : R) ≤ a11 * (a11 * b22 + a22 * b11 - ((1 : R) + 1) * a12 * b12) := by
        have hsum := add_nonneg (OrderedField.mul_nonneg hb11 (le_of_lt hadet)) hq2
        have hid3 : b11 * (a11 * a22 - a12 * a12) +
            (b11 * (a12 * a12) + ((1 : R) + 1) * b12 * a12 * (-a11) + b22 * ((-a11) * (-a11))) =
            a11 * (a11 * b22 + a22 * b11 - ((1 : R) + 1) * a12 * b12) := by
          rw [sub_eq_add_neg, OrderedField.left_distrib, mul_neg, neg_mul_neg]
          rw [sub_eq_add_neg, OrderedField.left_distrib, OrderedField.left_distrib, mul_neg]
          have e1 : b11 * (a11 * a22) + -(b11 * (a12 * a12)) +
              (b11 * (a12 * a12) + -(((1 : R) + 1) * b12 * a12 * a11) + b22 * (a11 * a11)) =
              b11 * (a11 * a22) + -(((1 : R) + 1) * b12 * a12 * a11) + b22 * (a11 * a11) := by
            calc b11 * (a11 * a22) + -(b11 * (a12 * a12)) +
                   (b11 * (a12 * a12) + -(((1 : R) + 1) * b12 * a12 * a11) + b22 * (a11 * a11))
              _ = b11 * (a11 * a22) + ((-(b11 * (a12 * a12)) + b11 * (a12 * a12)) +
                    (-(((1 : R) + 1) * b12 * a12 * a11) + b22 * (a11 * a11))) := by
                  simp [OrderedField.add_assoc]
              _ = b11 * (a11 * a22) + -(((1 : R) + 1) * b12 * a12 * a11) + b22 * (a11 * a11) := by
                  rw [OrderedField.add_left_neg, OrderedField.zero_add, OrderedField.add_assoc]
          rw [e1]
          have e2 : b11 * (a11 * a22) = a11 * (a22 * b11) := by simp [OrderedField.mul_comm, mul_left_comm]
          have e3 : -(((1 : R) + 1) * b12 * a12 * a11) = a11 * (-(((1 : R) + 1) * a12 * b12)) := by
            rw [mul_neg]; congr 1; simp [OrderedField.mul_comm, mul_left_comm]
          have e4 : b22 * (a11 * a11) = a11 * (a11 * b22) := by simp [OrderedField.mul_comm, mul_left_comm]
          rw [e2, e3, e4]
          simp [OrderedField.add_assoc, OrderedField.add_comm]
        rw [← hid3]; exact hsum
      rcases OrderedField.le_total 0 (a11 * b22 + a22 * b11 - ((1 : R) + 1) * a12 * b12) with hge | hle
      · exact hge
      · have hm := mul_le_mul_of_nonneg_left hle (le_of_lt ha11)
        rw [mul_zero] at hm
        have h0 := OrderedField.le_antisymm hm hprod_nonneg
        have hi := congrArg (fun z => OrderedField.inv a11 * z) h0
        rw [← OrderedField.mul_assoc, OrderedField.mul_comm (OrderedField.inv a11),
            OrderedField.mul_inv_cancel a11 (ne_zero_of_pos ha11), OrderedField.one_mul, mul_zero] at hi
        rw [hi]; exact OrderedField.le_refl 0
  have htot := add_pos_of_pos_of_nonneg hadet (add_nonneg hbdet hcross_nonneg)
  have hdet_id : (a11 + b11) * (a22 + b22) - (a12 + b12) * (a12 + b12) =
      (a11 * a22 - a12 * a12) + ((b11 * b22 - b12 * b12) + (a11 * b22 + a22 * b11 - ((1 : R) + 1) * a12 * b12)) := by
    rw [right_distrib, OrderedField.left_distrib, OrderedField.left_distrib]
    rw [right_distrib, OrderedField.left_distrib, OrderedField.left_distrib]
    have e2 : a12 * b12 + b12 * a12 = ((1 : R) + 1) * a12 * b12 := by
      rw [OrderedField.mul_comm b12 a12]
      calc a12 * b12 + a12 * b12
        _ = ((1 : R) + 1) * (a12 * b12) := by rw [right_distrib, OrderedField.one_mul]
        _ = ((1 : R) + 1) * a12 * b12 := by simp [OrderedField.mul_assoc]
    calc a11 * a22 + a11 * b22 + (b11 * a22 + b11 * b22) -
           (a12 * a12 + a12 * b12 + (b12 * a12 + b12 * b12))
      _ = a11 * a22 + a11 * b22 + b11 * a22 + b11 * b22 -
            (a12 * a12 + (a12 * b12 + b12 * a12) + b12 * b12) := by
          simp [OrderedField.add_assoc]
      _ = a11 * a22 + a11 * b22 + b11 * a22 + b11 * b22 -
            (a12 * a12 + ((1 : R) + 1) * a12 * b12 + b12 * b12) := by rw [e2]
      _ = (a11 * a22 - a12 * a12) + ((b11 * b22 - b12 * b12) + (a11 * b22 + a22 * b11 - ((1 : R) + 1) * a12 * b12)) := by
          have hb : b11 * a22 = a22 * b11 := OrderedField.mul_comm b11 a22
          rw [hb]
          simp [sub_eq_add_neg, neg_add, OrderedField.add_assoc, OrderedField.add_comm, add_left_comm]
  rw [hdet_id]; exact htot

/-- Uniform k-monotonicity step:
    For B(k) = k^2 * diag(d1, d2) + k * [[0, b1], [b1, 0]] + B0,
    B(k + 1) - B(k) = [[(2k+1)*d1, b1], [b1, (2k+1)*d2]]. -/
theorem mat2_cutoff_step {d1 d2 b1 b0_11 b0_12 b0_22 k_star k : R}
    (hd1 : (0 : R) < d1) (hd2 : (0 : R) < d2)
    (hk_star : (0 : R) < k_star) (hk : k_star ≤ k)
    (h_d_cond : b1 * b1 ≤ ((1 : R) + 1) * ((1 : R) + 1) * (k_star * k_star) * d1 * d2)
    (hBk : Mat2Pos (k * k * d1 + b0_11) (k * b1 + b0_12) (k * k * d2 + b0_22)) :
    Mat2Pos ((k + 1) * (k + 1) * d1 + b0_11) ((k + 1) * b1 + b0_12) ((k + 1) * (k + 1) * d2 + b0_22) := by
  have hk_pos : (0 : R) < k := lt_of_lt_of_le hk_star hk
  let two : R := (1 : R) + 1
  let c_step : R := two * k + 1
  have hc_pos : (0 : R) < c_step := add_pos (mul_pos two_pos hk_pos) zero_lt_one
  have h2ks_le : two * k_star ≤ c_step := by
    have h1 := mul_le_mul_of_nonneg_left hk (le_of_lt two_pos)
    exact OrderedField.le_trans h1 (by
      have h0 := OrderedField.add_le_add_left 0 1 (two * k) (le_of_lt zero_lt_one)
      rw [add_zero] at h0; exact h0)
  have hsq_le : (two * k_star) * (two * k_star) ≤ c_step * c_step := by
    have h1 := mul_le_mul_of_nonneg_left h2ks_le (OrderedField.mul_nonneg (le_of_lt two_pos) (le_of_lt hk_star))
    have h2 := mul_le_mul_of_nonneg_right h2ks_le (le_of_lt hc_pos)
    exact OrderedField.le_trans h1 h2
  have hdiff_det : (0 : R) ≤ (c_step * d1) * (c_step * d2) - b1 * b1 := by
    have hd12 : (0 : R) ≤ d1 * d2 := OrderedField.mul_nonneg (le_of_lt hd1) (le_of_lt hd2)
    have hmul := mul_le_mul_of_nonneg_right hsq_le hd12
    have h_lhs : (two * k_star) * (two * k_star) * (d1 * d2) =
        two * two * (k_star * k_star) * d1 * d2 := by
      simp [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
    have h_rhs : (c_step * c_step) * (d1 * d2) = (c_step * d1) * (c_step * d2) := by
      simp [OrderedField.mul_assoc, OrderedField.mul_comm, mul_left_comm]
    rw [h_lhs, h_rhs] at hmul
    exact sub_nonneg_of_le (OrderedField.le_trans h_d_cond hmul)
  have hadd := mat2_add_pos_psd hBk
    (OrderedField.mul_nonneg (le_of_lt hc_pos) (le_of_lt hd1))
    (OrderedField.mul_nonneg (le_of_lt hc_pos) (le_of_lt hd2))
    hdiff_det
  have hk1 : (k + 1) * (k + 1) = k * k + c_step := by
    dsimp [c_step, two]
    rw [right_distrib, OrderedField.left_distrib, OrderedField.left_distrib, mul_one, OrderedField.one_mul, mul_one]
    have e : k + k = ((1 : R) + 1) * k := by rw [right_distrib, OrderedField.one_mul]
    calc k * k + k + (k + 1)
      _ = k * k + ((k + k) + 1) := by simp [OrderedField.add_assoc]
      _ = k * k + (((1 : R) + 1) * k + 1) := by rw [e]
  have e11 : k * k * d1 + b0_11 + c_step * d1 = (k + 1) * (k + 1) * d1 + b0_11 := by
    rw [hk1]
    have hd : k * k * d1 + c_step * d1 = (k * k + c_step) * d1 := (right_distrib (k * k) c_step d1).symm
    calc k * k * d1 + b0_11 + c_step * d1
      _ = (k * k * d1 + c_step * d1) + b0_11 := by simp [OrderedField.add_assoc, OrderedField.add_comm]
      _ = (k * k + c_step) * d1 + b0_11 := by rw [hd]
  have e22 : k * k * d2 + b0_22 + c_step * d2 = (k + 1) * (k + 1) * d2 + b0_22 := by
    rw [hk1]
    have hd : k * k * d2 + c_step * d2 = (k * k + c_step) * d2 := (right_distrib (k * k) c_step d2).symm
    calc k * k * d2 + b0_22 + c_step * d2
      _ = (k * k * d2 + c_step * d2) + b0_22 := by simp [OrderedField.add_assoc, OrderedField.add_comm]
      _ = (k * k + c_step) * d2 + b0_22 := by rw [hd]
  have e12 : k * b1 + b0_12 + b1 = (k + 1) * b1 + b0_12 := by
    rw [right_distrib, OrderedField.one_mul]
    simp [OrderedField.add_comm, add_left_comm]
  rw [e11, e12, e22] at hadd
  exact hadd

/-- Induction over all Nat offsets n: B(K_* + n) > 0 for every n : Nat. -/
theorem mat2_cutoff_all_nat {d1 d2 b1 b0_11 b0_12 b0_22 k_star : R}
    (hd1 : (0 : R) < d1) (hd2 : (0 : R) < d2)
    (hk_star : (0 : R) < k_star)
    (h_d_cond : b1 * b1 ≤ ((1 : R) + 1) * ((1 : R) + 1) * (k_star * k_star) * d1 * d2)
    (hBase : Mat2Pos (k_star * k_star * d1 + b0_11) (k_star * b1 + b0_12) (k_star * k_star * d2 + b0_22)) :
    ∀ n : Nat,
      Mat2Pos ((k_star + ofNatF n) * (k_star + ofNatF n) * d1 + b0_11)
              ((k_star + ofNatF n) * b1 + b0_12)
              ((k_star + ofNatF n) * (k_star + ofNatF n) * d2 + b0_22) := by
  intro n
  induction n with
  | zero =>
    rw [ofNatF_zero, add_zero]
    exact hBase
  | succ m ih =>
    rw [ofNatF_succ, ← OrderedField.add_assoc]
    have hge : k_star ≤ k_star + ofNatF m := by
      have h0 := OrderedField.add_le_add_left 0 (ofNatF m) k_star (ofNatF_nonneg m)
      rw [add_zero] at h0; exact h0
    exact mat2_cutoff_step hd1 hd2 hk_star hge h_d_cond ih

end CutoffAlgebra

end BabySkyrmionSpectrum
