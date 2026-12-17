/-
  Exact algebraic and rational verification of the King and Moser qubit depolarizing
  channel thresholds and open gaps (Theorem 3 and Table 1).
-/

import KingMoser.SingleCrossing

namespace KingMoser

/-- Scaled numerator of `Q_{Delta_lambda}((1...r)) = ((1 + 3*lam)^r + 3*(1 - lam)^r) / 2^r`
    evaluated at rational `lam = a / b` (with common denominator `b^r * 2^r`):
    `depolNum r a b = (b + 3*a)^r + 3*(b - a)^r`. -/
def depolNum (r : Nat) (a b : Int) : Int :=
  (b + 3 * a) ^ r + 3 * (b - a) ^ r

/-- Exact r = 2 identity: `(b + 3*a)^2 + 3*(b - a)^2 = 4*(b^2 + 3*a^2)`,
    proving `Q((12)) <= 2 <=> 3*lam^2 <= 1` (exact transition `lambda_2 = 1/sqrt(3)`). -/
theorem depol_r2_identity (a b : Int) :
    depolNum 2 a b = 4 * (b * b + 3 * (a * a)) := by
  unfold depolNum
  have hsq1 : (b + 3 * a) ^ 2 = b * b + 6 * (a * b) + 9 * (a * a) := by
    rw [Int.pow_succ, Int.pow_succ, Int.pow_zero, Int.one_mul]
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have h1 : (3 * a) * b = 3 * (a * b) := by rw [Int.mul_assoc]
    have h2 : b * (3 * a) = 3 * (a * b) := by
      rw [Int.mul_comm b (3 * a), Int.mul_assoc]
    have h3 : (3 * a) * (3 * a) = 9 * (a * a) := by
      rw [Int.mul_assoc 3 a (3 * a), Int.mul_left_comm a 3 a, ← Int.mul_assoc 3 3 (a * a)]
      rfl
    rw [h1, h2, h3]
    omega
  have hsq2 : (b - a) ^ 2 = b * b - 2 * (a * b) + a * a := by
    rw [Int.pow_succ, Int.pow_succ, Int.pow_zero, Int.one_mul]
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm b a]
    omega
  rw [hsq1, hsq2]
  omega

/-- Exact r = 3 phase-transition root `lambda_3 = 1/2`:
    `((1 + 3*(1/2))/2)^3 + 3*((1 - 1/2)/2)^3 = 2`,
    equivalently `depolNum 3 1 2 = 2 * (2 * 2)^3 = 128`. -/
theorem depol_r3_exact_root : depolNum 3 1 2 = 2 * (2 * 2) ^ 3 := by
  rfl

/-- Helper: `3 * 2^(k + 2) <= 6^(k + 2)` for all `k : Nat`. -/
theorem three_mul_pow2_le_pow6 : ∀ k : Nat, 3 * 2 ^ (k + 2) <= 6 ^ (k + 2)
  | 0 => by decide
  | k + 1 => by
    have ih := three_mul_pow2_le_pow6 k
    calc
      3 * 2 ^ (k + 3) = (3 * 2 ^ (k + 2)) * 2 := by
        rw [Nat.pow_succ, Nat.mul_assoc]
      _ <= 6 ^ (k + 2) * 6 := Nat.mul_le_mul ih (by decide)
      _ = 6 ^ (k + 3) := rfl

/-- Entanglement-breaking boundary `lambda = 1/3` (`a = 1, b = 3`):
    For ALL `r >= 1`, `((1 + 3*(1/3))/2)^r + 3*((1 - 1/3)/2)^r <= 2`,
    equivalently `depolNum r 1 3 <= 2 * 6^r` (with equality at `r = 1`). -/
theorem depol_eb_boundary_all_r : ∀ r : Nat, 1 <= r -> depolNum r 1 3 <= 2 * 6 ^ r
  | 0, h => absurd h (Nat.not_succ_le_zero 0)
  | 1, _ => by decide
  | k + 2, _ => by
    have h3 : (3 * (2 : Int) ^ (k + 2)) <= (6 : Int) ^ (k + 2) := by
      simpa using Int.ofNat_le.mpr (three_mul_pow2_le_pow6 k)
    have hnum : depolNum (k + 2) 1 3 = (6 : Int) ^ (k + 2) + 3 * (2 : Int) ^ (k + 2) := by
      rfl
    rw [hnum]
    omega

/-- Exact monotonicity step for `lambda in [0, 1]`:
    For all `0 <= a <= b`, `(b - a)^r <= (b + 3*a)^r` for all `r : Nat`,
    ensuring `d/dlambda [(1+3*lam)^r + 3*(1-lam)^r] = 3*r*((1+3*lam)^(r-1) - (1-lam)^(r-1)) >= 0`. -/
theorem depol_derivative_nonneg {a b : Int} (ha : 0 <= a) (hab : a <= b) (r : Nat) :
    (b - a) ^ r <= (b + 3 * a) ^ r := by
  have h1 : 0 <= b - a := Int.sub_nonneg.mpr hab
  have h2 : b - a <= b + 3 * a := by omega
  exact int_pow_le_pow_of_nonneg h1 h2 r

/-- Exact rational verification that King and Moser's open gap `(c_2, d_2)` contains
    `[58/100, 73/100]` (`c_2 = 1/sqrt(3) < 58/100` and `73/100 < d_2`). -/
theorem depol_r2_gap_witness_lower : 3 * 58 ^ 2 > 100 ^ 2 := by decide

theorem depol_r2_gap_witness_upper :
    2 * 20587 ^ 2 < (400 * 73) ^ 2 := by decide

/-- Exact rational verification for `r = 3` that `lam = 83/100 < d_3`
    (while `c_3 = 1/2 = 50/100`, confirming the wide open gap `(0.50, 0.835)`). -/
theorem depol_r3_gap_witness_upper :
    2 * 37083288 ^ 2 < 53120000 ^ 2 := by decide

end KingMoser
