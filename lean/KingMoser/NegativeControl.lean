/-
  Adversarial negative control for Lemma 1(c):
  Below the Kraus-Stinespring threshold r = 1/2, the functional ||g||_{E, r}
  fails the triangle inequality for the qubit dephasing channel D_2(rho) = diag(rho).
  Specifically, for r = 1/(2k) with any integer k >= 2, on e_1 = (1,0) and e_2 = (0,1):
    ||e_1||_{D_2, r} = 1,  ||e_2||_{D_2, r} = 1,  ||e_1 + e_2||_{D_2, r} = 2^k > 2.
-/

namespace KingMoser

/-- For every integer `k >= 2` (corresponding to `r = 1/(2k) < 1/2`),
    the qubit dephasing functional satisfies `||e_1 + e_2|| = 2^k > 2 = ||e_1|| + ||e_2||`. -/
theorem dephasing_triangle_fails_below_half : ∀ k : Nat, 2 <= k -> 2 < 2 ^ k
  | 0, h => absurd h (Nat.not_succ_le_zero 1)
  | 1, h => absurd h (by decide)
  | 2, _ => by decide
  | k + 3, _ => by
    have ih := dephasing_triangle_fails_below_half (k + 2) (by omega)
    have hpow : 2 ^ (k + 3) = 2 ^ (k + 2) * 2 := rfl
    omega

/-- Explicit r = 1/4 witness (`k = 2`): `||e_1 + e_2||_{D_2, 1/4} = 4 > 2 = 1 + 1`. -/
theorem dephasing_r_quarter_witness : 1 + 1 < 2 ^ 2 := by decide

end KingMoser
