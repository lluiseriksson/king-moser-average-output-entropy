/-
  Algebraic core of the single-crossing reverse-Jensen inequality (Lemma 2(a)).
  Pure Init-only Lean 4 formalization with zero external dependencies.
-/

namespace KingMoser

/-- Exact monotonicity of `Nat` powers: `a <= b -> a^p <= b^p`. -/
theorem nat_pow_le_pow_left {a b : Nat} (h : a <= b) : ∀ p : Nat, a ^ p <= b ^ p
  | 0 => Nat.le_refl 1
  | p + 1 =>
    have ih := nat_pow_le_pow_left h p
    Nat.mul_le_mul ih h

/-- Exact integer power monotonicity for nonnegative integers. -/
theorem int_pow_le_pow_of_nonneg {a b : Int} (ha : 0 <= a) (hab : a <= b) (p : Nat) :
    a ^ p <= b ^ p := by
  have hb : 0 <= b := Int.le_trans ha hab
  cases a with
  | ofNat na =>
    cases b with
    | ofNat nb =>
      have hnat : na <= nb := Int.ofNat_le.mp hab
      have hp : na ^ p <= nb ^ p := nat_pow_le_pow_left hnat p
      simpa using Int.ofNat_le.mpr hp
    | negSucc nb =>
      exact False.elim (Int.not_le_of_gt (Int.negSucc_lt_zero nb) hb)
  | negSucc na =>
    exact False.elim (Int.not_le_of_gt (Int.negSucc_lt_zero na) ha)

/-- Exact sign-pairing lemma for the single-crossing kernel:
    If `0 <= t`, `0 <= t0`, and `d` has the Latala-Oleszkiewicz crossing sign
    (`t <= t0 -> 0 <= d` and `t0 <= t -> d <= 0`), then `(t0^p - t^p) * d >= 0`. -/
theorem single_crossing_kernel_nonneg
    {t t0 d : Int} {p : Nat}
    (ht : 0 <= t) (ht0 : 0 <= t0)
    (hlo : t <= t0 -> 0 <= d)
    (hhi : t0 <= t -> d <= 0) :
    0 <= (t0 ^ p - t ^ p) * d := by
  by_cases h : t <= t0
  · have hd : 0 <= d := hlo h
    have hp : t ^ p <= t0 ^ p := int_pow_le_pow_of_nonneg ht h p
    have hdiff : 0 <= t0 ^ p - t ^ p := Int.sub_nonneg.mpr hp
    exact Int.mul_nonneg hdiff hd
  · have hge : t0 <= t := Int.le_of_lt (Int.lt_of_not_ge h)
    have hd : d <= 0 := hhi hge
    have hp : t0 ^ p <= t ^ p := int_pow_le_pow_of_nonneg ht0 hge p
    have h1 : 0 <= t ^ p - t0 ^ p := Int.sub_nonneg.mpr hp
    have h2 : 0 <= -d := Int.neg_nonneg_of_nonpos hd
    have hprod : 0 <= (t ^ p - t0 ^ p) * (-d) := Int.mul_nonneg h1 h2
    have heq : (t ^ p - t0 ^ p) * (-d) = (t0 ^ p - t ^ p) * d := by
      have hneg : -(t0 ^ p - t ^ p) = t ^ p - t0 ^ p := by omega
      rw [← hneg, Int.neg_mul, Int.mul_neg, Int.neg_neg]
    rwa [heq] at hprod

/-- Discrete quadrature / Riemann-sum preservation of nonnegativity for any
    nonnegatively weighted finite sum of single-crossing terms. -/
def weightedCrossingSum (t0 : Int) (p : Nat) : List (Int × Int × Int) -> Int
  | [] => 0
  | (w, t, d) :: rest => w * ((t0 ^ p - t ^ p) * d) + weightedCrossingSum t0 p rest

theorem weightedCrossingSum_nonneg
    (t0 : Int) (p : Nat) (ht0 : 0 <= t0)
    (pts : List (Int × Int × Int))
    (hpts : ∀ entry ∈ pts,
      0 <= entry.1 ∧ 0 <= entry.2.1 ∧
      (entry.2.1 <= t0 -> 0 <= entry.2.2) ∧
      (t0 <= entry.2.1 -> entry.2.2 <= 0)) :
    0 <= weightedCrossingSum t0 p pts := by
  induction pts with
  | nil => exact Int.le_refl 0
  | cons hd tl ih =>
    rcases hd with ⟨w, t, d⟩
    have hmem : (w, t, d) ∈ (w, t, d) :: tl := List.Mem.head tl
    rcases hpts (w, t, d) hmem with ⟨hw, ht, hlo, hhi⟩
    have hterm : 0 <= (t0 ^ p - t ^ p) * d :=
      single_crossing_kernel_nonneg ht ht0 hlo hhi
    have hwterm : 0 <= w * ((t0 ^ p - t ^ p) * d) := Int.mul_nonneg hw hterm
    have htail : 0 <= weightedCrossingSum t0 p tl :=
      ih (fun e he => hpts e (List.Mem.tail _ he))
    exact Int.add_nonneg hwterm htail

end KingMoser
