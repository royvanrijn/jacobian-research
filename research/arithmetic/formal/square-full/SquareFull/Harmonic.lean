import SquareFull.Transfer
import Mathlib.NumberTheory.Harmonic.Bounds
import Mathlib.Analysis.Convex.SpecificFunctions.Basic

/-! A leading term for the unrestricted count from a truncated conic estimate. -/
noncomputable section
namespace SquareFull
open Finset Real

private lemma powerStep {k : ℕ} (hk : 1 ≤ k) :
    1 / (k:ℝ)^((7:ℝ)/8) ≤
      8 * ((k:ℝ)^((1:ℝ)/8) - ((k-1:ℕ):ℝ)^((1:ℝ)/8)) := by
  have h : (1:ℝ) ≤ k := by exact_mod_cast hk
  have hp := zero_lt_one.trans_le h
  have hv := rpow_one_add_le_one_add_mul_self
    (show -1 ≤ -(1/(k:ℝ)) from neg_le_neg ((div_le_iff₀ hp).mpr (by linarith)))
    (by norm_num : (0:ℝ) ≤ 1/8) (by norm_num)
  have he : (((k-1:ℕ):ℝ))^((1:ℝ)/8) ≤
      (k:ℝ)^((1:ℝ)/8) * (1 + 1/8 * -(1/k)) := by
    apply le_trans _ (mul_le_mul_of_nonneg_left hv (Real.rpow_nonneg (Nat.cast_nonneg k) _))
    rw [← Real.mul_rpow hp.le (by linarith [((div_le_iff₀ hp).mpr
      (show (1:ℝ) ≤ 1*k by linarith))]),Nat.cast_sub hk,Nat.cast_one]
    exact le_of_eq (by congr 1; field_simp; ring)
  have hz : (k:ℝ)^((1:ℝ)/8) * (1/k) = 1/(k:ℝ)^((7:ℝ)/8) := by
    rw [mul_one_div, ← Real.rpow_sub_one hp.ne',show (1:ℝ)/8-1 = -(7/8) by norm_num,
      Real.rpow_neg hp.le,one_div]
  linarith

private lemma sumPower (n : ℕ) :
    (∑ k ∈ Icc 1 n, 1 / (k:ℝ)^((7:ℝ)/8)) ≤ 8*(n:ℝ)^((1:ℝ)/8) := by
  apply (sum_le_sum (s := Icc 1 n) fun k hk => powerStep (mem_Icc.mp hk).1).trans
  rw [← mul_sum, show Icc 1 n = Ico 1 (n+1) by ext; simp, sum_Ico_eq_sum_range, Nat.add_sub_cancel]
  have e := sum_range_sub (fun k : ℕ => (k:ℝ)^((1:ℝ)/8)) n
  simp only [add_comm 1, Nat.add_sub_cancel]
  rw [e,Nat.cast_zero,Real.zero_rpow (by norm_num),sub_zero]

private lemma sqrt_floor_error {X k : ℕ} (hk : 0 < k) :
    |√((X/k^2:ℕ):ℝ) - √(X:ℝ)/(k:ℝ)| ≤ 1 := by
  have p := pow_pos hk 2
  have y : √(X:ℝ)/(k:ℝ) = √((X:ℝ)/(k^2:ℕ)) := by
    rw [Real.sqrt_div (by positivity),Nat.cast_pow,Real.sqrt_sq (by positivity)]
  have l := Real.sqrt_le_sqrt (Nat.cast_div_le (α := ℝ) (m := X) (n := k^2))
  have u : (X:ℝ)/(k^2:ℕ) < ((X/k^2:ℕ):ℝ)+1 := by
    rw [div_lt_iff₀ (Nat.cast_pos.mpr p)]
    exact_mod_cast (show X < (X/k^2+1)*k^2 by
      by_contra! h
      have := (Nat.le_div_iff_mul_le p).mpr h
      omega)
  rw [y,abs_sub_comm,abs_of_nonneg (sub_nonneg.mpr l),sub_le_iff_le_add]
  apply (Real.sqrt_le_left (by positivity)).mpr
  nlinarith [Real.sq_sqrt (Nat.cast_nonneg (α := ℝ) (X/k^2)),
    Real.sqrt_nonneg ((X/k^2:ℕ):ℝ)]

private lemma shortSum {X : ℕ} (hx : 0 < X) :
    (triples X).card = ∑ k ∈ Icc 1 ⌊√(X:ℝ)⌋₊, (primitiveRoots (X/k^2)).card := by
  rw [unrestricted]
  symm
  apply sum_subset
  · intro k hk
    obtain ⟨hl,hu⟩ := mem_Icc.mp hk
    have hu' := (Nat.le_floor_iff (by positivity)).mp hu
    have h : (X:ℝ) ≥ 1 := by exact_mod_cast hx
    exact mem_Icc.mpr ⟨hl,Nat.cast_le.mp (hu'.trans ((Real.sqrt_le_left (by positivity)).mpr
      (by nlinarith)))⟩
  intro k hk hbad
  have hh : X < k^2 := by
    by_contra! h
    exact hbad (mem_Icc.mpr ⟨(mem_Icc.mp hk).1,
      Nat.le_floor (Real.le_sqrt_of_sq_le (by exact_mod_cast h))⟩)
  rw [Nat.div_eq_of_lt hh]
  apply card_eq_zero.mpr
  apply eq_empty_of_forall_notMem
  intro p h
  obtain ⟨_,_,a,b⟩ := mem_triples.mp (mem_filter.mp h).1
  exact (not_lt_of_ge b) a.1

private lemma scaledError {B C : ℝ} (hb : 0 < B)
    (bound : ∀ n : ℕ, 0 < n →
      |((primitiveRoots n).card:ℝ) - C*√(n:ℝ)| ≤ B*(n:ℝ)^((7:ℝ)/16))
    {X k : ℕ} (hk : k ∈ Icc 1 ⌊√(X:ℝ)⌋₊) :
    |((primitiveRoots (X/k^2)).card:ℝ) - C*√(X:ℝ)*(k:ℝ)⁻¹| ≤
      B*(X:ℝ)^((7:ℝ)/16) * (1/(k:ℝ)^((7:ℝ)/8)) + |C| := by
  obtain ⟨hp,hl⟩ := mem_Icc.mp hk
  have l := (Nat.le_floor_iff (by positivity)).mp hl
  have le : k^2 ≤ X := by
    have e : (k:ℝ)^2 ≤ X := by
      exact (pow_le_pow_left₀ (by positivity) l 2).trans_eq (Real.sq_sqrt (by positivity))
    exact_mod_cast e
  have hi := bound _ (Nat.div_pos le (pow_pos hp _))
  apply (abs_sub_le _ (C*√((X/k^2:ℕ):ℝ)) _).trans
  apply add_le_add
  · apply hi.trans
    have up := Real.rpow_le_rpow (by positivity)
      (Nat.cast_div_le (α := ℝ) (m := X) (n := k^2)) (show (0:ℝ) ≤ 7/16 by norm_num)
    apply (mul_le_mul_of_nonneg_left up hb.le).trans
    rw [Real.div_rpow (by positivity) (by positivity),Nat.cast_pow,
      ← Real.rpow_natCast_mul (by positivity),Nat.cast_ofNat,
      show (2:ℝ)*(7/16)=7/8 by norm_num]
    exact le_of_eq (by ring)
  · rw [mul_assoc, ← div_eq_mul_inv, ← mul_sub, abs_mul]
    exact mul_le_of_le_one_right (abs_nonneg _) (sqrt_floor_error hp)

/-- Leading logarithmic term with O(√X) remainder from the estimate below
the cube cutoff. This leaves the coefficient of √X undetermined. -/
theorem leadingA {C : ℝ} (h : TruncatedEstimate primitiveRoots C) :
    ∃ D : ℝ, 0 < D ∧ ∀ X : ℕ, 0 < X →
      |((triples X).card:ℝ) - C/2 * √(X:ℝ) * log X| ≤ D * √(X:ℝ) := by
  obtain ⟨B,hb,b⟩ := removeCutoff (s := primitiveRoots) (fun _ => filter_subset _ _)
    h (1/112) (by norm_num)
  rw [show (3:ℝ)/7+1/112=7/16 by norm_num] at b
  refine ⟨8*B+2*|C|, by positivity, ?_⟩
  intro X hx
  let R := √(X:ℝ)
  let n := ⌊R⌋₊
  have hs : (1:ℝ) ≤ R := Real.one_le_sqrt.mpr (by exact_mod_cast hx)
  have hn : (n:ℝ) ≤ R := Nat.floor_le (by linarith)
  have ha : |((triples X).card:ℝ) - C*R*harmonic n| ≤ (8*B+|C|)*R := by
    rw [shortSum hx,Nat.cast_sum,harmonic_eq_sum_Icc,Rat.cast_sum,mul_sum]
    simp only [Rat.cast_inv,Rat.cast_natCast]
    rw [← sum_sub_distrib]
    apply (abs_sum_le_sum_abs _ _).trans
    apply (sum_le_sum (fun k hk => scaledError hb b (X := X) hk)).trans
    rw [sum_add_distrib,← mul_sum,sum_const,nsmul_eq_mul,Nat.card_Icc,Nat.add_sub_cancel]
    have ep : (X:ℝ)^((7:ℝ)/16) * R^((1:ℝ)/8) = R := by
      unfold R
      rw [Real.sqrt_eq_rpow, ← Real.rpow_mul (by positivity),← Real.rpow_add (by positivity)]
      norm_num
    have bp := (sumPower n).trans (mul_le_mul_of_nonneg_left
      (Real.rpow_le_rpow (by positivity) hn (by norm_num : (0:ℝ) ≤ 1/8)) (by norm_num))
    linarith only [mul_le_mul_of_nonneg_left bp (by positivity : 0 ≤ B*(X:ℝ)^((7:ℝ)/16)),
      mul_le_mul_of_nonneg_right hn (abs_nonneg C),congrArg (8*B * ·) ep]
  have hl : |(harmonic n:ℝ) - log R| ≤ 1 := by
    have h1 : log R ≤ harmonic n := log_le_harmonic_floor _ (by linarith)
    have h2 : (harmonic n:ℝ) ≤ 1+log R := harmonic_floor_le_one_add_log _ hs
    exact abs_le.mpr ⟨by linarith,by linarith⟩
  have hl' : log R = log X/2 := Real.log_sqrt (by positivity)
  have h2 : |C*R*harmonic n - C/2 * R * log X| ≤ |C| * R := by
    rw [show C/2*R*log X = C*R*log R by rw [hl'];ring, ← mul_sub, abs_mul, abs_mul,
      abs_of_pos (zero_lt_one.trans_le hs)]
    exact mul_le_of_le_one_right (by have := zero_lt_one.trans_le hs; positivity) hl
  apply (abs_sub_le _ (C*R*harmonic n) _).trans
  change _ ≤ (8*B+2*|C|)*R
  linarith

end SquareFull
