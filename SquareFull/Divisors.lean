module

public import Mathlib.NumberTheory.Divisors
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
public import Mathlib.Tactic

/-!
For the fifth power of the divisor count, use Bernoulli's inequality at
each prime. A fixed extra factor is needed only below a fixed threshold.
This replaces the Ostmann import of the previous development.
-/

public section
namespace SquareFull
open Finset Filter Real

private lemma prime_cost {x C : ℝ} (hx : 1 ≤ x) (hC : 1 ≤ C) (h : 1 ≤ C * (x - 1))
    (e : ℕ) : (e : ℝ) + 1 ≤ C * x ^ e := by
  have v := mul_le_mul_of_nonneg_left (one_add_mul_sub_le_pow (by linarith : -1 ≤ x) e)
    (by linarith : 0 ≤ C)
  apply le_trans _ v
  linarith [mul_le_mul_of_nonneg_left h (Nat.cast_nonneg (α := ℝ) e)]

/-- The fifth power of the divisor count is bounded by every positive power
of the argument up to a constant depending only on that power. -/
theorem tau_fifth (ε : ℝ) (he : 0 < ε) :
    ∃ B : ℝ, 0 < B ∧ ∀ n : ℕ, 0 < n →
      (n.divisors.card : ℝ)^5 ≤ B * (n : ℝ)^ε := by
  let δ := ε / 5
  have hd : 0 < δ := by unfold δ; positivity
  let C := max 1 (((2 : ℝ)^δ - 1)⁻¹)
  have hc : 1 ≤ C := le_max_left _ _
  have hlim : Tendsto (fun p : ℕ => (p : ℝ)^δ) atTop atTop :=
    (tendsto_rpow_atTop hd).comp tendsto_natCast_atTop_atTop
  obtain ⟨P,hP⟩ := eventually_atTop.mp (hlim.eventually_ge_atTop 2)
  refine ⟨(C^P)^5, pow_pos (pow_pos (by linarith) _) _, fun n hn => ?_⟩
  let cost := fun p : ℕ => if p < P then C else (1 : ℝ)
  have bound : ∀ p ∈ n.primeFactors, (n.factorization p : ℝ) + 1 ≤
      cost p * ((p : ℝ)^δ)^(n.factorization p) := by
    intro p hp
    have low := Real.rpow_le_rpow (by norm_num : (0 : ℝ) ≤ 2)
      (by exact_mod_cast (Nat.prime_of_mem_primeFactors hp).two_le : (2 : ℝ) ≤ p) hd.le
    have pos := Real.one_lt_rpow (by norm_num : (1 : ℝ) < 2) hd
    apply prime_cost (by linarith)
    · unfold cost; split <;> simp [hc]
    · unfold cost
      split
      · have key : ((2 : ℝ)^δ - 1)⁻¹ ≤ C := le_max_right _ _
        have step := (inv_le_iff_one_le_mul₀ (by linarith : 0 < (2 : ℝ)^δ - 1)).mp key
        nlinarith
      · rename_i h
        linarith [hP p (le_of_not_gt h)]
  have total : ∏ p ∈ n.primeFactors, cost p ≤ C^P := by
    unfold cost
    rw [← prod_filter, prod_const]
    apply pow_le_pow_right₀ hc
    exact (card_le_card (show {p ∈ n.primeFactors | p < P} ⊆ range P from
      fun _ h => mem_range.mpr (mem_filter.mp h).2)).trans (card_range P).le
  have prod : ∏ p ∈ n.primeFactors, ((p : ℝ)^δ)^(n.factorization p) = (n : ℝ)^δ := by
    simp_rw [Real.rpow_pow_comm (Nat.cast_nonneg _) δ]
    rw [Real.finsetProd_rpow _ _ (by intros; positivity)]
    congr 1
    exact_mod_cast (Nat.prod_primeFactors_pow_factorization hn.ne').symm
  have main : (n.divisors.card : ℝ) ≤ C^P * (n : ℝ)^δ := by
    rw [Nat.card_divisors hn.ne']
    push_cast
    refine (prod_le_prod₀ (fun p _ => by positivity) bound).trans ?_
    rw [prod_mul_distrib, prod]
    exact mul_le_mul_of_nonneg_right total (by positivity)
  have raised := pow_le_pow_left₀ (Nat.cast_nonneg _) main 5
  rw [mul_pow, ← Real.rpow_mul_natCast (Nat.cast_nonneg _),
    show δ * (↑(5 : ℕ) : ℝ) = ε by unfold δ; norm_num] at raised
  exact raised

end SquareFull
