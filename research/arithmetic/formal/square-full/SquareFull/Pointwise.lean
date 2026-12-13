import SquareFull.Large
import SquareFull.Product
import OAI.NumberTheory.Ostmann.Arithmetic.DivisorGrowth

/-! The two signs are bounded with the same constant. X is a natural height.
The specialization at X = N gives the upper-bound form of Erdős 943. -/
noncomputable section
namespace SquareFull
open Finset Real UniqueFactorizationMonoid

private theorem budget_bound {ε : ℝ} (he : 0 < ε) :
    ∃ B : ℝ, 0 < B ∧ ∀ X : ℕ, 0 < X →
      (budget X : ℝ)^5 ≤ B * (2*(X:ℝ))^(ε/2) := by
  obtain ⟨B,hB,h⟩ := OAI.Ostmann.Arithmetic.divisors_card_pow_le_rpow 5 (ε/4) (by positivity)
  refine ⟨B,hB,?_⟩
  intro X hx
  obtain ⟨k,hk,e⟩ := (Icc 1 ((2*X)^2)).exists_mem_eq_sup
    (nonempty_Icc.mpr (by nlinarith)) (fun k : ℕ => k.divisors.card)
  obtain ⟨hl,hu⟩ := mem_Icc.mp hk
  unfold budget
  rw [e]
  apply (h k hl).trans
  apply mul_le_mul_of_nonneg_left _ hB.le
  convert! Real.rpow_le_rpow (Nat.cast_nonneg (α := ℝ) k)
    (Nat.cast_le.mpr hu) (by positivity : 0 ≤ ε/4) using 1
  push_cast
  rw [← Real.rpow_natCast_mul (by positivity)]
  norm_num
  ring_nf

private lemma finish {T D : ℕ} {B L F Y ε ρ : ℝ}
    (ht : 1 ≤ T) (hb : (T:ℝ)^5 ≤ B * Y^(ε/2)) (hB : 0 < B)
    (hy : 1 ≤ Y) (hf : 1 ≤ F) (hl : 0 < L)
    (hr : 0 < ρ) (hr' : 2*ρ ≤ ε/2) :
    (((T^4 * ⌊L * F * Y^(2*ρ)⌋₊ + D) * T : ℕ) : ℝ) ≤
      B * (L+D) * Y^ε * F := by
  have ht' : (1:ℝ) ≤ T := by exact_mod_cast ht
  have hf' : 1 ≤ F * Y^(2*ρ) := one_le_mul_of_one_le_of_one_le hf
    (Real.one_le_rpow hy (by positivity))
  have hy' : 0 < Y := by linarith
  push_cast
  calc
    _ ≤ ((T:ℝ)^4 * (L * F * Y^(2*ρ)) + D * ((T:ℝ)^4 * (F * Y^(2*ρ)))) * T := by
      gcongr
      · exact Nat.floor_le (by positivity)
      · exact le_mul_of_one_le_right (by positivity)
          (one_le_mul_of_one_le_of_one_le (one_le_pow₀ ht') hf')
    _ = (T:ℝ)^5 * (L+D) * F * Y^(2*ρ) := by ring
    _ ≤ B * Y^(ε/2) * (L+D) * F * Y^(ε/2) := by
      have := zero_lt_one.trans_le hf
      gcongr
    _ = _ := by
      have : Y^(ε/2) * Y^(ε/2) = Y^ε := by rw [← Real.rpow_add hy',add_halves]
      linear_combination B*(L+D)*F*this

/-- Fixed-dimensional form, retaining the radical of the target. -/
theorem radical_bound {m : ℕ} (hm : 0 < m) (V : ProductBound m)
    {ε : ℝ} (he : 0 < ε) :
    ∃ C : ℝ, 0 < C ∧ ∀ (plus : Bool) (N X : ℕ), 0 < N → 0 < X → N ≤ 2*X →
      ((pairs plus N X).card : ℝ) ≤ C * (X:ℝ)^ε * (radical N : ℕ)^((2:ℝ)/m) := by
  let ρ := min (ε/4) (1/2)
  have hr : 0 < ρ := by unfold ρ; positivity
  have hh : ρ < 1 := (min_le_right _ _).trans_lt (by norm_num)
  obtain ⟨D,K,h⟩ := countBound hm V hr hh
  obtain ⟨B,hB,hb⟩ := budget_bound he
  refine ⟨B * (exp (2*|K|)+D) * 2^ε, by positivity, ?_⟩
  intro plus N X hn hx hnx
  apply (Nat.cast_le.mpr (h plus N X hn hx hnx)).trans
  have hy : (1:ℝ) ≤ 2*X := by exact_mod_cast (show 1 ≤ 2*X by omega)
  have hf : (1:ℝ) ≤ (radical N : ℕ)^((2:ℝ)/m) := Real.one_le_rpow
    (by exact_mod_cast rad_pos N) (by positivity)
  have ht : 1 ≤ budget X := le_trans (Nat.succ_pos _) (depth_le hx)
  have fin := finish (D := D) ht (hb X hx) hB hy hf (exp_pos (2*|K|)) hr
    (by unfold ρ; linarith [min_le_left (ε/4) (1/2:ℝ)])
  apply fin.trans
  rw [Real.mul_rpow (by norm_num) (by positivity)]
  exact le_of_eq (by ring)

/-- Uniform subpower bound for either prescribed sum or bounded difference. -/
theorem pointwise {ε : ℝ} (he : 0 < ε) :
    ∃ C : ℝ, 0 < C ∧ ∀ (plus : Bool) (N X : ℕ), 0 < N → 0 < X → N ≤ 2*X →
      ((pairs plus N X).card : ℝ) ≤ C * (X:ℝ)^ε := by
  obtain ⟨m,hm⟩ := exists_nat_gt (4/ε)
  have mp : 0 < (m:ℝ) := lt_trans (by positivity) hm
  have e : (2:ℝ)/m ≤ ε/2 := by
    rw [div_le_iff₀ mp]
    linarith [(div_lt_iff₀ he).mp hm]
  obtain ⟨C,hC,h⟩ := radical_bound (Nat.cast_pos.mp mp) (product m) (half_pos he)
  refine ⟨C*2^(ε/2), by positivity, ?_⟩
  intro plus N X hn hx hnx
  apply (h plus N X hn hx hnx).trans
  have hr := Nat.radical_le_self_iff.mpr hn.ne'
  have hu : (radical N : ℕ) ≤ 2*X := hr.trans hnx
  have h1 : (1:ℝ) ≤ 2*X := by exact_mod_cast (show 1 ≤ 2*X by omega)
  have b : ((radical N : ℕ):ℝ)^((2:ℝ)/m) ≤ (2*(X:ℝ))^(ε/2) := by
    apply le_trans _ (Real.rpow_le_rpow_of_exponent_le h1 e)
    exact Real.rpow_le_rpow (by positivity) (by exact_mod_cast hu) (by positivity)
  apply (mul_le_mul_of_nonneg_left b (by positivity : 0 ≤ C*(X:ℝ)^(ε/2))).trans
  rw [Real.mul_rpow (by norm_num) (by positivity)]
  have heq : (X:ℝ)^(ε/2) * (X:ℝ)^(ε/2) = (X:ℝ)^ε := by
    rw [← Real.rpow_add (by positivity), add_halves]
  exact le_of_eq (by linear_combination C * 2^(ε/2) * heq)

/-- The upper-bound reading of problem 943 for ordered positive summands. -/
theorem erdos943 {ε : ℝ} (he : 0 < ε) :
    ∃ C : ℝ, 0 < C ∧ ∀ N : ℕ, 0 < N →
      ((pairs true N N).card : ℝ) ≤ C * (N:ℝ)^ε := by
  obtain ⟨C,hC,h⟩ := pointwise he
  exact ⟨C,hC,fun N hn => h true N N hn hn (by omega)⟩

end SquareFull
