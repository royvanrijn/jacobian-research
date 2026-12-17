/-
Erdős #366 with a square successor: the deduction from explicit hypotheses.

The statement `(2).Full n ∧ (3).Full (n + 1)` is that of `Erdos366.erdos_366` in
Formal Conjectures (commit dafc97c4).  We prove that no such `n > 0` has `n + 1` a
perfect square.  The inputs (`Inputs`) are three cases of Theorem 15.3 of the
powerful-progressions manuscript at D = 1 and the outcomes of three finite searches:

* `thm15_3f` : Theorem 15.3 on the interval b = √3 for centers divisible by 4;
* `thm15_3`  : the same for odd centers;
* `thm15_3s` : the same for odd centers on the interval b = b* = 1 + √(5/8);
* `step`     : Proposition 16.1 at step one (OpenAI's step-one search);
* `fourth`   : no `x ^ 4 - 1` with `2 ≤ x ≤ 51 · 10^18` is powerful;
* `search`   : no odd powerful non-square `N` with `N * s(N)^3 < 5 * 2^129` has
               `N ^ 2 - 1` powerful (the odd-center lattice search).

Theorem 1.1 at step one, which is `Erdos364.erdos_364`, is derived here from `thm15_3f`
and `step` as in the manuscript's proofs of Theorems 15.4 and 1.1.  Theorem 1.2(ii) is not
used: odd square centers `N = x^2` are bounded by `thm15_3s`, which gives
`x < 5.03 · 10^19`, inside the range of `fourth`.  All three numerical steps are proved
here.  The conclusions are stated in the exact form of the Formal Conjectures statements
`erdos_364`, `erdos_366` (square successors), `erdos_137` (width three) and
`erdos_366.variants.weaker` (square successors).
Check with `lake env lean` inside a Formal Conjectures checkout at dafc97c4.
-/
import FormalConjecturesForMathlib.Data.Nat.Full
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Data.Nat.Factorization.Basic
import Mathlib.Tactic

namespace Erdos366Square

open Real

/-- Product of the primes dividing `m` exactly once (`P(m)` in the manuscript). -/
noncomputable def simplePart (m : ℕ) : ℕ :=
  ∏ p ∈ m.primeFactors.filter (fun p => m.factorization p = 1), p

/-- Product of the primes of odd exponent in `m` (the squarefree `s` with `m = r^2 s^3`). -/
noncomputable def oddKernel (m : ℕ) : ℕ :=
  ∏ p ∈ m.primeFactors.filter (fun p => Odd (m.factorization p)), p

/-- `T(m)`: product of the primes with `p^3 ∣ m`. -/
noncomputable def cubePart (m : ℕ) : ℕ :=
  ∏ p ∈ m.primeFactors.filter (fun p => 3 ≤ m.factorization p), p

/-- `E₊(m)`: product of `p^(e-3)` over `p^e ∥ m` with `e ≥ 4`. -/
noncomputable def extraPart (m : ℕ) : ℕ :=
  ∏ p ∈ m.primeFactors.filter (fun p => 4 ≤ m.factorization p), p ^ (m.factorization p - 3)

/-- Definition 15.2: `W_*(m) = m T(m)^3.09 E₊(m)^1.801`. -/
noncomputable def Wstar (m : ℕ) : ℝ :=
  (m : ℝ) * (cubePart m : ℝ) ^ (3.09 : ℝ) * (extraPart m : ℝ) ^ (1.801 : ℝ)

/-- The constants of (15.1) on the interval with `b = √3`. -/
noncomputable def bb : ℝ := Real.sqrt 3
noncomputable def Y : ℝ := 2 - 2 / bb
noncomputable def R : ℝ := 8 * bb / 3 - 1 / bb
noncomputable def A : ℝ := Y - R / 6
noncomputable def A0 : ℝ := A

/-- Theorem 15.3 at `b = √3` and `D = 1` for an odd center (column `2 ∤ D`, `v₂(N) = 0`). -/
def Thm15_3Odd : Prop :=
  ∀ N : ℕ, 1 < N → Odd N →
    A * Real.log N + A0 * Real.log (Wstar N / N) <
      15.625 + Y * Real.log (simplePart N) + R / 2 * Real.log (simplePart (N ^ 2 - 1))

/-- The constants of (15.1) on the interval with `b = b* = 1 + √(5/8)`. -/
noncomputable def bs : ℝ := 1 + Real.sqrt (5 / 8)
noncomputable def Ys : ℝ := 2 - 2 / bs
noncomputable def Rs : ℝ := 8 * bs / 3 - 1 / bs
noncomputable def As : ℝ := Ys - Rs / 6

/-- Theorem 15.3 at `b = b*` and `D = 1` for an odd center (column `2 ∤ D`, `v₂(N) = 0`). -/
def Thm15_3OddStar : Prop :=
  ∀ N : ℕ, 1 < N → Odd N →
    As * Real.log N + A0 * Real.log (Wstar N / N) <
      16.35881 + Ys * Real.log (simplePart N) + Rs / 2 * Real.log (simplePart (N ^ 2 - 1))

/-- Theorem 1.1 at step one, stated as `Erdos364.erdos_364`: no three consecutive
powerful integers. -/
def Thm1_1 : Prop :=
  ¬ ∃ n : ℕ, (2).Full n ∧ (2).Full (n + 1) ∧ (2).Full (n + 2)

/-- Theorem 15.3 at `b = √3` and `D = 1` for a center divisible by 4 (columns `2 ∤ D`,
`v₂(N) = 2` and `v₂(N) ≥ 3`; the larger constant is 13.3491). -/
def Thm15_3Four : Prop :=
  ∀ N : ℕ, 1 < N → 4 ∣ N →
    A * Real.log N + A0 * Real.log (Wstar N / N) <
      13.3491 + Y * Real.log (simplePart N) + R / 2 * Real.log (simplePart (N ^ 2 - 1))

/-- Proposition 16.1 at step one, the outcome of the step-one search: for powerful
`n, n + 1` with `1 < n`, `4 ∣ n` and `n b^3 ≤ 2^114`, the integer `n - 1` is not powerful. -/
def StepOne : Prop :=
  ∀ n : ℕ, 1 < n → 4 ∣ n → (2).Full n → (2).Full (n + 1) →
    (n : ℝ) * (oddKernel n : ℝ) ^ 3 ≤ 2 ^ 114 → ¬ (2).Full (n - 1)

/-- Outcome of the fourth-power search. -/
def FourthPowers : Prop := ∀ x : ℕ, 2 ≤ x → x ≤ 51 * 10 ^ 18 → ¬ (2).Full (x ^ 4 - 1)

/-- Outcome of the odd-center search at height `5 * 2^129`. -/
def Search : Prop :=
  ∀ N : ℕ, 1 < N → Odd N → (2).Full N → ¬ IsSquare N →
    (N : ℝ) * (oddKernel N : ℝ) ^ 3 < 5 * 2 ^ 129 → ¬ (2).Full (N ^ 2 - 1)

/-! ### Arithmetic lemmas -/

lemma full_two_iff {m : ℕ} (hm : m ≠ 0) :
    (2).Full m ↔ ∀ p ∈ m.primeFactors, 2 ≤ m.factorization p := by
  constructor
  · intro h p hp
    have hpp := Nat.prime_of_mem_primeFactors hp
    exact (hpp.pow_dvd_iff_le_factorization hm).1 (h p hp)
  · intro h p hp
    have hpp := Nat.prime_of_mem_primeFactors hp
    exact (hpp.pow_dvd_iff_le_factorization hm).2 (h p hp)

/-- A cube-full square has a powerful root. -/
lemma full_two_of_full_three_sq {N : ℕ} (hN : N ≠ 0) (h : (3).Full (N * N)) : (2).Full N := by
  intro p hp
  have hpp := Nat.prime_of_mem_primeFactors hp
  have hNN : N * N ≠ 0 := mul_ne_zero hN hN
  have hp' : p ∈ (N * N).primeFactors := by
    rw [Nat.primeFactors_mul hN hN]; simp [hp]
  have h3 := (hpp.pow_dvd_iff_le_factorization hNN).1 (h p hp')
  rw [Nat.factorization_mul hN hN] at h3
  simp only [Finsupp.add_apply] at h3
  exact (hpp.pow_dvd_iff_le_factorization hN).2 (by omega)

/-- A coprime factor of a powerful number is powerful. -/
lemma full_two_of_coprime_mul {a b : ℕ} (hab : Nat.Coprime a b) (h : (2).Full (a * b)) :
    (2).Full a := by
  intro p hp
  have ha : a ≠ 0 := (Nat.mem_primeFactors.1 hp).2.2
  have hpa : p ∣ a := Nat.dvd_of_mem_primeFactors hp
  have hb : b ≠ 0 := by
    rintro rfl
    rw [Nat.coprime_zero_right] at hab
    subst hab
    simp at hp
  have hpab : p ∈ (a * b).primeFactors := by
    rw [Nat.primeFactors_mul ha hb]; exact Finset.mem_union_left _ hp
  have h2 : p ^ 2 ∣ a * b := h p hpab
  have hcop : Nat.Coprime (p ^ 2) b := by
    apply Nat.Coprime.pow_left
    exact (Nat.Coprime.coprime_dvd_left hpa hab)
  exact hcop.dvd_of_dvd_mul_right h2

lemma simplePart_eq_one_of_full {m : ℕ} (hm : m ≠ 0) (h : (2).Full m) : simplePart m = 1 := by
  unfold simplePart
  rw [(full_two_iff hm).1 h |> fun h' => (Finset.filter_false_of_mem (fun p hp => by
    have := h' p hp; omega))]
  simp

lemma oddKernel_le_cubePart {m : ℕ} (hm : m ≠ 0) (h : (2).Full m) : oddKernel m ≤ cubePart m := by
  unfold oddKernel cubePart
  apply Finset.prod_le_prod_of_subset_of_one_le'
  · intro p hp
    simp only [Finset.mem_filter] at hp ⊢
    refine ⟨hp.1, ?_⟩
    have h2 := (full_two_iff hm).1 h p hp.1
    rcases hp.2 with ⟨k, hk⟩
    omega
  · intro p hp _
    exact (Nat.prime_of_mem_primeFactors (Finset.mem_filter.1 hp).1).one_lt.le

lemma one_le_extraPart (m : ℕ) : 1 ≤ extraPart m := by
  unfold extraPart
  apply Finset.one_le_prod'
  intro p hp
  exact Nat.one_le_pow _ _ (Nat.prime_of_mem_primeFactors (Finset.mem_filter.1 hp).1).pos

lemma one_le_cubePart (m : ℕ) : 1 ≤ cubePart m := by
  unfold cubePart
  apply Finset.one_le_prod'
  intro p hp
  exact (Nat.prime_of_mem_primeFactors (Finset.mem_filter.1 hp).1).one_lt.le

/-- `N s^3 ≤ W_*(N)` for powerful `N`. -/
lemma kernel_le_Wstar {N : ℕ} (hN : N ≠ 0) (h : (2).Full N) :
    (N : ℝ) * (oddKernel N : ℝ) ^ 3 ≤ Wstar N := by
  unfold Wstar
  have hT : (1 : ℝ) ≤ cubePart N := by exact_mod_cast one_le_cubePart N
  have hE : (1 : ℝ) ≤ extraPart N := by exact_mod_cast one_le_extraPart N
  have hsT : (oddKernel N : ℝ) ≤ cubePart N := by exact_mod_cast oddKernel_le_cubePart hN h
  have hs0 : (0 : ℝ) ≤ oddKernel N := by positivity
  have h1 : (oddKernel N : ℝ) ^ 3 ≤ (cubePart N : ℝ) ^ (3.09 : ℝ) := by
    calc (oddKernel N : ℝ) ^ 3 ≤ (cubePart N : ℝ) ^ 3 := pow_le_pow_left₀ hs0 hsT 3
      _ = (cubePart N : ℝ) ^ ((3 : ℕ) : ℝ) := (Real.rpow_natCast _ 3).symm
      _ ≤ (cubePart N : ℝ) ^ (3.09 : ℝ) :=
          Real.rpow_le_rpow_of_exponent_le hT (by norm_num)
  have h2 : (1 : ℝ) ≤ (extraPart N : ℝ) ^ (1.801 : ℝ) := Real.one_le_rpow hE (by norm_num)
  have hN0 : (0 : ℝ) ≤ N := by positivity
  calc (N : ℝ) * (oddKernel N : ℝ) ^ 3 ≤ (N : ℝ) * (cubePart N : ℝ) ^ (3.09 : ℝ) :=
        mul_le_mul_of_nonneg_left h1 hN0
    _ = (N : ℝ) * (cubePart N : ℝ) ^ (3.09 : ℝ) * 1 := by ring
    _ ≤ (N : ℝ) * (cubePart N : ℝ) ^ (3.09 : ℝ) * (extraPart N : ℝ) ^ (1.801 : ℝ) := by
        apply mul_le_mul_of_nonneg_left h2; positivity

lemma Wstar_pos {N : ℕ} (hN : 0 < N) : 0 < Wstar N := by
  unfold Wstar
  have hT : (0 : ℝ) < cubePart N := by exact_mod_cast one_le_cubePart N
  have hE : (0 : ℝ) < extraPart N := by exact_mod_cast one_le_extraPart N
  have : (0 : ℝ) < N := by exact_mod_cast hN
  positivity

/-! ### The numerical step -/

lemma A_eq : A = 2 - 19 / (6 * Real.sqrt 3) := by
  have h3 : Real.sqrt 3 ≠ 0 := by positivity
  have hsq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  unfold A Y R bb
  field_simp
  linarith [hsq]

lemma sqrt3_gt : (1.7320508 : ℝ) < Real.sqrt 3 :=
  (Real.lt_sqrt (by norm_num)).2 (by norm_num)

lemma A0_gt : (0.1717241 : ℝ) < A0 := by
  unfold A0
  rw [A_eq]
  have h := sqrt3_gt
  have hpos : (0 : ℝ) < 6 * Real.sqrt 3 := by positivity
  have hq : 19 / (6 * Real.sqrt 3) < 1.8282759 := by
    rw [div_lt_iff₀ hpos]; nlinarith
  linarith

lemma log_height_gt : (91.0022 : ℝ) < Real.log (5 * 2 ^ 129) := by
  have h2 := Real.log_two_gt_d9
  have h54 : (1 : ℝ) - (5 / 4 : ℝ)⁻¹ ≤ Real.log (5 / 4) :=
    Real.one_sub_inv_le_log_of_pos (by norm_num)
  have e : (5 : ℝ) * 2 ^ 129 = (5 / 4) * 2 ^ 131 := by norm_num
  rw [e, Real.log_mul (by norm_num) (by positivity), Real.log_pow]
  norm_num at h54 ⊢
  linarith

/-- `exp(15.625 / A₀) < 5 · 2^129`, in the form used below. -/
lemma height_bound {W : ℝ} (hW : 0 < W) (h : A0 * Real.log W < 15.625) : W < 5 * 2 ^ 129 := by
  have hA0 := A0_gt
  have hL := log_height_gt
  have hA : 0 < A0 := lt_trans (by norm_num) hA0
  have h' : Real.log W < 91.0022 := by
    rcases lt_or_ge (Real.log W) 91.0022 with hc | hc
    · exact hc
    · have : A0 * 91.0022 ≤ A0 * Real.log W := mul_le_mul_of_nonneg_left hc hA.le
      nlinarith
  have hlog : Real.log W < Real.log (5 * 2 ^ 129) := lt_trans h' hL
  exact (Real.log_lt_log_iff hW (by positivity)).1 hlog

lemma N_le_Wstar (N : ℕ) : (N : ℝ) ≤ Wstar N := by
  unfold Wstar
  have hT : (1 : ℝ) ≤ (cubePart N : ℝ) ^ (3.09 : ℝ) :=
    Real.one_le_rpow (by exact_mod_cast one_le_cubePart N) (by norm_num)
  have hE : (1 : ℝ) ≤ (extraPart N : ℝ) ^ (1.801 : ℝ) :=
    Real.one_le_rpow (by exact_mod_cast one_le_extraPart N) (by norm_num)
  have hN : (0 : ℝ) ≤ N := by positivity
  calc (N : ℝ) = N * 1 * 1 := by ring
    _ ≤ N * (cubePart N : ℝ) ^ (3.09 : ℝ) * (extraPart N : ℝ) ^ (1.801 : ℝ) := by
        apply mul_le_mul _ hE (by norm_num) (by positivity)
        exact mul_le_mul_of_nonneg_left hT hN

/-! ### The numerical step on the interval `b = b*` -/

lemma sqrt58_gt : (0.7905694 : ℝ) < Real.sqrt (5 / 8) :=
  (Real.lt_sqrt (by norm_num)).2 (by norm_num)

lemma sqrt58_lt : Real.sqrt (5 / 8) < 0.7905695 :=
  (Real.sqrt_lt' (by norm_num)).2 (by norm_num)

lemma As_eq : As = 2 - 4 * bs / 9 - 11 / (6 * bs) := by
  have hb : 0 < bs := by unfold bs; positivity
  unfold As Ys Rs
  field_simp
  ring

lemma As_gt : (0.18029 : ℝ) < As := by
  rw [As_eq]
  have h1 := sqrt58_gt
  have h2 := sqrt58_lt
  have hlo : (1.7905694 : ℝ) < bs := by unfold bs; linarith
  have hhi : bs < 1.7905695 := by unfold bs; linarith
  have hpos : (0 : ℝ) < 6 * bs := by linarith
  have hq : 11 / (6 * bs) < 1.0238831 := by
    rw [div_lt_iff₀ hpos]; linarith
  linarith

/-- `log (50625 · 10^15) > 45.37`, from `50625 · 10^15 = 2^15 · 3^4 · 5^19`. -/
lemma log_cut_gt : (45.37 : ℝ) < Real.log (50625 * 10 ^ 15) := by
  have e : (50625 * 10 ^ 15 : ℝ) = 2 ^ 15 * 3 ^ 4 * 5 ^ 19 := by norm_num
  rw [e, Real.log_mul (by positivity) (by positivity), Real.log_mul (by positivity) (by positivity),
    Real.log_pow, Real.log_pow, Real.log_pow]
  have h2 := Real.log_two_gt_d9
  have h3 := Real.log_three_gt_d9
  have h5 := Real.log_five_gt_d9
  push_cast
  linarith

lemma log_two114_gt : (79.0187 : ℝ) < Real.log (2 ^ 114) := by
  rw [Real.log_pow]
  have h2 := Real.log_two_gt_d9
  push_cast
  linarith

/-- `exp(13.3491 / A₀) < 2^114`, the step-one height of Theorem 15.4. -/
lemma height_bound_four {W : ℝ} (hW : 0 < W) (h : A0 * Real.log W < 13.3491) : W < 2 ^ 114 := by
  have hA0 := A0_gt
  have hL := log_two114_gt
  have hA : 0 < A0 := lt_trans (by norm_num) hA0
  have h' : Real.log W < 79.0187 := by
    rcases lt_or_ge (Real.log W) 79.0187 with hc | hc
    · exact hc
    · have : A0 * 79.0187 ≤ A0 * Real.log W := mul_le_mul_of_nonneg_left hc hA.le
      nlinarith
  exact (Real.log_lt_log_iff hW (by positivity)).1 (lt_trans h' hL)

/-! ### Theorem 1.1 at step one from Theorem 15.3 and Proposition 16.1 -/

lemma not_full_two_of_mod_four {m : ℕ} (h : m % 4 = 2) : ¬ (2).Full m := by
  intro hf
  have hm : m ≠ 0 := by omega
  have h2 : 2 ∈ m.primeFactors := Nat.mem_primeFactors.2 ⟨Nat.prime_two, by omega, hm⟩
  have := hf 2 h2
  omega

lemma full_two_mul {a b : ℕ} (ha : (2).Full a) (hb : (2).Full b) : (2).Full (a * b) := by
  intro p hp
  have hpp := Nat.prime_of_mem_primeFactors hp
  have hab : a * b ≠ 0 := (Nat.mem_primeFactors.1 hp).2.2
  have ha0 : a ≠ 0 := left_ne_zero_of_mul hab
  have hb0 : b ≠ 0 := right_ne_zero_of_mul hab
  rcases (Nat.Prime.dvd_mul hpp).1 (Nat.dvd_of_mem_primeFactors hp) with hd | hd
  · exact (ha p (Nat.mem_primeFactors.2 ⟨hpp, hd, ha0⟩)).mul_right b
  · exact (hb p (Nat.mem_primeFactors.2 ⟨hpp, hd, hb0⟩)).mul_left a

/-- `Erdos364.erdos_364` from Theorem 15.3 at centers divisible by 4 and Proposition 16.1
at step one, following the manuscript's proof of Theorems 15.4 and 1.1. -/
theorem erdos_364_of (thm15_3f : Thm15_3Four) (step : StepOne) : Thm1_1 := by
  rintro ⟨n, h0, h1, h2⟩
  rcases Nat.even_or_odd (n + 1) with he | ho
  · -- the center N = n + 1 is even, hence divisible by 4
    have hn0 : n ≠ 0 := by
      rintro rfl; exact not_full_two_of_mod_four (by norm_num) h2
    have hN1 : 1 < n + 1 := by omega
    have h4 : 4 ∣ n + 1 := by
      have h2N : 2 ∈ (n + 1).primeFactors :=
        Nat.mem_primeFactors.2 ⟨Nat.prime_two, even_iff_two_dvd.1 he, by omega⟩
      simpa using h1 2 h2N
    have hsqe : (n + 1) ^ 2 - 1 = n * (n + 2) := by
      have : (n + 1) ^ 2 = n * (n + 2) + 1 := by ring
      omega
    have hsq : (2).Full ((n + 1) ^ 2 - 1) := hsqe ▸ full_two_mul h0 h2
    have hsq0 : (n + 1) ^ 2 - 1 ≠ 0 := by rw [hsqe]; positivity
    have h15 := thm15_3f (n + 1) hN1 h4
    rw [simplePart_eq_one_of_full (by omega) h1, simplePart_eq_one_of_full hsq0 hsq] at h15
    simp only [Nat.cast_one, Real.log_one, mul_zero, add_zero] at h15
    have hNpos : 0 < n + 1 := by omega
    have hW := Wstar_pos hNpos
    have hNr : (0 : ℝ) < ((n + 1 : ℕ) : ℝ) := by exact_mod_cast hNpos
    rw [Real.log_div hW.ne' hNr.ne'] at h15
    have hAA : A = A0 := rfl
    have h' : A0 * Real.log (Wstar (n + 1)) < 13.3491 := by rw [hAA] at h15; linarith
    have hbound := le_of_lt (lt_of_le_of_lt (kernel_le_Wstar (by omega) h1) (height_bound_four hW h'))
    exact step (n + 1) hN1 h4 h1 h2 hbound (by simpa using h0)
  · -- the center is odd: one of its neighbors is 2 modulo 4
    rcases ho with ⟨k, hk⟩
    rcases Nat.even_or_odd k with ⟨j, hj⟩ | ⟨j, hj⟩
    · exact not_full_two_of_mod_four (by omega) h2
    · exact not_full_two_of_mod_four (by omega) h0

/-! ### The deduction -/

/-- The root of a powerful square has a cube-full square. -/
lemma full_three_sq_of_full_two {N : ℕ} (hN : N ≠ 0) (h : (2).Full N) : (3).Full (N * N) := by
  intro p hp
  have hNN : N * N ≠ 0 := mul_ne_zero hN hN
  have hp' : p ∈ N.primeFactors := by
    rw [Nat.primeFactors_mul hN hN] at hp; simpa using hp
  have hpp := Nat.prime_of_mem_primeFactors hp'
  have h2 := (hpp.pow_dvd_iff_le_factorization hN).1 (h p hp')
  apply (hpp.pow_dvd_iff_le_factorization hNN).2
  rw [Nat.factorization_mul hN hN]
  simp only [Finsupp.add_apply]
  omega

lemma sq_sub_one_eq (N : ℕ) (h : 1 ≤ N) : N ^ 2 - 1 = (N - 1) * (N + 1) := by
  obtain ⟨k, rfl⟩ : ∃ k, N = k + 1 := ⟨N - 1, by omega⟩
  have e : (k + 1) ^ 2 = k * (k + 1 + 1) + 1 := by ring
  rw [e, Nat.add_sub_cancel, Nat.add_sub_cancel]

theorem square_successor
    (thm1_1 : Thm1_1) (thm15_3 : Thm15_3Odd) (thm15_3s : Thm15_3OddStar)
    (fourth : FourthPowers) (search : Search) :
    ¬ ∃ n > 0, (2).Full n ∧ (3).Full (n + 1) ∧ IsSquare (n + 1) := by
  rintro ⟨n, hn, hfull, hcube, N, hN⟩
  have hN0 : N ≠ 0 := by rintro rfl; simp at hN
  have hN1 : 1 < N := by
    rcases Nat.lt_or_ge 1 N with h | h
    · exact h
    · interval_cases N <;> omega
  have hNfull : (2).Full N := full_two_of_full_three_sq hN0 (hN ▸ hcube)
  have hn_eq : n = N ^ 2 - 1 := by rw [Nat.pow_two]; omega
  have hsq : (2).Full (N ^ 2 - 1) := hn_eq ▸ hfull
  rcases Nat.even_or_odd N with heven | hodd
  · -- even center: N - 1, N, N + 1 would be consecutive powerful integers
    have hcop : Nat.Coprime (N - 1) (N + 1) := by
      have hodd1 : Odd (N - 1) := by
        rcases heven with ⟨k, hk⟩; exact ⟨k - 1, by omega⟩
      have : N + 1 = 2 + (N - 1) := by omega
      rw [this, Nat.coprime_add_self_right]
      exact Nat.coprime_two_right.2 hodd1
    rw [sq_sub_one_eq N hN1.le] at hsq
    have e1 : N - 1 + 1 = N := by omega
    have e2 : N - 1 + 2 = N + 1 := by omega
    exact thm1_1 ⟨N - 1, full_two_of_coprime_mul hcop hsq, e1 ▸ hNfull,
      e2 ▸ full_two_of_coprime_mul hcop.symm (by rwa [Nat.mul_comm] at hsq)⟩
  · by_cases hsqN : IsSquare N
    · -- odd square center: Theorem 15.3 at b* gives x < 5.03 · 10^19
      rcases hsqN with ⟨x, rfl⟩
      have hx : 2 ≤ x := by
        rcases Nat.lt_or_ge x 2 with h | h
        · interval_cases x <;> simp at hN1
        · exact h
      have hsq0 : (x * x) ^ 2 - 1 ≠ 0 := by
        have : 2 ≤ (x * x) ^ 2 := by nlinarith
        omega
      have h15 := thm15_3s (x * x) hN1 hodd
      rw [simplePart_eq_one_of_full hN0 hNfull, simplePart_eq_one_of_full hsq0 hsq] at h15
      simp only [Nat.cast_one, Real.log_one, mul_zero, add_zero] at h15
      have hNr : (0 : ℝ) < ((x * x : ℕ) : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero hN0
      have hratio : 0 ≤ Real.log (Wstar (x * x) / ((x * x : ℕ) : ℝ)) := by
        apply Real.log_nonneg
        rw [le_div_iff₀ hNr, one_mul]
        exact N_le_Wstar (x * x)
      have hA0 : 0 < A0 := lt_trans (by norm_num) A0_gt
      have hAs := As_gt
      have hlog : As * Real.log ((x * x : ℕ) : ℝ) < 16.35881 := by nlinarith
      have hlogN : Real.log ((x * x : ℕ) : ℝ) < 2 * 45.37 := by
        by_contra hc
        have hc' := not_lt.mp hc
        nlinarith
      have hx0 : (0 : ℝ) < x := by exact_mod_cast (show 0 < x by omega)
      have hlogx : Real.log (x : ℝ) < 45.37 := by
        push_cast at hlogN
        rw [Real.log_mul hx0.ne' hx0.ne'] at hlogN
        linarith
      have hxlt : (x : ℝ) < 50625 * 10 ^ 15 :=
        (Real.log_lt_log_iff hx0 (by positivity)).1 (lt_trans hlogx log_cut_gt)
      have hxle : x ≤ 51 * 10 ^ 18 := by
        have : x < 50625 * 10 ^ 15 := by exact_mod_cast hxlt
        omega
      apply fourth x hx hxle
      have : (x * x) ^ 2 - 1 = x ^ 4 - 1 := by ring_nf
      rwa [this] at hsq
    · -- odd non-square center: Theorem 15.3 bounds the height, the search excludes it
      have hNpos : 0 < N := Nat.pos_of_ne_zero hN0
      have hsq0 : N ^ 2 - 1 ≠ 0 := by
        have : 2 ≤ N ^ 2 := by nlinarith
        omega
      have h15 := thm15_3 N hN1 hodd
      rw [simplePart_eq_one_of_full hN0 hNfull, simplePart_eq_one_of_full hsq0 hsq] at h15
      simp only [Nat.cast_one, Real.log_one, mul_zero, add_zero] at h15
      have hW := Wstar_pos hNpos
      have hNr : (0 : ℝ) < N := by exact_mod_cast hNpos
      rw [Real.log_div hW.ne' hNr.ne'] at h15
      have hAA : A = A0 := rfl
      have h' : A0 * Real.log (Wstar N) < 15.625 := by rw [hAA] at h15; linarith
      have hbound := lt_of_le_of_lt (kernel_le_Wstar hN0 hNfull) (height_bound hW h')
      exact search N hN1 hodd hNfull hsqN hbound hsq

/-- The width-three case of `Erdos137.erdos_137`, in the form of that statement. -/
theorem width_three
    (thm1_1 : Thm1_1) (thm15_3 : Thm15_3Odd) (thm15_3s : Thm15_3OddStar)
    (fourth : FourthPowers) (search : Search) :
    ¬ ∃ n : ℕ, (2).Full (∏ x ∈ Finset.Ioc n (n + 3), x) := by
  rintro ⟨n, h⟩
  have hI : Finset.Ioc n (n + 3) = {n + 1, n + 2, n + 3} := by
    ext y; simp only [Finset.mem_Ioc, Finset.mem_insert, Finset.mem_singleton]; omega
  rw [hI, Finset.prod_insert (by simp), Finset.prod_insert (by simp), Finset.prod_singleton] at h
  set N := n + 2 with hNdef
  have hN0 : N ≠ 0 := by omega
  -- the center is coprime to its neighbors
  have hcopN : Nat.Coprime N ((n + 1) * (n + 3)) := by
    apply Nat.Coprime.mul_right
    · have : N = 1 + (n + 1) := by omega
      rw [this]; exact Nat.coprime_add_self_left.2 (Nat.coprime_one_left _)
    · have : n + 3 = 1 + N := by omega
      rw [this]; exact (Nat.coprime_add_self_left.2 (Nat.coprime_one_left _)).symm
  have hprod : (n + 1) * (N * (n + 3)) = N * ((n + 1) * (n + 3)) := by ring
  rw [hprod] at h
  have hNfull : (2).Full N := full_two_of_coprime_mul hcopN h
  have hside : (2).Full ((n + 1) * (n + 3)) :=
    full_two_of_coprime_mul hcopN.symm (by rwa [Nat.mul_comm] at h)
  have hsq : N * N - 1 = (n + 1) * (n + 3) := by
    rw [hNdef]; ring_nf; omega
  have hNN : 1 ≤ N * N := by nlinarith
  have e : N * N - 1 + 1 = N * N := Nat.sub_add_cancel hNN
  apply square_successor thm1_1 thm15_3 thm15_3s fourth search
  refine ⟨N * N - 1, by nlinarith, hsq ▸ hside, ?_, ⟨N, e⟩⟩
  rw [e]
  exact full_three_sq_of_full_two hN0 hNfull

/-- The square-successor case of `Erdos366.erdos_366.variants.weaker`
(consecutive cube-full integers). -/
theorem consecutive_cube_full_square
    (thm1_1 : Thm1_1) (thm15_3 : Thm15_3Odd) (thm15_3s : Thm15_3OddStar)
    (fourth : FourthPowers) (search : Search) :
    ¬ ∃ n > 0, (3).Full n ∧ (3).Full (n + 1) ∧ IsSquare (n + 1) := by
  rintro ⟨n, hn, h3, h3', hs⟩
  apply square_successor thm1_1 thm15_3 thm15_3s fourth search
  refine ⟨n, hn, fun p hp => ?_, h3', hs⟩
  exact (pow_dvd_pow p (by norm_num : 2 ≤ 3)).trans (h3 p hp)

/-! ### Everything from Theorem 15.3 and three finite searches -/

/-- The inputs: Theorem 15.3 of the manuscript at `D = 1` in three of its cases, and the
outcomes of three finite searches (step one of Proposition 16.1, fourth powers, odd
nonsquare centers). -/
structure Inputs : Prop where
  thm15_3f : Thm15_3Four
  thm15_3 : Thm15_3Odd
  thm15_3s : Thm15_3OddStar
  step : StepOne
  fourth : FourthPowers
  search : Search

/-- `Erdos364.erdos_364`. -/
theorem erdos_364_from (h : Inputs) :
    ¬ ∃ n : ℕ, (2).Full n ∧ (2).Full (n + 1) ∧ (2).Full (n + 2) :=
  erdos_364_of h.thm15_3f h.step

/-- `Erdos366.erdos_366` restricted to square successors. -/
theorem erdos_366_square_from (h : Inputs) :
    ¬ ∃ n > 0, (2).Full n ∧ (3).Full (n + 1) ∧ IsSquare (n + 1) :=
  square_successor (erdos_364_of h.thm15_3f h.step) h.thm15_3 h.thm15_3s h.fourth h.search

/-- `Erdos137.erdos_137` at width three. -/
theorem erdos_137_width_three_from (h : Inputs) :
    ¬ ∃ n : ℕ, (2).Full (∏ x ∈ Finset.Ioc n (n + 3), x) :=
  width_three (erdos_364_of h.thm15_3f h.step) h.thm15_3 h.thm15_3s h.fourth h.search

/-- `Erdos366.erdos_366.variants.weaker` restricted to square successors. -/
theorem erdos_366_weaker_square_from (h : Inputs) :
    ¬ ∃ n > 0, (3).Full n ∧ (3).Full (n + 1) ∧ IsSquare (n + 1) :=
  consecutive_cube_full_square (erdos_364_of h.thm15_3f h.step) h.thm15_3 h.thm15_3s h.fourth
    h.search

end Erdos366Square

#print axioms Erdos366Square.erdos_364_from
#print axioms Erdos366Square.erdos_366_square_from
#print axioms Erdos366Square.erdos_137_width_three_from
#print axioms Erdos366Square.erdos_366_weaker_square_from
