import OAI.NumberTheory.Beal.SpectralBound.Inequality
import OAI.NumberTheory.Beal.Cyclic.LocalEstimate
import OAI.NumberTheory.Beal.Cyclic.Bridge
import OAI.NumberTheory.Beal.Cyclic.Rational

/-!
# Full numbers next to each other

Compile against openai/math d8a83e95 (Lean 4.34.1), as for `Erdos939.lean`.

For `n > 0` the sum `n + 1 = (n + 1)` is primitive and its term `1` is `k`-full for every
`k`.  The public bounds `RationalBounds.c6` and `c4_lt` of the Beal formalization therefore
bound two consecutive integers of which one is 3-full and the other 5-full or 6-full, and two
consecutive 4-full integers.  The height bounds below have no hypothesis.  The exclusions
take the outcome of a finite scan as an explicit premise; it is not an axiom.

* `six_then_three`, `three_then_six`   : `n + 1 < 2^65`;
* `five_then_three`, `three_then_five` : `n + 1 < 2^129` (no scan of this range is claimed);
* `erdos_366_six_full`       : no `n > 0` is 6-full with `n + 1` 3-full, given `sixScan`;
* `erdos_366_weaker_six_full`: no `n > 0` is 3-full with `n + 1` 6-full, given `sixScan`;
* `no_consecutive_four_full` : the case `a = 1` of the scan premise of `Erdos939.lean`.

`FCFull` is the definition `Nat.Full` of Formal Conjectures.
-/
namespace Erdos366Adjacent

open OAI.NumberTheory.Beal OAI.NumberTheory.Beal.Cyclic Real

/-- The public rational bounds of the Beal formalization. -/
theorem bounds : RationalBounds :=
  rationalBounds (global_of_spectral @Spectral.inequality localBridge)

lemma full_one (k : ℕ) : Full k 1 := by
  intro p hp hd
  exact absurd (Nat.dvd_one.mp hd) hp.ne_one

/-- The primitive sum `n + 1 = n + 1`. -/
lemma prim {n : ℕ} (hn : 0 < n) : PrimitiveSum (n + 1) n 1 :=
  ⟨by omega, hn, by norm_num,
    (Nat.coprime_self_add_right.mpr (Nat.coprime_one_right n)).symm,
    Nat.coprime_one_right n, Nat.coprime_one_right (n + 1), Or.inl rfl⟩

lemma bitlog {T k : ℕ} (h : 2 ^ k ≤ T) : k * log 2 ≤ log T := by
  rw [← log_pow]
  exact log_le_log (by positivity) (by exact_mod_cast h)

lemma log_succ_le {n : ℕ} (hn : 0 < n) :
    log ((n + 1 : ℕ) : ℝ) ≤ log (n : ℝ) + 1 / (n : ℝ) := by
  have hpos : (0 : ℝ) < n := by exact_mod_cast hn
  have hne : (n : ℝ) ≠ 0 := hpos.ne'
  have h := log_le_sub_one_of_pos (show (0 : ℝ) < ((n : ℝ) + 1) / n by positivity)
  rw [log_div (by positivity) hne] at h
  have e : ((n : ℝ) + 1) / n - 1 = 1 / n := by
    rw [add_div, div_self hne]; ring
  push_cast
  linarith

/-- `log (x^(1/3) + 1) ≤ (log x) / 3 + 2^(-k)` once `x ≥ 2^(3k)`. -/
lemma log_cbrt_add_one {x : ℝ} {k : ℕ} (hx : ((2 : ℝ) ^ k) ^ 3 ≤ x) :
    log (x ^ ((1 : ℝ) / 3) + 1) ≤ log x / 3 + 1 / 2 ^ k := by
  have hx0 : 0 < x := lt_of_lt_of_le (by positivity) hx
  have a0 : 0 ≤ x ^ ((1 : ℝ) / 3) := rpow_nonneg hx0.le _
  have a3 : (x ^ ((1 : ℝ) / 3)) ^ 3 = x := by
    rw [← rpow_natCast, ← rpow_mul hx0.le]
    norm_num
  have ha2 : (2 : ℝ) ^ k ≤ x ^ ((1 : ℝ) / 3) := by
    by_contra h
    have h' := pow_lt_pow_left₀ (not_le.mp h) a0 (by norm_num : (3 : ℕ) ≠ 0)
    rw [a3] at h'
    linarith
  have ha0 : 0 < x ^ ((1 : ℝ) / 3) := lt_of_lt_of_le (by positivity) ha2
  have hne : x ^ ((1 : ℝ) / 3) ≠ 0 := ha0.ne'
  have e : x ^ ((1 : ℝ) / 3) + 1 = x ^ ((1 : ℝ) / 3) * (1 + 1 / x ^ ((1 : ℝ) / 3)) := by
    rw [mul_add, mul_one, mul_one_div, div_self hne]
  have l1 : log (1 + 1 / x ^ ((1 : ℝ) / 3)) ≤ 1 / x ^ ((1 : ℝ) / 3) := by
    have := log_le_sub_one_of_pos (show 0 < 1 + 1 / x ^ ((1 : ℝ) / 3) by positivity)
    linarith
  have l2 : 1 / x ^ ((1 : ℝ) / 3) ≤ 1 / 2 ^ k :=
    one_div_le_one_div_of_le (by positivity) ha2
  rw [e, log_mul hne (by positivity), log_rpow hx0]
  linarith

/-! ### Heights -/

/-- A 6-full `n` with `n + 1` 3-full. -/
theorem six_then_three {n : ℕ} (hn : 0 < n) (f6 : Full 6 n) (f3 : Full 3 (n + 1)) :
    n + 1 < 2 ^ 65 := by
  by_contra ge
  have ge' : 2 ^ 65 ≤ n + 1 := not_lt.mp ge
  have hc := bounds.c6 (prim hn).acb f3 (full_one 5) f6
  rw [Nat.cast_one, one_rpow, log_one, zero_div, add_zero, add_comm (1 : ℝ)] at hc
  have hx : ((2 : ℝ) ^ 21) ^ 3 ≤ (n : ℝ) := by
    have : ((2 : ℕ) ^ 21) ^ 3 ≤ n := by norm_num; omega
    exact_mod_cast this
  have key := log_cbrt_add_one hx
  have mono : log (n : ℝ) ≤ log ((n + 1 : ℕ) : ℝ) :=
    log_le_log (by exact_mod_cast hn) (by exact_mod_cast Nat.le_succ n)
  have low : (65 : ℝ) * log 2 ≤ log ((n + 1 : ℕ) : ℝ) := by exact_mod_cast bitlog ge'
  have e : (1 : ℝ) / 2 ^ 21 ≤ 0.000001 := by norm_num
  linarith [log_two_gt_d9]

/-- A 3-full `n` with `n + 1` 6-full. -/
theorem three_then_six {n : ℕ} (hn : 0 < n) (f3 : Full 3 n) (f6 : Full 6 (n + 1)) :
    n + 1 < 2 ^ 65 := by
  by_contra ge
  have ge' : 2 ^ 65 ≤ n + 1 := not_lt.mp ge
  have hc := bounds.c6 (prim hn).bca f3 (full_one 5) f6
  rw [Nat.cast_one, one_rpow, log_one, zero_div, add_zero, add_comm (1 : ℝ)] at hc
  have hx : ((2 : ℝ) ^ 21) ^ 3 ≤ ((n + 1 : ℕ) : ℝ) := by
    have : ((2 : ℕ) ^ 21) ^ 3 ≤ n + 1 := by norm_num; omega
    exact_mod_cast this
  have key := log_cbrt_add_one hx
  have succ := log_succ_le hn
  have big : (1000 : ℝ) ≤ n := by
    have : 1000 ≤ n := by omega
    exact_mod_cast this
  have small : 1 / (n : ℝ) ≤ 0.001 := by
    rw [div_le_iff₀ (by linarith)]
    linarith
  have low : (65 : ℝ) * log 2 ≤ log ((n + 1 : ℕ) : ℝ) := by exact_mod_cast bitlog ge'
  have e : (1 : ℝ) / 2 ^ 21 ≤ 0.000001 := by norm_num
  linarith [log_two_gt_d9]

/-- A 5-full `n` with `n + 1` 3-full. -/
theorem five_then_three {n : ℕ} (hn : 0 < n) (f5 : Full 5 n) (f3 : Full 3 (n + 1)) :
    n + 1 < 2 ^ 129 := by
  by_contra ge
  have ge' : 2 ^ 129 ≤ n + 1 := not_lt.mp ge
  have hc := bounds.c6 (prim hn) f3 f5 (full_one 6)
  rw [Nat.cast_one, one_rpow] at hc
  have hx : ((2 : ℝ) ^ 42) ^ 3 ≤ (n : ℝ) := by
    have : ((2 : ℕ) ^ 42) ^ 3 ≤ n := by norm_num; omega
    exact_mod_cast this
  have key := log_cbrt_add_one hx
  have mono : log (n : ℝ) ≤ log ((n + 1 : ℕ) : ℝ) :=
    log_le_log (by exact_mod_cast hn) (by exact_mod_cast Nat.le_succ n)
  have low : (129 : ℝ) * log 2 ≤ log ((n + 1 : ℕ) : ℝ) := by exact_mod_cast bitlog ge'
  have e : (1 : ℝ) / 2 ^ 42 ≤ 0.000000001 := by norm_num
  linarith [log_two_gt_d9]

/-- A 3-full `n` with `n + 1` 5-full. -/
theorem three_then_five {n : ℕ} (hn : 0 < n) (f3 : Full 3 n) (f5 : Full 5 (n + 1)) :
    n + 1 < 2 ^ 129 := by
  by_contra ge
  have ge' : 2 ^ 129 ≤ n + 1 := not_lt.mp ge
  have hc := bounds.c6 (prim hn).bac f3 f5 (full_one 6)
  rw [Nat.cast_one, one_rpow] at hc
  have hx : ((2 : ℝ) ^ 42) ^ 3 ≤ ((n + 1 : ℕ) : ℝ) := by
    have : ((2 : ℕ) ^ 42) ^ 3 ≤ n + 1 := by norm_num; omega
    exact_mod_cast this
  have key := log_cbrt_add_one hx
  have succ := log_succ_le hn
  have big : (1000 : ℝ) ≤ n := by
    have : 1000 ≤ n := by omega
    exact_mod_cast this
  have small : 1 / (n : ℝ) ≤ 0.001 := by
    rw [div_le_iff₀ (by linarith)]
    linarith
  have low : (129 : ℝ) * log 2 ≤ log ((n + 1 : ℕ) : ℝ) := by exact_mod_cast bitlog ge'
  have e : (1 : ℝ) / 2 ^ 42 ≤ 0.000000001 := by norm_num
  linarith [log_two_gt_d9]

/-! ### Exclusions from a finite scan -/

/-- The finite assertion checked by `adjacent_full_scan.py` at `(6, 3, 65)`. -/
def sixScan : Prop :=
  ∀ n : ℕ, 0 < n → n + 1 < 2 ^ 65 →
    ¬ (Full 6 n ∧ Full 3 (n + 1)) ∧ ¬ (Full 3 n ∧ Full 6 (n + 1))

theorem no_six_then_three (scan : sixScan) : ¬ ∃ n > 0, Full 6 n ∧ Full 3 (n + 1) := by
  rintro ⟨n, hn, f6, f3⟩
  exact (scan n hn (six_then_three hn f6 f3)).1 ⟨f6, f3⟩

theorem no_three_then_six (scan : sixScan) : ¬ ∃ n > 0, Full 3 n ∧ Full 6 (n + 1) := by
  rintro ⟨n, hn, f3, f6⟩
  exact (scan n hn (three_then_six hn f3 f6)).2 ⟨f3, f6⟩

/-- The definition `Nat.Full` of Formal Conjectures. -/
def FCFull (k n : ℕ) : Prop := ∀ p ∈ n.primeFactors, p ^ k ∣ n

lemma full_of_fc {k n : ℕ} (hn : n ≠ 0) (h : FCFull k n) : Full k n := by
  intro p hp hd
  exact (hp.pow_dvd_iff_le_factorization hn).mp
    (h p (Nat.mem_primeFactors.mpr ⟨hp, hd, hn⟩))

/-- `Erdos366.erdos_366` has no solution with `n` 6-full. -/
theorem erdos_366_six_full (scan : sixScan) : ¬ ∃ n > 0, FCFull 6 n ∧ FCFull 3 (n + 1) := by
  rintro ⟨n, hn, f6, f3⟩
  exact no_six_then_three scan
    ⟨n, hn, full_of_fc (by omega) f6, full_of_fc (by omega) f3⟩

/-- `Erdos366.erdos_366.variants.weaker` has no solution with `n + 1` 6-full. -/
theorem erdos_366_weaker_six_full (scan : sixScan) :
    ¬ ∃ n > 0, FCFull 3 n ∧ FCFull 6 (n + 1) := by
  rintro ⟨n, hn, f3, f6⟩
  exact no_three_then_six scan
    ⟨n, hn, full_of_fc (by omega) f3, full_of_fc (by omega) f6⟩

/-- The scan premise of `Erdos939.lean`, checked by `verify_erdos_939_bounded.cpp`. -/
def boundedExclusion : Prop :=
  ∀ a b : ℕ, 0 < a → 0 < b → max a b ≤ 18889465931478580854783 →
    Nat.gcd a b = 1 → Full 4 a → Full 4 b → Full 4 (a + b) → False

theorem no_consecutive_four_full (scan : boundedExclusion) :
    ¬ ∃ n > 0, FCFull 4 n ∧ FCFull 4 (n + 1) := by
  rintro ⟨n, hn, f, g⟩
  have f' : Full 4 n := full_of_fc (by omega) f
  have g' : Full 4 (n + 1) := full_of_fc (by omega) g
  have h := bounds.c4_lt (prim hn) g' f' (full_one 4)
  have hlt : n + 1 < 2 ^ 74 := lt_of_le_of_lt (le_max_left _ _) h
  exact scan n 1 hn one_pos (by omega) (by simp) f' (full_one 4) g'

end Erdos366Adjacent

#print axioms Erdos366Adjacent.six_then_three
#print axioms Erdos366Adjacent.three_then_six
#print axioms Erdos366Adjacent.five_then_three
#print axioms Erdos366Adjacent.three_then_five
#print axioms Erdos366Adjacent.erdos_366_six_full
#print axioms Erdos366Adjacent.erdos_366_weaker_six_full
#print axioms Erdos366Adjacent.no_consecutive_four_full
