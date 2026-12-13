module

public import SquareFull.Grid

@[expose] public section


/-! Counting a binary quadratic slice without a CRT root count.
A divisor records the gcd of the sum of the cross-products with the modulus.
Two solutions with the same divisor have twice their determinant divisible
by the modulus. Dyadic bins for the squared roots absorb the factor two. -/
namespace SquareFull

private lemma transfer {n a b c : ℕ} (hn : 0 < n) (h : n ∣ a * b)
    (hc : n.gcd a ∣ c) : n ∣ c * b := by
  let d := n.gcd a
  have hd : 0 < d := Nat.gcd_pos_of_pos_left _ hn
  have h₁ : d ∣ n := Nat.gcd_dvd_left _ _
  have h₂ : d ∣ a := Nat.gcd_dvd_right _ _
  have h₃ : n / d ∣ a / d * b := by
    apply Nat.dvd_of_mul_dvd_mul_left hd
    rwa [Nat.mul_div_cancel' h₁, ← mul_assoc, Nat.mul_div_cancel' h₂]
  rw [← Nat.mul_div_cancel' h₁]
  exact mul_dvd_mul hc ((Nat.coprime_div_gcd_div_gcd hd).dvd_of_dvd_mul_left h₃)

private lemma swap {n a b c : ℕ} (hn : 0 < n) (h : a^2 ≡ b^2 [MOD n])
    (hc : n.gcd (a+b) ∣ c) : (n : ℤ) ∣ (c : ℤ) * (b-a) := by
  rcases le_total a b with hab | hba
  · have t : n ∣ (a+b)*(b-a) := by
      rw [show (a+b)*(b-a) = b^2-a^2 by
        rw [Nat.mul_sub, Nat.sub_eq_iff_eq_add (by gcongr)]
        have : a^2 ≤ b^2 := by gcongr
        nlinarith [Nat.sub_add_cancel this]]
      exact (Nat.modEq_iff_dvd' (by gcongr)).mp h
    have := Int.natCast_dvd_natCast.mpr (transfer hn t hc)
    rwa [Nat.cast_mul, Nat.cast_sub hab] at this
  · have t : n ∣ (a+b)*(a-b) := by
      rw [show (a+b)*(a-b) = a^2-b^2 by
        rw [Nat.mul_sub, Nat.sub_eq_iff_eq_add (by gcongr)]
        have : b^2 ≤ a^2 := by gcongr
        nlinarith [Nat.sub_add_cancel this]]
      exact (Nat.modEq_iff_dvd' (by gcongr)).mp h.symm
    have := Int.natCast_dvd_natCast.mpr (transfer hn t hc)
    rw [Nat.cast_mul, Nat.cast_sub hba] at this
    rw [← neg_sub, mul_neg]
    exact dvd_neg.mpr this

theorem sameDivisor {n x z y t r s : ℕ} (hn : 0 < n) (unit : n.Coprime (r*s))
    (h : (x*s)^2 ≡ (r*z)^2 [MOD n]) (h' : (y*s)^2 ≡ (r*t)^2 [MOD n])
    (key : n.gcd (x*s+r*z) = n.gcd (y*s+r*t)) :
    2*(x*t) ≡ 2*(y*z) [MOD n] := by
  have h₁ := swap hn h (show n.gcd (x*s+r*z) ∣ y*s+r*t by rw [key]; apply Nat.gcd_dvd_right)
  have h₂ := swap hn h' (show n.gcd (y*s+r*t) ∣ x*s+r*z by rw [← key]; apply Nat.gcd_dvd_right)
  apply Nat.ModEq.cancel_left_of_coprime unit
  apply Nat.modEq_iff_dvd.mpr
  convert! dvd_sub h₁ h₂ using 1
  push_cast
  ring

def Slice (plus : Bool) (n A C x z : ℕ) : Prop :=
  if plus then A*x^2 + C*z^2 = n else A*x^2 = n + C*z^2

lemma slopeSq {plus : Bool} {n A C x z r s : ℕ}
    (unit : n.Coprime A) (h : Slice plus n A C x z) (j : Slice plus n A C r s) :
    (x*s)^2 ≡ (r*z)^2 [MOD n] := by
  apply Nat.ModEq.cancel_left_of_coprime unit
  rw [mul_pow, mul_pow, ← mul_assoc, ← mul_assoc]
  have zero := Nat.modEq_zero_iff_dvd.mpr (dvd_refl n)
  cases plus <;> simp only [Slice, Bool.false_eq_true, ite_false, ite_true] at h j
  · rw [h, j, add_mul, add_mul, mul_assoc C, mul_assoc C, mul_comm (z^2)]
    exact Nat.ModEq.add (by simpa using
      ((zero.mul_right (s^2)).trans (by simpa using (zero.mul_right (z^2)).symm :
        0 * s^2 ≡ n * z^2 [MOD n]))) (Nat.ModEq.refl _)
  · apply Nat.ModEq.add_right_cancel' (C*z^2*s^2)
    rw [← add_mul, h, mul_assoc C, mul_comm (z^2), ← mul_assoc C, ← add_mul, j]
    exact (Nat.modEq_zero_iff_dvd.mpr (dvd_mul_right _ _)).trans
      (Nat.modEq_zero_iff_dvd.mpr (dvd_mul_right _ _)).symm

lemma sameBin {u v : ℕ} (hv : 0 < v) (key : Nat.log 2 u = Nat.log 2 v) :
    u < 2*v := by
  have h := Nat.lt_pow_succ_log_self (by decide : 1 < 2) u
  rw [key, pow_succ, mul_comm] at h
  exact h.trans_le (Nat.mul_le_mul_left _ (Nat.pow_log_le_self _ hv.ne'))

private lemma boundCross {plus : Bool} {n A C x z y t : ℕ} (hn : 0 < n)
    (hA : 0 < A) (hC : 0 < C) (hx : 0 < x) (hz : 0 < z) (hy : 0 < y) (ht : 0 < t)
    (h : Slice plus n A C x z) (j : Slice plus n A C y t)
    (bx : x^2 < 2*y^2) (bz : t^2 < 2*z^2) :
    2*(x*t) < 2*(y*z) + n := by
  cases plus <;> simp only [Slice, Bool.false_eq_true, ite_false, ite_true] at h j
  · have eq : A*(x*t)^2 + n*z^2 = A*(y*z)^2 + n*t^2 := by
      rw [mul_pow, mul_pow, ← mul_assoc, ← mul_assoc A, h, j]; ring
    have xz : z ≤ A*x := by
      have lc := Nat.le_mul_of_pos_left (z^2) hC
      have la := Nat.le_mul_of_pos_left (A*x^2) hA
      apply le_of_pow_le_pow_left₀ (by decide : (2:ℕ) ≠ 0) (by positivity)
      rw [mul_pow, pow_two A, mul_assoc]
      omega
    have yt : t ≤ A*y := by
      have lc := Nat.le_mul_of_pos_left (t^2) hC
      have la := Nat.le_mul_of_pos_left (A*y^2) hA
      apply le_of_pow_le_pow_left₀ (by decide : (2:ℕ) ≠ 0) (by positivity)
      rw [mul_pow, pow_two A, mul_assoc]
      omega
    by_cases htz : t ≤ z
    · have tz := Nat.mul_le_mul_left n (Nat.pow_le_pow_left htz 2)
      have := Nat.le_of_mul_le_mul_left (show A*(x*t)^2 ≤ A*(y*z)^2 by omega) hA
      have := le_of_pow_le_pow_left₀ (by decide : (2:ℕ) ≠ 0) (by positivity) this
      omega
    have ll : 2*z^2 ≤ A*(x*t+y*z) := by
      nlinarith [Nat.mul_le_mul_right t xz, Nat.mul_le_mul_right z yt]
    by_contra! hbad
    have aux := Nat.mul_le_mul_right (A*(x*t+y*z)) hbad
    nlinarith [Nat.mul_le_mul_left n ll, Nat.mul_lt_mul_of_pos_left bz hn]
  · have dbl : x*t < 2*(y*z) := by
      have aux := Nat.mul_lt_mul_of_pos_right bx (show 0 < t^2 by positivity)
      have aux' := Nat.mul_lt_mul_of_pos_left bz (show 0 < 2*y^2 by positivity)
      have : (x*t)^2 < (2*(y*z))^2 := by nlinarith
      exact lt_of_pow_lt_pow_left₀ 2 (by positivity) this
    have lx : x^2 < n := by
      have := Nat.le_mul_of_pos_left (x^2) hA
      have : 0 < C*z^2 := by positivity
      omega
    have lt : t^2 < n := by
      have := Nat.le_mul_of_pos_left (t^2) hC
      have : 0 < A*y^2 := by positivity
      omega
    nlinarith [sq_nonneg ((x:ℤ)-t)]

theorem sliceUnique {plus : Bool} {n A C x z y t : ℕ} (hn : 0 < n)
    (hA : 0 < A) (hC : 0 < C) (hx : 0 < x) (hz : 0 < z) (hy : 0 < y) (ht : 0 < t)
    (h : Slice plus n A C x z) (j : Slice plus n A C y t)
    (bx : Nat.log 2 (x^2) = Nat.log 2 (y^2)) (bz : Nat.log 2 (z^2) = Nat.log 2 (t^2))
    (cong : 2*(x*t) ≡ 2*(y*z) [MOD n]) : x = y ∧ z = t := by
  have b₁ := boundCross hn hA hC hx hz hy ht h j
    (sameBin (by positivity) bx) (sameBin (by positivity) bz.symm)
  have b₂ := boundCross hn hA hC hy ht hx hz j h
    (sameBin (by positivity) bx.symm) (sameBin (by positivity) bz)
  have eq : x*t = y*z := by
    rcases le_total (2*(x*t)) (2*(y*z)) with le | le
    · have := (Nat.modEq_iff_dvd' le).mp cong
      by_contra ne
      have := Nat.le_of_dvd (by omega) this
      omega
    · have := (Nat.modEq_iff_dvd' le).mp cong.symm
      by_contra ne
      have := Nat.le_of_dvd (by omega) this
      omega
  have equ : x^2*t^2 = y^2*z^2 := by rw [← mul_pow, ← mul_pow, eq]
  have zt : n*t^2 = n*z^2 := by
    cases plus <;> simp only [Slice, Bool.false_eq_true, ite_false, ite_true] at h j <;>
      nlinarith [congrArg (· * t^2) h, congrArg (· * z^2) j, congrArg (A * ·) equ]
  have zt' := Nat.eq_of_mul_eq_mul_left hn zt
  have : z = t := by nlinarith
  subst t
  exact ⟨Nat.eq_of_mul_eq_mul_right hz eq, rfl⟩

end SquareFull
