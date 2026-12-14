module

public import SquareFull.Pointwise

/-! Arithmetic reductions for counting powerful progressions. -/
@[expose] public section
noncomputable section
namespace PowerfulAP
open SquareFull Finset
open scoped Classical

/-- A common factor may have arbitrary extra valuations at primes where
some reduced entry has valuation one. Here we test the entire factor. -/
theorem admissible {ι : Type} [Nonempty ι] (q : ι → ℕ)
    (pos : ∀ i, 0 < q i) (units : ∀ p : ℕ, Nat.Prime p → ∃ i, ¬ p ∣ q i)
    (g : ℕ) :
    (∀ i, Full (g * q i)) ↔ Full g ∧
      ∀ p : ℕ, Nat.Prime p → (∃ i, p ∣ q i ∧ ¬ p*p ∣ q i) → p*p ∣ g := by
  constructor
  · intro h
    obtain ⟨i⟩ := ‹Nonempty ι›
    have hg : Full g := by
      refine ⟨Nat.pos_of_mul_pos_right (h i).1, ?_⟩
      intro p hp hpg
      obtain ⟨j,hj⟩ := units p hp
      rw [← sq]
      exact ((hp.coprime_iff_not_dvd.mpr hj).pow_left 2).dvd_of_dvd_mul_right
        (by simpa only [sq] using (h j).2 p hp (dvd_mul_of_dvd_left hpg _))
    refine ⟨hg, ?_⟩
    rintro p hp ⟨j,hp1,hp2⟩
    apply hg.2 p hp
    by_contra hn
    apply hp2
    simpa only [sq] using
      ((hp.coprime_iff_not_dvd.mpr hn).pow_left 2).dvd_of_dvd_mul_left
        (by simpa only [sq] using (h j).2 p hp (dvd_mul_of_dvd_right hp1 g))
  · rintro ⟨hg,h⟩ i
    refine ⟨Nat.mul_pos hg.1 (pos i), ?_⟩
    intro p hp hd
    rcases hp.dvd_mul.mp hd with hpg | hpq
    · exact dvd_mul_of_dvd_left (hg.2 p hp hpg) _
    by_cases h2 : p*p ∣ q i
    · exact dvd_mul_of_dvd_right h2 _
    exact dvd_mul_of_dvd_left (h p hp ⟨i,hpq,h2⟩) _

theorem quartic (u v : ℕ) :
    16*u^3*(u+2*v) + (u+3*v)^2*(4*u^2+4*u*(u+v)+3*(u+v)^2) = 27*(u+v)^4 := by
  ring

theorem elliptic (u v M r : ℚ) (hu : u ≠ 0)
    (h : u*(u+v)*(u+2*v)*(u+3*v) = M*r^2) :
    let x := 6*M*(v/u)
    (6*M^2*r/u^2)^2 = (x+6*M)*(x+3*M)*(x+2*M) := by
  dsimp
  field_simp
  linear_combination -6*M^3*h

/-- If no product of the selected factors lies in the middle interval,
the three smaller factors have small weighted product. R represents √S,
T represents S^(1/4) and L represents X^λ. -/
theorem outside {A B C W R T L : ℝ} (ha : 1 ≤ A) (hab : A ≤ B)
    (hbc : B ≤ C) (hcw : C ≤ W) (ht : 1 ≤ T) (hl : 1 ≤ L)
    (hr : R = T^2) (hs : A*B*C*W = R^2)
    (miss : ∀ e ∈ ({W,A*B*C,W*B} : Finset ℝ), e < R*L ∨ R*T*L^3 < e) :
    (A*B)^2*C ≤ R*L^5 := by
  have hb := ha.trans hab
  have hc := hb.trans hbc
  have hw := hc.trans hcw
  have rp : 0 < R := by rw [hr]; positivity
  have tp : 0 < T := by linarith
  have lp : 0 < L := by linarith
  have wp : 0 < W := by linarith
  have ap : 0 < A := by linarith
  have bp : 0 < B := by linarith
  have cp : 0 < C := by linarith
  have abp : 0 < A*B := by positivity
  have abc : 0 < A*B*C := mul_pos abp (by linarith)
  have tw : T ≤ W := by
    by_contra! h
    have : A*B*C*W < T*T*T*T := by gcongr <;> linarith
    rw [hs,hr] at this
    nlinarith
  have top : A*B*C ≤ R*T*L^3 := by
    have lt : 1 ≤ L^3 := one_le_pow₀ hl
    apply le_trans _ (le_mul_of_one_le_right (by positivity) lt)
    apply le_of_mul_le_mul_right _ wp
    rw [hs]
    calc R^2 = R*T*T := by rw [hr]; ring
         _ ≤ R*T*W := by gcongr
  have ac := (miss (A*B*C) (by simp)).resolve_right (not_lt.mpr top)
  rcases miss W (by simp) with small | big
  · have bt : B*B < R*L := by
      have aux : B ≤ A*B := le_mul_of_one_le_left bp.le ha
      exact lt_of_le_of_lt (mul_le_mul aux hbc bp.le abp.le) ac
    have b : B ≤ T*L := by
      apply le_of_sq_le_sq _ (by positivity)
      calc B^2 ≤ R*L := by nlinarith
           _ ≤ (T*L)^2 := by rw [hr,mul_pow]; gcongr; nlinarith
    have wb : W*B ≤ R*T*L^3 := by
      calc W*B ≤ R*L*(T*L) := by gcongr
           _ = R*T*L^2 := by ring
           _ ≤ R*T*L^3 := by gcongr; norm_num
    have b2 : B ≤ L^2 := by
      have m := (miss (W*B) (by simp)).resolve_right (not_lt.mpr wb)
      apply le_of_mul_le_mul_left _ (sq_pos_of_pos rp)
      calc R^2*B = A*B*C*(W*B) := by rw [← hs]; ring
           _ ≤ R*L*(R*L) := by gcongr
           _ = R^2*L^2 := by ring
    calc (A*B)^2*C = A*B*(A*B*C) := by ring
         _ ≤ L^2*L^2*(R*L) := by gcongr; linarith
         _ = R*L^5 := by ring
  · have wa : R*T ≤ W := le_trans (le_mul_of_one_le_right (by positivity)
        (one_le_pow₀ hl)) big.le
    have at' : A*B*C ≤ T := by
      apply le_of_mul_le_mul_right _ wp
      rw [hs]
      calc R^2 = T*(R*T) := by rw [hr]; ring
           _ ≤ T*W := by gcongr
    calc (A*B)^2*C ≤ (A*B*C)^2 := by
           rw [mul_pow (A*B)]
           gcongr
           nlinarith
         _ ≤ T^2 := by gcongr
         _ = R := hr.symm
         _ ≤ R*L^5 := le_mul_of_one_le_right rp.le (one_le_pow₀ hl)

/-- Encode a weighted sum or difference by multiplying through by (bc)².
The scaled height is explicit so the estimate also applies to moving coefficients. -/
def weighted (plus : Bool) (b c N X : ℕ) : Finset (ℕ × ℕ) :=
  ((Icc 1 X) ×ˢ (Icc 1 X)).filter fun p =>
    Full p.1 ∧ Full p.2 ∧ Eqn plus (b*p.1) (c*p.2) N

private lemma scale {b c a : ℕ} (hb : 0 < b) (hc : 0 < c) (h : Full a) :
    Full ((b*c)^2 * (b*a)) := by
  refine ⟨by have := h.1; positivity, ?_⟩
  intro p hp hd
  rcases hp.dvd_mul.mp hd with h1 | h2
  · exact dvd_mul_of_dvd_left (by rw [← sq]; exact pow_dvd_pow_of_dvd (hp.dvd_of_dvd_pow h1) 2) _
  rcases hp.dvd_mul.mp h2 with h3 | h4
  · rw [← sq]
    exact dvd_mul_of_dvd_left (pow_dvd_pow_of_dvd (dvd_mul_of_dvd_left h3 _) 2) _
  exact dvd_mul_of_dvd_right (dvd_mul_of_dvd_right (h.2 p hp h4) _) _

theorem weighted_bound {ε : ℝ} (he : 0 < ε) :
    ∃ C : ℝ, 0 < C ∧ ∀ (plus : Bool) (b c N X : ℕ), 0 < b → 0 < c →
      0 < N → 0 < X → N ≤ (b+c)*X →
      ((weighted plus b c N X).card : ℝ) ≤ C * (((b*c)^2*((b+c)*X) : ℕ) : ℝ)^ε := by
  obtain ⟨C,hC,hh⟩ := pointwise he
  refine ⟨C,hC,?_⟩
  intro plus b c N X hb hc hn hx lim
  let k := (b*c)^2
  have hk : 0 < k := by unfold k; positivity
  apply le_trans _ (hh plus (k*N) (k*((b+c)*X)) (by positivity) (by positivity)
    (by have := Nat.mul_le_mul_left k lim; omega))
  apply Nat.cast_le.mpr
  apply card_le_card_of_injOn (fun p : ℕ × ℕ => (k*(b*p.1),k*(c*p.2)))
  · intro p hp
    obtain ⟨hp,h1,h2,eq⟩ := mem_filter.mp hp
    obtain ⟨a,d⟩ := mem_product.mp hp
    have i := (mem_Icc.mp a).2
    have j := (mem_Icc.mp d).2
    have f := scale hb hc h1
    have g := scale hc hb h2
    rw [mul_comm c b] at g
    refine mem_filter.mpr ⟨mem_product.mpr ⟨mem_Icc.mpr ⟨f.1,?_⟩,
      mem_Icc.mpr ⟨g.1,?_⟩⟩,f,g,?_⟩
    · exact Nat.mul_le_mul_left k (Nat.mul_le_mul (Nat.le_add_right b c) i)
    · exact Nat.mul_le_mul_left k (Nat.mul_le_mul (Nat.le_add_left c b) j)
    · unfold Eqn at *
      cases plus <;> simp_all only [Bool.false_eq_true, ite_false, ite_true, ← Nat.mul_add]
  · intro p _ q _ e
    obtain ⟨e1,e2⟩ := Prod.mk.inj e
    exact Prod.ext (Nat.eq_of_mul_eq_mul_left hb (Nat.eq_of_mul_eq_mul_left hk e1))
      (Nat.eq_of_mul_eq_mul_left hc (Nat.eq_of_mul_eq_mul_left hk e2))

end PowerfulAP
