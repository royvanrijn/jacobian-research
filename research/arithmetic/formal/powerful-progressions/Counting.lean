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

/-- If all three direct counts exceed 2.999 in base X^(1/11), either
a sum costs at most 2.999 with margin 0.001, or the box is balanced. -/
theorem narrow {a b c d h u : ℝ}
    (ha : 0 ≤ a) (hab : a ≤ b) (hbc : b ≤ c) (hcd : c ≤ d) (_hd : d ≤ h)
    (hs : a+b+c+d = 2*u) (hx : h+4*u ≤ 11)
    (fixedS : 2.999 < 2*u) (pair : 2.999 < h+(a+b)/2)
    (triple : 2.999 < h/2+a+b+c/2) :
    let t := fun j : ℝ => (h-j)/2
    let T₁ := d+t d
    let T₂ := T₁+t c
    let T₃ := T₂+t b
    let T₄ := T₃+t a
    (∃ T ∈ ({a+b+c, d, d+b, t a, T₁, T₂, T₃, T₄} : Finset ℝ),
      u+0.001 < T ∧ T ≤ 2.999) ∨
    (0.997 ≤ a ∧ d ≤ 1.002 ∧ 2.998 ≤ h ∧ h ≤ 3.002) := by
  intro t T₁ T₂ T₃ T₄
  apply or_iff_not_imp_left.mpr
  push Not
  intro miss
  have gap (T : ℝ) (mem : T ∈ ({a+b+c, d, d+b, t a, T₁, T₂, T₃, T₄} : Finset ℝ)) :
      T ≤ u+0.001 ∨ 2.999 < T := by
    exact le_or_gt T (u+0.001) |>.imp_right (miss T mem)
  have hc : u/2 ≤ d := by linarith
  have maxD : d < 2.501 := by linarith
  have maxU : u < 2.287 := by linarith
  have hd := (gap d (by simp)).resolve_right (by linarith)
  have abc := gap (a+b+c) (by simp)
  have db := gap (d+b) (by simp)
  have one := gap T₁ (by simp)
  have two := gap T₂ (by simp)
  have three := gap T₃ (by simp)
  have four := gap T₄ (by simp)
  unfold T₄ T₃ T₂ T₁ t at four
  unfold T₃ T₂ T₁ t at three
  unfold T₂ T₁ t at two
  unfold T₁ t at one
  have minU : 1.997 ≤ u := by
    by_contra! hsmall
    have low := abc.resolve_right (by linarith)
    have sb := db.resolve_right (by linarith)
    have sa := gap (t a) (by simp)
    unfold t at sa
    have hh := sa.resolve_right (by linarith)
    rcases one with h1 | h1 <;> linarith
  have h1 := one.resolve_right (by linarith)
  have h4 := four.resolve_left (by linarith)
  have h3 := three.resolve_left (by
    intro bad
    have last : 9*h+a ≤ 8*u+0.006 := by linarith
    have lower : 8.997-3*h-u < a := by linarith
    linarith)
  have h2 := two.resolve_left (by linarith)
  have near : u ≤ 2.007 := by linarith
  have big := abc.resolve_left (by linarith)
  have tiny := db.resolve_right (by linarith)
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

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
