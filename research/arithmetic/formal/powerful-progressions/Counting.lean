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

set_option maxHeartbeats 800000 in
/-- Limiting exponents in base X^(1/4). If no tested sum gives a
strict saving in the omitted product, only two configurations remain. -/
theorem narrow {a b c d h u : ℝ}
    (ha : 0 ≤ a) (hab : a ≤ b) (hbc : b ≤ c) (hcd : c ≤ d) (hd : d ≤ h)
    (hs : a+b+c+d = 2*u) (hx : h+4*u ≤ 4)
    (fixedS : 1 < 2*u) (pair : 1 < h+(a+b)/2)
    (triple : 1 < h/2+a+b+c/2) :
    let t := fun j : ℝ => (h-j)/2
    let tests := ({d, t a, a+d, b+t a, b+c+t a, c+d, a+b+c, a+b+t a,
      b+d, a+c+t c, a+t a, a+t a+t b, t a+t b+t c} : Finset ℝ)
    (∃ T ∈ tests, u < T ∧ T ≤ 1) ∨
    (a = b ∧ b = c ∧ d = 3*a ∧ d = h) ∨
    (a = d ∧ 1/3 < t a ∧ t a ≤ a) := by
  intro t tests
  apply or_iff_not_imp_left.mpr
  push Not
  intro miss
  have gap (T : ℝ) (mem : T ∈ tests) : T ≤ u ∨ 1 < T :=
    (le_or_gt T u).imp_right (miss T mem)
  have ds := (gap d (by simp [tests])).resolve_right (by linarith)
  have ta := gap (t a) (by simp [tests])
  have abA := gap (a+b+t a) (by simp [tests])
  unfold t at ta abA
  have cap := ta.resolve_right (by linarith)
  by_cases same : a = d
  · right
    have aA := gap (a+t a) (by simp [tests])
    have aAB := gap (a+t a+t b) (by simp [tests])
    have ABC := gap (t a+t b+t c) (by simp [tests])
    unfold t at aA aAB ABC
    have small := aA.resolve_right (by linarith)
    have first := abA.resolve_left (by linarith)
    have second := aAB.resolve_left (by linarith)
    have third := ABC.resolve_left (by linarith)
    unfold t
    exact ⟨same, by linarith, by linarith⟩
  have sep : a < d := lt_of_le_of_ne (by linarith) same
  rcases ds.eq_or_lt with heavy | light
  · left
    have bA := gap (b+t a) (by simp [tests])
    have bcA := gap (b+c+t a) (by simp [tests])
    unfold t at bA bcA
    have low := bA.resolve_right (by linarith)
    have pos : 0 < a := by linarith
    have high := (gap (a+d) (by simp [tests])).resolve_left (by linarith)
    have last := bcA.resolve_right (by linarith)
    exact ⟨by linarith, by linarith, by linarith, by linarith⟩
  · have cd := (gap (c+d) (by simp [tests])).resolve_left (by linarith)
    have abc := (gap (a+b+c) (by simp [tests])).resolve_left (by linarith)
    have low := abA.resolve_right (by linarith)
    have twice : 2*b < h := by linarith
    have bd := (gap (b+d) (by simp [tests])).resolve_right (by linarith)
    have acC := gap (a+c+t c) (by simp [tests])
    unfold t at acC
    rcases acC with small | large <;> exfalso <;> linarith

/-- Positions 0 through 3 are the ordered simple factors, 4 through 7
the root factors in the same order. Equal weights keep distinct positions. -/
def weights (a b c d h : ℝ) : Fin 8 → ℝ :=
  ![a, b, c, d, (h-a)/2, (h-b)/2, (h-c)/2, (h-d)/2]

set_option maxHeartbeats 1500000 in
/-- The direct bounds or a genuine subset of positions suffice at 12/11
in base X^(1/4). Only the displayed point can require equality. -/
theorem threeElevenths {a b c d h u : ℝ}
    (ha : 0 ≤ a) (hab : a ≤ b) (hbc : b ≤ c) (hcd : c ≤ d) (hd : d ≤ h)
    (hs : a+b+c+d = 2*u) (hx : h+4*u ≤ 4) :
    2*u < 12/11 ∨ h+(a+b)/2 < 12/11 ∨ h/2+a+b+c/2 < 12/11 ∨
    ∃ I : Finset (Fin 8), u < ∑ i ∈ I, weights a b c d h i ∧
      (∑ i ∈ I, weights a b c d h i) ≤ 12/11 ∧
      ((∑ i ∈ I, weights a b c d h i) < 12/11 ∨
        (a = 4/11 ∧ b = a ∧ c = a ∧ d = a ∧ h = 12/11)) := by
  by_cases f : 2*u < 12/11
  · exact Or.inl f
  right
  by_cases p : h+(a+b)/2 < 12/11
  · exact Or.inl p
  right
  by_cases q : h/2+a+b+c/2 < 12/11
  · exact Or.inl q
  right
  have H := narrow ha hab hbc hcd hd hs hx (by linarith) (by linarith) (by linarith)
  dsimp only at H
  rcases H with ⟨T, mem, lo, hi⟩ | ⟨ab, bc, da, dh⟩ | ⟨ad, tlo, thi⟩
  · have witness : ∃ I : Finset (Fin 8), (∑ i ∈ I, weights a b c d h i) = T := by
      simp only [mem_insert, mem_singleton] at mem
      rcases mem with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
      · exact ⟨{3}, by norm_num [weights]⟩
      · exact ⟨{4}, by norm_num [weights]⟩
      · exact ⟨{0,3}, by norm_num [weights]⟩
      · exact ⟨{1,4}, by norm_num [weights]⟩
      · exact ⟨{1,2,4}, by norm_num [weights]; ring⟩
      · exact ⟨{2,3}, by norm_num [weights]⟩
      · exact ⟨{0,1,2}, by norm_num [weights]; ring⟩
      · exact ⟨{0,1,4}, by norm_num [weights]; ring⟩
      · exact ⟨{1,3}, by norm_num [weights]⟩
      · exact ⟨{0,2,6}, by norm_num [weights]; ring⟩
      · exact ⟨{0,4}, by norm_num [weights]⟩
      · exact ⟨{0,4,5}, by norm_num [weights]; ring⟩
      · exact ⟨{4,5,6}, by norm_num [weights]; ring⟩
    obtain ⟨I, eq⟩ := witness
    exact ⟨I, by rw [eq]; exact lo, by linarith, Or.inl (by linarith)⟩
  · exfalso
    linarith
  · have eq : (∑ i ∈ ({4,5,6} : Finset (Fin 8)), weights a b c d h i) =
        3*((h-a)/2) := by norm_num [weights]; linarith
    refine ⟨{4,5,6}, by linarith, by linarith, ?_⟩
    apply or_iff_not_imp_left.mpr
    intro tight
    exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

/-- At the balanced point every admissible subset needs at least three
positions to exceed the half-sum of the simple weights. -/
theorem balancedFloor (I : Finset (Fin 8))
    (ok : 8/11 < ∑ i ∈ I, weights (4/11) (4/11) (4/11) (4/11) (12/11) i) :
    (12/11 : ℝ) ≤ ∑ i ∈ I, weights (4/11) (4/11) (4/11) (4/11) (12/11) i := by
  have eq : weights (4/11) (4/11) (4/11) (4/11) (12/11) = fun _ => 4/11 := by
    funext i
    fin_cases i <;> norm_num [weights]
  simp only [eq, sum_const, nsmul_eq_mul] at ok ⊢
  have bound : 2 < (I.card : ℝ) := by linarith
  have nat : 2 < I.card := by exact_mod_cast bound
  have three : (3 : ℝ) ≤ I.card := by exact_mod_cast Nat.succ_le_of_lt nat
  linarith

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
