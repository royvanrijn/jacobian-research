import SquareFull.Canonical

/-! Primitive entries, primitive roots and the exact sum over common squares. -/
noncomputable section
namespace SquareFull
open Finset
open scoped Classical

/-- A triple is encoded by its summands; the third entry is their sum. -/
def triples (X : ℕ) :=
  ((Icc 1 X) ×ˢ (Icc 1 X)).filter fun p =>
    Full p.1 ∧ Full p.2 ∧ Full (p.1+p.2) ∧ p.1+p.2 ≤ X

abbrev Pair := ℕ × ℕ
def cubes (p : Pair) := (cube p.1,cube p.2,cube (p.1+p.2))
def gcd3 (x y z : ℕ) := (x.gcd y).gcd z
def common (p : Pair) := gcd3 (root p.1) (root p.2) (root (p.1+p.2))
def content (p : Pair) := gcd3 p.1 p.2 (p.1+p.2)
def ell (p : Pair) := ((cube p.1).lcm (cube p.2)).lcm (cube (p.1+p.2))
def scale (k : ℕ) (p : Pair) := (k^2*p.1,k^2*p.2)

def primitive (X : ℕ) := (triples X).filter fun p => content p = 1
def primitiveRoots (X : ℕ) := (triples X).filter fun p => common p = 1

variable {p : Pair} {X k : ℕ}

lemma mem_triples : p ∈ triples X ↔
    Full p.1 ∧ Full p.2 ∧ Full (p.1+p.2) ∧ p.1+p.2 ≤ X := by
  refine ⟨fun h => (mem_filter.mp h).2,fun h => mem_filter.mpr ⟨?_,h⟩⟩
  exact mem_product.mpr ⟨mem_Icc.mpr ⟨h.1.1,(Nat.le_add_right _ _).trans h.2.2.2⟩,
    mem_Icc.mpr ⟨h.2.1.1,(Nat.le_add_left _ _).trans h.2.2.2⟩⟩

lemma gcd3_mul (k a b c : ℕ) : gcd3 (k*a) (k*b) (k*c) = k * gcd3 a b c := by
  simp only [gcd3,Nat.gcd_mul_left]

lemma scale_triple (hk : 0 < k) (h : p ∈ triples (X/k^2)) :
    scale k p ∈ triples X ∧ common (scale k p) = k*common p ∧ cubes (scale k p) = cubes p := by
  obtain ⟨a,b,c,hh⟩ := mem_triples.mp h
  obtain ⟨a',ax,ay⟩ := a.scale hk
  obtain ⟨b',bx,by'⟩ := b.scale hk
  obtain ⟨c',cx,cy⟩ := c.scale hk
  rw [mem_triples]
  simp only [scale,common,cubes,← mul_add,ax,bx,cx,ay,by',cy,gcd3_mul]
  exact ⟨⟨a',b',c',by rw [mul_comm]; exact Nat.mul_le_of_le_div _ _ _ hh⟩,trivial,trivial⟩

lemma common_dvd (p : Pair) : common p ∣ root p.1 ∧ common p ∣ root p.2 ∧
    common p ∣ root (p.1+p.2) :=
  ⟨(Nat.gcd_dvd_left _ _).trans (Nat.gcd_dvd_left _ _),
    (Nat.gcd_dvd_left _ _).trans (Nat.gcd_dvd_right _ _),Nat.gcd_dvd_right _ _⟩

lemma unscale_triple (hp : p ∈ triples X) :
    common p ∈ Icc 1 X ∧ ∃ q ∈ primitiveRoots (X / common p ^ 2), scale (common p) q = p := by
  obtain ⟨a,b,c,h⟩ := mem_triples.mp hp
  have hk : 0 < common p := Nat.gcd_pos_of_pos_left _ (Nat.gcd_pos_of_pos_left _ a.root_pos)
  obtain ⟨da,db,dc⟩ := common_dvd p
  refine ⟨mem_Icc.mpr ⟨hk,(Nat.le_of_dvd c.1 (dc.trans c.root_dvd)).trans h⟩,?_⟩
  obtain ⟨u,hu,eu,_⟩ := a.unscale hk da
  obtain ⟨v,hv,ev,_⟩ := b.unscale hk db
  obtain ⟨w,hw,ew,_⟩ := c.unscale hk dc
  have e : scale (common p) (u,v) = p := Prod.ext eu ev
  have sum : common p ^ 2 * (u+v) = p.1+p.2 := by rw [mul_add,eu,ev]
  have uv : u+v = w := Nat.eq_of_mul_eq_mul_left (pow_pos hk 2) (sum.trans ew.symm)
  have f : (u,v) ∈ triples (X / common p ^ 2) := mem_triples.mpr
    ⟨hu,hv,uv.symm ▸ hw,(Nat.le_div_iff_mul_le (pow_pos hk _)).mpr
      (by change (u+v)*_ ≤ _; rw [mul_comm, sum]; exact h)⟩
  have d := (scale_triple hk f).2.1
  rw [e] at d
  exact ⟨(u,v),mem_filter.mpr ⟨f,Nat.eq_of_mul_eq_mul_left hk
    (d.symm.trans (mul_one _).symm)⟩,e⟩

/-- Identity (11). The harmless extension of the sum to X has empty fibers
for k² > X. The extra predicate gives the identity on arbitrary vector sets. -/
theorem commonByRoot (X : ℕ) (S : ℕ → Set (ℕ × ℕ × ℕ)) :
    ((triples X).filter fun p => cubes p ∈ S (common p)).card =
      ∑ k ∈ Icc 1 X, ((primitiveRoots (X/k^2)).filter fun p => cubes p ∈ S k).card := by
  rw [card_eq_sum_card_fiberwise (f := common) (t := Icc 1 X)
    (fun p hp => (unscale_triple (mem_filter.mp hp).1).1)]
  apply sum_congr rfl
  intro k hk
  have pos := (mem_Icc.mp hk).1
  symm
  apply card_bij (fun p _ => scale k p)
  · intro p hp
    obtain ⟨hp,hs⟩ := mem_filter.mp hp
    obtain ⟨hp,hk⟩ := mem_filter.mp hp
    obtain ⟨e,ec,ev⟩ := scale_triple pos hp
    exact mem_filter.mpr ⟨mem_filter.mpr ⟨e,by rwa [ec,hk,mul_one,ev]⟩,by rw [ec,hk,mul_one]⟩
  · intro p _ q _ e
    exact Prod.ext (Nat.eq_of_mul_eq_mul_left (pow_pos pos 2) (congrArg Prod.fst e))
      (Nat.eq_of_mul_eq_mul_left (pow_pos pos 2) (congrArg Prod.snd e))
  · intro p hp
    obtain ⟨hm,he⟩ := mem_filter.mp hp
    subst k
    obtain ⟨hp₀,hs⟩ := mem_filter.mp hm
    obtain ⟨q,hq,e⟩ := (unscale_triple hp₀).2
    have r := (scale_triple (mem_Icc.mp (unscale_triple hp₀).1).1 (mem_filter.mp hq).1).2.2
    rw [e] at r
    exact ⟨q,mem_filter.mpr ⟨hq,r ▸ hs⟩,e⟩

theorem commonSquares (X : ℕ) (S : Set (ℕ × ℕ × ℕ)) :
    ((triples X).filter fun p => cubes p ∈ S).card =
      ∑ k ∈ Icc 1 X, ((primitiveRoots (X/k^2)).filter fun p => cubes p ∈ S).card :=
  commonByRoot X (fun _ => S)

theorem unrestricted (X : ℕ) :
    (triples X).card = ∑ k ∈ Icc 1 X, (primitiveRoots (X/k^2)).card := by
  simpa using commonSquares X Set.univ

lemma gcd_sq (a b : ℕ) (ha : 0 < a) : (a^2).gcd (b^2) = (a.gcd b)^2 := by
  let d := a.gcd b
  have hd : 0 < d := Nat.gcd_pos_of_pos_left _ ha
  have e : d^2 * (a/d)^2 = a^2 := by rw [← mul_pow,Nat.mul_div_cancel' (Nat.gcd_dvd_left _ _)]
  have f : d^2 * (b/d)^2 = b^2 := by rw [← mul_pow,Nat.mul_div_cancel' (Nat.gcd_dvd_right _ _)]
  have cop := (Nat.coprime_div_gcd_div_gcd hd).pow 2 2
  calc
    _ = (d^2*(a/d)^2).gcd (d^2*(b/d)^2) := by rw [e,f]
    _ = _ := by rw [Nat.gcd_mul_left,cop.gcd_eq_one,mul_one]

lemma gcd3_mono {a b c d e f : ℕ} (u : a ∣ d) (v : b ∣ e) (w : c ∣ f) :
    gcd3 a b c ∣ gcd3 d e f :=
  Nat.dvd_gcd ((Nat.gcd_dvd_left _ _).trans
    (Nat.dvd_gcd ((Nat.gcd_dvd_left _ _).trans u) ((Nat.gcd_dvd_right _ _).trans v)))
    ((Nat.gcd_dvd_right _ _).trans w)

theorem content_bounds (hp : p ∈ triples X) :
    common p ^ 2 ∣ content p ∧ content p ∣ common p ^ 2 * ell p ^ 3 := by
  obtain ⟨a,b,c,_⟩ := mem_triples.mp hp
  have sq : gcd3 (root p.1 ^ 2) (root p.2 ^ 2) (root (p.1+p.2) ^ 2) = common p ^ 2 := by
    unfold common gcd3
    rw [gcd_sq _ _ a.root_pos,gcd_sq _ _ (Nat.gcd_pos_of_pos_left _ a.root_pos)]
  have du {x : ℕ} (h : Full x) : root x ^ 2 ∣ x :=
    (dvd_mul_right _ _).trans (dvd_of_eq h.val)
  have dv {x : ℕ} (h : Full x) (d : cube x ∣ ell p) : x ∣ ell p ^ 3 * root x ^ 2 := by
    apply (dvd_of_eq h.val.symm).trans
    rw [mul_comm]
    exact mul_dvd_mul (pow_dvd_pow_of_dvd d _) (dvd_refl _)
  rw [← sq, mul_comm _ (ell p ^ 3), ← gcd3_mul]
  exact ⟨gcd3_mono (du a) (du b) (du c),
    gcd3_mono (dv a ((Nat.dvd_lcm_left _ _).trans (Nat.dvd_lcm_left _ _)))
      (dv b ((Nat.dvd_lcm_right _ _).trans (Nat.dvd_lcm_left _ _)))
      (dv c (Nat.dvd_lcm_right _ _))⟩

end SquareFull
