module

public import SquareFull.Determinant

@[expose] public section


/-! Remove the gcd and split each reduced entry as a square times a
squarefree coefficient. At primes outside the target, the square root
already contains every prime of the corresponding entry. -/
namespace SquareFull
open Finset UniqueFactorizationMonoid

def Full (a : ℕ) : Prop := 0 < a ∧ ∀ p : ℕ, Nat.Prime p → p ∣ a → p*p ∣ a

def Eqn (plus : Bool) (a b N : ℕ) : Prop :=
  if plus then a+b=N else a=N+b

open scoped Classical in
noncomputable def pairs (plus : Bool) (N X : ℕ) : Finset (ℕ × ℕ) :=
  ((Icc 1 X) ×ˢ (Icc 1 X)).filter fun p => Full p.1 ∧ Full p.2 ∧ Eqn plus p.1 p.2 N

structure Rep (plus : Bool) (N X : ℕ) where
  g : ℕ
  n : ℕ
  A : ℕ
  C : ℕ
  x : ℕ
  z : ℕ
  hg : 0 < g
  hn : 0 < n
  hA : 0 < A
  hC : 0 < C
  hx : 0 < x
  hz : 0 < z
  target : g*n = N
  eqn : Slice plus n A C x z
  cop : (A*x^2).Coprime (C*z^2)
  sqA : Squarefree A
  sqC : Squarefree C
  fa : Full (g*(A*x^2))
  fb : Full (g*(C*z^2))
  ua : g*(A*x^2) ≤ X
  ub : g*(C*z^2) ≤ X

variable {plus : Bool} {N X : ℕ}
namespace Rep
variable (r : Rep plus N X)
def U := r.A*r.x^2
def V := r.C*r.z^2
def pair := (r.g*r.U, r.g*r.V)
lemma pu : 0 < r.U := Nat.mul_pos r.hA (pow_pos r.hx _)
lemma pv : 0 < r.V := Nat.mul_pos r.hC (pow_pos r.hz _)
lemma gu : r.U ≤ X := (Nat.le_mul_of_pos_left _ r.hg).trans r.ua
lemma gv : r.V ≤ X := (Nat.le_mul_of_pos_left _ r.hg).trans r.ub
lemma nd : r.n ∣ N := ⟨r.g, by rw [mul_comm, r.target]⟩
lemma gd : r.g ∣ N := ⟨r.n, r.target.symm⟩
include r in
lemma np : 0 < N := by rw [← r.target]; exact Nat.mul_pos r.hg r.hn
lemma rule : if plus then r.U + r.V = r.n else r.U = r.n + r.V := r.eqn

lemma units : r.n.Coprime r.U ∧ r.n.Coprime r.V := by
  have cop : r.U.Coprime r.V := r.cop
  have h := r.rule
  split at h
  · rw [← h, Nat.coprime_self_add_left, Nat.coprime_add_self_left]
    exact ⟨cop.symm,cop⟩
  · rw [h] at cop ⊢
    rw [Nat.coprime_add_self_left] at cop
    exact ⟨Nat.coprime_self_add_right.mpr cop, cop⟩

def triple : Triple := by
  have h := r.rule
  split at h
  · exact ⟨r.U, r.V, r.n, r.pu, r.pv, h, r.units.1.symm⟩
  · exact ⟨r.n, r.V, r.U, r.hn, r.pv, h.symm, r.units.1⟩

lemma shape : (r.triple.u = r.U ∧ r.triple.v = r.V ∧ r.triple.w = r.n) ∨
    (r.triple.u = r.n ∧ r.triple.v = r.V ∧ r.triple.w = r.U) := by
  cases plus
  · exact Or.inr ⟨rfl,rfl,rfl⟩
  · exact Or.inl ⟨rfl,rfl,rfl⟩

lemma coord_inj (s : Rep plus N X) (hg : r.g = s.g)
    (e : r.triple.coord = s.triple.coord) : r.pair = s.pair := by
  have en : r.n = s.n := Nat.eq_of_mul_eq_mul_left r.hg
    (r.target.trans (by rw [hg, s.target]))
  have h : r.triple.u * s.triple.w = s.triple.u * r.triple.w := by
    exact_mod_cast (div_eq_div_iff (Nat.cast_ne_zero.mpr r.triple.hw.ne')
      (Nat.cast_ne_zero.mpr s.triple.hw.ne')).mp e
  have a := r.rule
  have b := s.rule
  have hU : r.U = s.U := by
    cases plus
    · change r.n * s.U = s.n * r.U at h
      rw [en] at h
      exact (Nat.eq_of_mul_eq_mul_left s.hn h).symm
    · change r.U * s.n = s.U * r.n at h
      rw [en] at h
      exact Nat.eq_of_mul_eq_mul_right s.hn h
  have hV : r.V = s.V := by rw [hU, en] at a; split at a <;> split at b <;> grind
  unfold pair
  rw [hU,hV,hg]

lemma covered {g A x p : ℕ} (sq : Squarefree A) (ha : Full (g*(A*x^2)))
    (pp : Nat.Prime p) (h : p ∣ A*x^2) : p ∣ g ∨ p ∣ x := by
  by_cases hx : p ∣ x
  · exact .inr hx
  have hA := (pp.dvd_mul.mp h).resolve_right (fun d => hx (pp.dvd_of_dvd_pow d))
  have h₂ := ha.2 p pp (dvd_mul_of_dvd_right h _)
  rw [← mul_assoc] at h₂
  have cp := pp.coprime_iff_not_dvd.mpr hx
  have hd := ((cp.mul_left cp).pow_right 2).dvd_of_dvd_mul_right h₂
  left
  by_contra ng
  have pg := pp.coprime_iff_not_dvd.mpr ng
  exact Nat.squarefree_iff_prime_squarefree.mp sq p pp
    ((pg.mul_left pg).dvd_of_dvd_mul_left hd)

lemma cover (p : ℕ) (pp : Nat.Prime p) (h : p ∣ r.triple.terms) :
    p ∣ radical N ∨ p ∣ r.x*r.z := by
  have toB (d : p ∣ N) : p ∣ radical N := by
    rw [Nat.radical_eq_prod_primeFactors]
    exact dvd_prod_of_mem id (Nat.mem_primeFactors.mpr ⟨pp,d,r.np.ne'⟩)
  have hc : p ∣ r.U ∨ p ∣ r.V ∨ p ∣ r.n := by
    unfold Triple.terms at h
    rcases r.shape with ⟨a,b,c⟩ | ⟨a,b,c⟩ <;>
      rw [a,b,c,pp.dvd_mul,pp.dvd_mul] at h <;> tauto
  rcases hc with h | h | h
  · exact (covered r.sqA r.fa pp h).imp (fun d => toB (d.trans r.gd))
      (fun d => dvd_mul_of_dvd_left d _)
  · exact (covered r.sqC r.fb pp h).imp (fun d => toB (d.trans r.gd))
      (fun d => dvd_mul_of_dvd_right d _)
  · exact .inl (toB (h.trans r.nd))

end Rep

theorem reduction (hn : 0 < N) (p : ↥(pairs plus N X)) :
    ∃ r : Rep plus N X, r.pair = p.val := by
  classical
  obtain ⟨⟨a,b⟩,hp⟩ := p
  obtain ⟨hab,ha,hb,eq⟩ := mem_filter.mp hp
  obtain ⟨ha',hb'⟩ := mem_product.mp hab
  let g := a.gcd b
  have hg : 0 < g := Nat.gcd_pos_of_pos_left _ ha.1
  have ga : g*(a/g) = a := Nat.mul_div_cancel' (Nat.gcd_dvd_left _ _)
  have gb : g*(b/g) = b := Nat.mul_div_cancel' (Nat.gcd_dvd_right _ _)
  have gn : g ∣ N := by
    cases plus <;> simp only [Eqn, Bool.false_eq_true, ite_false, ite_true] at eq
    · exact (Nat.dvd_add_iff_left (Nat.gcd_dvd_right a b)).mpr (eq ▸ Nat.gcd_dvd_left a b)
    · rw [← eq]; exact dvd_add (Nat.gcd_dvd_left _ _) (Nat.gcd_dvd_right _ _)
  obtain ⟨n,nt⟩ := gn
  have an := ha.1
  have bn := hb.1
  change 0 < a at an
  change 0 < b at bn
  obtain ⟨A,x,hA,hx,ax,sa⟩ := Nat.sq_mul_squarefree_of_pos
    (show 0 < a/g from Nat.pos_of_ne_zero fun e => by rw [e,mul_zero] at ga; omega)
  obtain ⟨C,z,hC,hz,cz,sc⟩ := Nat.sq_mul_squarefree_of_pos
    (show 0 < b/g from Nat.pos_of_ne_zero fun e => by rw [e,mul_zero] at gb; omega)
  rw [mul_comm] at ax cz
  rw [← ax] at ga
  rw [← cz] at gb
  have sn : 0 < n := Nat.pos_of_ne_zero fun e => by rw [e,mul_zero] at nt; omega
  have sl : Slice plus n A C x z := by
    cases plus <;> simp only [Eqn,Slice,Bool.false_eq_true,ite_true,ite_false] at eq ⊢ <;>
      apply Nat.eq_of_mul_eq_mul_left hg <;> rw [mul_add,ga,gb,← nt] <;> exact eq
  exact ⟨⟨g,n,A,C,x,z,hg,sn,hA,hC,hx,hz,nt.symm,sl,
    by rw [ax,cz]; exact Nat.coprime_div_gcd_div_gcd hg,
    by assumption, by assumption, by rw [ga]; exact ha, by rw [gb]; exact hb,
    by rw [ga]; exact (mem_Icc.mp ha').2, by rw [gb]; exact (mem_Icc.mp hb').2⟩,
    Prod.ext ga gb⟩

end SquareFull
