import SquareFull.Reduction

/-! Canonical square and cube coordinates, including the unit entry. -/
noncomputable section
namespace SquareFull
open Finset
open scoped Classical

structure Coordinates (a : ℕ) where
  x : ℕ
  y : ℕ
  hx : 0 < x
  hy : 0 < y
  sf : Squarefree y
  val : x^2*y^3 = a

variable {a b k : ℕ}

theorem Coordinates.full (c : Coordinates a) : Full a := by
  constructor
  · rw [← c.val]; exact Nat.mul_pos (pow_pos c.hx _) (pow_pos c.hy _)
  intro p hp h
  rw [← c.val] at h ⊢
  rcases hp.dvd_mul.mp h with h | h
  · exact dvd_mul_of_dvd_left (by rw [← sq]; exact pow_dvd_pow_of_dvd (hp.dvd_of_dvd_pow h) 2) _
  · exact dvd_mul_of_dvd_right (by rw [← sq]; exact (pow_dvd_pow_of_dvd
      (hp.dvd_of_dvd_pow h) 2).trans (pow_dvd_pow _ (by decide : 2 ≤ 3))) _

theorem Full.coordinates (h : Full a) : Nonempty (Coordinates a) := by
  obtain ⟨y,z,hy,hz,e,hs⟩ := Nat.sq_mul_squarefree_of_pos h.1
  have hd : y ∣ z := by
    rw [← Nat.prod_primeFactors_of_squarefree hs]
    apply Finset.prod_primes_dvd _ (fun p hp => (Nat.prime_of_mem_primeFactors hp).prime)
    intro p hp
    have pp := Nat.prime_of_mem_primeFactors hp
    have hf : Full (1*(y*z^2)) := by rwa [one_mul,mul_comm,e]
    exact (Rep.covered hs hf pp (dvd_mul_of_dvd_left
      (Nat.dvd_of_mem_primeFactors hp) _)).resolve_left pp.not_dvd_one
  obtain ⟨x,hx⟩ := hd
  refine ⟨x,y,?_,hy,hs,?_⟩
  · exact Nat.pos_of_ne_zero fun h0 => by rw [h0,mul_zero] at hx; omega
  · rw [← e,hx]; ring

private lemma uniqueSq {x y z t : ℕ} (hx : 0 < x) (sy : Squarefree y)
    (st : Squarefree t) (h : x^2*y = z^2*t) : x = z ∧ y = t := by
  let d := x.gcd z
  have hd : 0 < d := Nat.gcd_pos_of_pos_left _ hx
  have hx' : d*(x/d) = x := Nat.mul_div_cancel' (Nat.gcd_dvd_left _ _)
  have hz' : d*(z/d) = z := Nat.mul_div_cancel' (Nat.gcd_dvd_right _ _)
  have cp := (Nat.coprime_div_gcd_div_gcd hd).pow 2 2
  have red : (x/d)^2*y = (z/d)^2*t := by
    apply Nat.eq_of_mul_eq_mul_left (pow_pos hd 2)
    rwa [← mul_assoc, ← mul_assoc, ← mul_pow, ← mul_pow, hx',hz']
  have eqx : x/d = 1 := Nat.isUnit_iff.mp (st _ (by
    rw [← sq]; apply cp.dvd_of_dvd_mul_left; rw [← red]; exact dvd_mul_right _ _))
  have eqz : z/d = 1 := Nat.isUnit_iff.mp (sy _ (by
    rw [← sq]; apply cp.symm.dvd_of_dvd_mul_left; rw [red]; exact dvd_mul_right _ _))
  rw [eqx,mul_one] at hx'
  rw [eqz,mul_one] at hz'
  exact ⟨hx'.symm.trans hz',by simpa [eqx,eqz] using red⟩

theorem Coordinates.unique (c d : Coordinates a) : c.x = d.x ∧ c.y = d.y := by
  have h : (c.x*c.y)^2*c.y = (d.x*d.y)^2*d.y := by
    calc
      _ = c.x^2*c.y^3 := by ring
      _ = d.x^2*d.y^3 := c.val.trans d.val.symm
      _ = _ := by ring
  obtain ⟨e,hy⟩ := uniqueSq (Nat.mul_pos c.hx c.hy) c.sf d.sf h
  rw [hy] at e
  exact ⟨Nat.eq_of_mul_eq_mul_right d.hy e,hy⟩

def root (a : ℕ) := if h : Full a then (Classical.choice h.coordinates).x else 0
def cube (a : ℕ) := if h : Full a then (Classical.choice h.coordinates).y else 0

def Full.canonical (h : Full a) : Coordinates a where
  x := root a
  y := cube a
  hx := by simp only [root,dite_eq_left h]; exact (Classical.choice h.coordinates).hx
  hy := by simp only [cube,dite_eq_left h]; exact (Classical.choice h.coordinates).hy
  sf := by simp only [cube,dite_eq_left h]; exact (Classical.choice h.coordinates).sf
  val := by simp only [root,cube,dite_eq_left h]; exact (Classical.choice h.coordinates).val

lemma Full.root_pos (h : Full a) : 0 < root a := h.canonical.hx
lemma Full.cube_pos (h : Full a) : 0 < cube a := h.canonical.hy
lemma Full.val (h : Full a) : root a ^ 2 * cube a ^ 3 = a := h.canonical.val
lemma Full.root_dvd (h : Full a) : root a ∣ a :=
  dvd_trans (dvd_mul_of_dvd_left (dvd_pow_self _ (by decide : 2 ≠ 0)) _) (dvd_of_eq h.val)

theorem Full.scale (h : Full a) (hk : 0 < k) :
    Full (k^2*a) ∧ root (k^2*a) = k*root a ∧ cube (k^2*a) = cube a := by
  let c : Coordinates (k^2*a) := ⟨k*root a,cube a,Nat.mul_pos hk h.root_pos,
    h.cube_pos,h.canonical.sf,by rw [mul_pow,mul_assoc,h.val]⟩
  exact ⟨c.full,c.full.canonical.unique c⟩

theorem Full.unscale (h : Full a) (hk : 0 < k) (d : k ∣ root a) :
    ∃ b, Full b ∧ k^2*b = a ∧ k*root b = root a ∧ cube b = cube a := by
  obtain ⟨x,hx⟩ := d
  have xp : 0 < x := by
    have p := h.root_pos
    rw [hx] at p
    exact Nat.pos_of_ne_zero fun e => by rw [e,mul_zero] at p; omega
  let b := x^2*cube a^3
  let c : Coordinates b := ⟨x,cube a,xp,h.cube_pos,h.canonical.sf,rfl⟩
  have e : k^2*b = a := by unfold b; rw [← mul_assoc, ← mul_pow, ← hx, h.val]
  have u := c.full.scale hk
  rw [e] at u
  exact ⟨b,c.full,e,u.2.1.symm,u.2.2.symm⟩

end SquareFull
