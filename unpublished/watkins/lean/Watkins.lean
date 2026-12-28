import Mathlib.Algebra.Ring.Subring.Basic
import Mathlib.RingTheory.TwoSidedIdeal.Operations
import Mathlib.Algebra.Algebra.Basic
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.RingTheory.PowerSeries.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Algebra.CharP.Lemmas
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! Algebraic steps in "Modular degree and two-Selmer groups".
The geometric and deformation-theoretic premises are not formalized. -/
set_option autoImplicit false
namespace Watkins

section Minors
open Matrix
variable {O k m n : Type*} [CommRing O] [Field k]
  [Fintype m] [DecidableEq m] [Fintype n]
  (π : O →+* k) (p : O)
  (surj : Function.Surjective π)
  (div : ∀ a, π a = 0 → p ∣ a)
  (units : ∀ a, π a ≠ 0 → IsUnit a)

include surj div units in
/-- Reduce a square matrix to rank normal form over the residue field and
lift both changes of basis. The last rows each give one factor of p. -/
theorem detOfRank (A : Matrix m m O) :
    p ^ (Fintype.card m - (A.map π).rank) ∣ A.det := by
  classical
  let M := A.map π
  obtain ⟨V, U, e, hV, hU, h⟩ := M.exists_rank_normal_form
  have lift (B : Matrix m m k) (hb : IsUnit B) :
      ∃ L : Matrix m m O, π.mapMatrix L = B ∧ IsUnit L.det := by
    choose f hf using surj
    have eq : π.mapMatrix (B.map f) = B := by ext; simp [hf]
    refine ⟨B.map f, eq, units _ ?_⟩
    rw [π.map_det, eq]
    exact ((Matrix.isUnit_iff_isUnit_det B).mp hb).ne_zero
  obtain ⟨L, hl, hL⟩ := lift V hV
  obtain ⟨R, hr, hR⟩ := lift U hU
  let N := L * A * R
  have hN : π.mapMatrix N = (fromBlocks 1 0 0 0).submatrix e e := by
    rw [show N = L * A * R from rfl, map_mul, map_mul, hl, hr]
    exact h
  let d : Fin M.rank ⊕ Fin (Fintype.card m - M.rank) → O :=
    Sum.elim (fun _ => 1) (fun _ => p)
  have he (i j : m) : d (e i) ∣ N i j := by
    cases hi : e i with
    | inl a => exact one_dvd _
    | inr b =>
      apply div
      change π.mapMatrix N i j = 0
      rw [hN, submatrix_apply, hi]
      cases e j <;> simp
  choose B hB using he
  have factor : N = Matrix.of (fun i j => d (e i) * B i j) := by
    ext i j
    exact hB i j
  have hp : (∏ i, d (e i)) = p ^ (Fintype.card m - M.rank) := by
    rw [e.prod_comp d, Fintype.prod_sum_type]
    simp [d]
  have dvd : p ^ (Fintype.card m - M.rank) ∣ N.det := by
    have hf : N.det = (∏ i, d (e i)) * (Matrix.of B).det := by
      rw [factor]
      exact Matrix.det_mul_column (fun i => d (e i)) (Matrix.of B)
    rw [hf, hp]
    exact dvd_mul_right _ _
  rw [show N = L * A * R from rfl, det_mul, det_mul, hR.dvd_mul_right,
    hL.dvd_mul_left] at dvd
  exact dvd

include surj div units in
/-- For any maximal minor of a rectangular Jacobian, only the number of
extra columns is lost from the nullity over the residue field. -/
theorem maximalMinor (A : Matrix m n O) (cols : m → n)
    (wide : Fintype.card m ≤ Fintype.card n) :
    p ^ (Module.finrank k (LinearMap.ker (A.map π).mulVecLin) -
      (Fintype.card n - Fintype.card m)) ∣ (A.submatrix id cols).det := by
  apply dvd_trans _ (detOfRank π p surj div units (A.submatrix id cols))
  apply pow_dvd_pow
  have h := (A.map π).rank_submatrix_le id cols
  have ht := (A.map π).mulVecLin.finrank_range_add_finrank_ker
  rw [Module.finrank_pi] at ht
  change (A.map π).rank + _ = _ at ht
  change _ ≤ Fintype.card m - ((A.map π).submatrix id cols).rank
  omega

end Minors

/-- Two inverse branches on the characteristic-two differential quotient. -/
theorem inverseBranches {A : Type*} [Ring A] [CharP A 2]
    (U V : A) (uv : U * V = 1) (vu : V * U = 1)
    (k : ℕ) (h : U ^ (2 ^ k) = 1) :
    (U + V) ^ (2 ^ k) = 0 := by
  have hc : Commute U V := uv.trans vu.symm
  have hv : V ^ (2 ^ k) = 1 := by
    have h' := hc.mul_pow (2 ^ k)
    rw [uv, one_pow, h, one_mul] at h'
    exact h'.symm
  rw [add_pow_char_pow_of_commute _ _ hc, h, hv]
  simpa only [Nat.cast_ofNat, one_add_one_eq_two] using (CharP.cast_eq_zero A 2)

/-- The cofactor accounting for a cone with l columns. -/
theorem cone (l depth : ℤ) :
    (l - 1) * depth - (l - 2) * depth = depth := by
  rw [← sub_mul]
  have h : l - 1 - (l - 2) = 1 := by omega
  rw [h, one_mul]

/-- Assemble the strict estimate from binary nullity, the local
canonical form, the sign, the twist increment and odd characters. -/
theorem strictCount (s loss j k r u t depths c g h extra nullity base target : ℤ)
    (ht : j ≤ t) (hd : r ≤ depths) (hk : 1 ≤ k + u)
    (hn : s - loss - j + (k+r+u+2) + (t+r) - 1 - 3*r - c ≤ nullity)
    (hm : nullity + depths + g + h ≤ base)
    (hl : c - g - h + extra ≤ 2) (he : 0 ≤ extra)
    (hw : base + loss ≤ target) :
    s ≤ target ∧ s + (k+u+t-j+(depths-r)) - 1 + extra ≤ target := by
  omega

/-- In the cyclic case two losses occur, one for the extra column
and one for the orbit. The real class contributes one dimension. -/
theorem cyclicCount (s loss d r u depths c g h nullity base target : ℤ)
    (hu : 1 ≤ u) (hd : r ≤ depths) (hr : s - loss + 1 ≤ d)
    (hn : d + (r+u+2) + r - 3*r - c ≤ nullity)
    (hm : (nullity - 1) + depths + g + h - 1 ≤ base)
    (hl : c - g - h ≤ 2) (hw : base + loss ≤ target) :
    s ≤ target ∧ s + u - 1 + (depths-r) ≤ target := by
  omega

section Fibres
variable {A : Type*} [Ring A]

/-- Matrix-kernel argument after (P). The chosen lifts of the two opposite
matrix units have trace zero. The norm of the commutator is -1. -/
theorem matrixKernel (j : A → A) (a b x : A)
    (anti : ∀ u v, j (u * v) = j v * j u)
    (ha : j a = -a) (hb : j b = -b)
    (hx : j x = -x) (ker : ∀ u, j (x * u) = -(x * u))
    (norm : j (a*b-b*a) * (a*b-b*a) = -1) :
    x = 0 := by
  have move (u : A) : x * u = j u * x := by
    have e := ker u
    rw [anti, hx, mul_neg, neg_inj] at e
    exact e.symm
  have zero : (a*b-b*a) * x = 0 := by
    rw [sub_mul, sub_eq_zero]
    calc
      _ = j a * (j b * x) := by rw [ha, hb, neg_mul, neg_mul, mul_neg, neg_neg, mul_assoc]
      _ = x * (a*b) := by rw [← move, ← mul_assoc, ← move, mul_assoc]
      _ = _ := by rw [move, anti, ha, hb, neg_mul_neg]
  have h := congrArg (fun z => z * x) norm
  simpa [mul_assoc, zero] using h.symm

/-- Subtract the equations for Fi and F, with i its own inverse. -/
theorem inertiaCrossing (F G i : A) (two : (2 : A) = 0)
    (tr : F * i + i * G = F + G) : F * (i-1) = (i-1) * G := by
  have neg (x : A) : -x = x := neg_eq_iff_add_eq_zero.mpr (by rw [← two_mul, two, zero_mul])
  rw [mul_sub, sub_mul, mul_one, one_mul, sub_eq_add_neg, neg, sub_eq_add_neg, neg]
  calc
    _ = F * i + ((F * i + i * G) + G) := by
      rw [tr, add_assoc F, ← two_mul, two, zero_mul, add_zero]
    _ = _ := by rw [← add_assoc, ← add_assoc, ← two_mul, two, zero_mul, zero_add]

/-- Each inertia difference and their product intertwine F and G = F⁻¹.
Moving through two factors shows that the product also commutes with F. -/
theorem inertiaTrace (F G u v : A) (two : (2 : A) = 0)
    (gf : G * F = 1) (hu : F * u = u * G) (hv : F * v = v * G)
    (huv : F * (u*v) = (u*v) * G) :
    (F+G) * (u*v) = 0 := by
  have gu : G * u = u * F := by
    calc
      _ = G * (u * G) * F := by rw [mul_assoc, mul_assoc, gf, mul_one]
      _ = _ := by rw [← hu, ← mul_assoc, gf, one_mul]
  rw [add_mul, huv, ← mul_assoc G, gu, mul_assoc u F, hv, ← mul_assoc u v,
    ← two_mul, two, zero_mul]

/-- A commutation rule u*g = g'*u extends from a generating set. -/
theorem moveAcross (s : Set A) (gen : Subring.closure s = ⊤)
    (u : A) (step : ∀ g ∈ s, ∃ h, u * g = h * u) (x : A) :
    ∃ y, u * x = y * u := by
  have hx : x ∈ Subring.closure s := by rw [gen]; exact Subring.mem_top x
  induction hx using Subring.closure_induction with
  | mem g hg => exact step g hg
  | zero => exact ⟨0, by simp⟩
  | one => exact ⟨1, by simp⟩
  | add a b _ _ h k =>
      obtain ⟨c, hc⟩ := h
      obtain ⟨d, hd⟩ := k
      exact ⟨c+d, by rw [mul_add, hc, hd, add_mul]⟩
  | neg a _ h =>
      obtain ⟨c, hc⟩ := h
      exact ⟨-c, by rw [mul_neg, hc, neg_mul]⟩
  | mul a b _ _ h k =>
      obtain ⟨c, hc⟩ := h
      obtain ⟨d, hd⟩ := k
      exact ⟨c*d, by rw [← mul_assoc, hc, mul_assoc, hd, mul_assoc]⟩


/-- The two-sided ideal generated by the differences is their left span. -/
theorem inertiaSpan (u v : A) (mu : ∀ x, ∃ y, u * x = y * u)
    (mv : ∀ x, ∃ y, v * x = y * v) {x : A}
    (hx : x ∈ TwoSidedIdeal.span ({u,v} : Set A)) :
    ∃ a b, x = a*u + b*v := by
  induction hx using TwoSidedIdeal.span_induction with
  | mem x hx =>
      simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hx
      rcases hx with rfl | rfl
      · exact ⟨1, 0, by simp⟩
      · exact ⟨0, 1, by simp⟩
  | zero => exact ⟨0, 0, by simp⟩
  | add x y _ _ h k =>
      obtain ⟨a,b,rfl⟩ := h
      obtain ⟨c,d,rfl⟩ := k
      exact ⟨a+c,b+d,by noncomm_ring⟩
  | neg x _ h =>
      obtain ⟨a,b,rfl⟩ := h
      exact ⟨-a,-b,by noncomm_ring⟩
  | left_absorb t x _ h =>
      obtain ⟨a,b,rfl⟩ := h
      exact ⟨t*a,t*b,by noncomm_ring⟩
  | right_absorb t x _ h =>
      obtain ⟨a,b,rfl⟩ := h
      obtain ⟨c,hc⟩ := mu t
      obtain ⟨d,hd⟩ := mv t
      exact ⟨a*c,b*d,by rw [add_mul, mul_assoc, hc, mul_assoc b, hd, mul_assoc a c, mul_assoc b d]⟩

/-- (K) at the repeated root. Covers arbitrary elements of the two-sided
ideal, with the commutation rule imposed only on algebra generators. -/
theorem inertiaCube (s : Set A) (gen : Subring.closure s = ⊤)
    (u v : A) (uu : u*u = 0) (vv : v*v = 0) (vu : v*u = u*v)
    (hu : ∀ g ∈ s, ∃ h, u*g = h*u) (hv : ∀ g ∈ s, ∃ h, v*g = h*v)
    {x y z : A} (hx : x ∈ TwoSidedIdeal.span ({u,v} : Set A))
    (hy : y ∈ TwoSidedIdeal.span ({u,v} : Set A))
    (hz : z ∈ TwoSidedIdeal.span ({u,v} : Set A)) :
    x*y*z = 0 := by
  have mu := moveAcross s gen u hu
  have mv := moveAcross s gen v hv
  have pair {w : A} (hw : w ∈ TwoSidedIdeal.span ({u,v} : Set A)) :
      (∃ c, u*w = c*(u*v)) ∧ (∃ d, v*w = d*(u*v)) := by
    obtain ⟨a,b,rfl⟩ := inertiaSpan u v mu mv hw
    obtain ⟨a',ha⟩ := mu a
    obtain ⟨b',hb⟩ := mu b
    obtain ⟨a'',ha'⟩ := mv a
    obtain ⟨b'',hb'⟩ := mv b
    constructor
    · exact ⟨b', by rw [mul_add, ← mul_assoc, ha, mul_assoc, uu, mul_zero, zero_add,
        ← mul_assoc, hb, mul_assoc]⟩
    · exact ⟨a'', by rw [mul_add, ← mul_assoc, ha', mul_assoc, vu, ← mul_assoc v b,
        hb', mul_assoc b'', vv, mul_zero, add_zero]⟩
  obtain ⟨a,b,rfl⟩ := inertiaSpan u v mu mv hx
  obtain ⟨⟨c,hc⟩,⟨d,hd⟩⟩ := pair hy
  obtain ⟨t,ht⟩ := (pair hz).2
  obtain ⟨t',ht'⟩ := mu t
  have wz : u*v*z = 0 := by
    rw [mul_assoc, ht, ← mul_assoc, ht', mul_assoc, ← mul_assoc u, uu, zero_mul, mul_zero]
  rw [add_mul, mul_assoc a, hc, mul_assoc b, hd, add_mul, mul_assoc a, mul_assoc c, wz,
    mul_zero, mul_zero, zero_add, mul_assoc b, mul_assoc d, wz, mul_zero, mul_zero]

end Fibres


section Types
open Matrix
/-- The order-three eigenspace in the exponent-eight supercuspidal case.
Here U is the quadratic twist intertwiner and T is the torus unit. -/
theorem twistParity {k n : Type*} [Field k] [CharZero k] [Fintype n] [DecidableEq n]
    (U T : Matrix n n k) (hu : U.det ≠ 0) (ht : T.det ≠ 0)
    (anti : U * T = -(T * U)) : Even (Fintype.card n) := by
  have eq := congrArg Matrix.det anti
  rw [Matrix.det_neg, Matrix.det_mul, Matrix.det_mul, mul_comm T.det U.det] at eq
  have h : (-1 : k) ^ Fintype.card n = 1 := by
    exact mul_right_cancel₀ (mul_ne_zero hu ht) (eq.symm.trans (one_mul _).symm)
  rcases Nat.even_or_odd (Fintype.card n) with e | o
  · exact e
  · rw [o.neg_one_pow] at h
    norm_num at h
end Types

section Quaternionic
open Matrix
variable {A : Type*} [CommRing A]

/-- Adjoint expansion for the part 2Y of the cocycle, with the inverse
cleared on the right. Scalar terms commute and cancel. -/
theorem adjointModEight {R : Type*} [Ring R] (eight : (8 : R) = 0) (D Y : R) :
    (1 + 2 * D) * (2 * Y) =
      (2 * Y + 4 * (D * Y - Y * D)) * (1 + 2 * D) := by
  calc
    _ = (2 * Y + 4 * (D * Y - Y * D)) * (1 + 2 * D) -
        8 * ((D * Y - Y * D) * D) := by noncomm_ring
    _ = _ := by rw [eight, zero_mul, sub_zero]

/-- The two divided off-diagonal entries in the reduction of (Q3). -/
theorem adjointEntries (two : (2 : A) = 0) (D Y : Matrix (Fin 2) (Fin 2) A) :
    (D * Y - Y * D) 0 1 = D.trace * Y 0 1 + D 0 1 * Y.trace ∧
    (D * Y - Y * D) 1 0 = D.trace * Y 1 0 + D 1 0 * Y.trace := by
  simp only [Matrix.trace, Matrix.diag_apply, Matrix.sub_apply, Matrix.mul_apply,
    Fin.sum_univ_two]
  constructor
  · linear_combination -(D 1 1 * Y 0 1 + D 0 1 * Y 0 0) * two
  · linear_combination -(D 0 0 * Y 1 0 + D 1 0 * Y 1 1) * two

/-- Last coordinates of B²·FC = CF for the law of (Q3).
The map j identifies the residue field with the doubles in O/4. -/
theorem scalarRelation {M : Type*} [AddCommGroup M] (j : A →+ M)
    (inj : Function.Injective j) (two : (2 : A) = 0)
    (yB yF yC : M) (bF vC vF y : A)
    (doubleB : yB + yB = j y)
    (rel : (yB + yB + j y) + (yF + yC + j (bF * vC)) = yC + yF + j vF) :
    vF = bF * vC := by
  have zero : y + y = 0 := by rw [← two_mul, two, zero_mul]
  rw [doubleB, ← map_add, zero, map_zero, zero_add, add_comm yF yC] at rel
  exact inj (add_left_cancel rel.symm)

/-- The only possible normalized scalar line, and its exclusion when bF ≠ cF. -/
theorem scalarConstraint {k : Type*} [Field k] (b c v w : k)
    (nonzero : v ≠ 0 ∨ w ≠ 0) (hb : w = b * v) (hc : w = c * v) :
    v ≠ 0 ∧ b = c ∧ w / v = b := by
  have hv : v ≠ 0 := by
    intro h
    simp [h, hb] at nonzero
  exact ⟨hv, mul_right_cancel₀ hv (hb.symm.trans hc), (div_eq_iff hv).mpr hb⟩

/-- Group by degree in the amplitudes. The denominator-cleared powers of
the residue are the fixed factors p, and only the coefficients a move.
The leading monic term is the unscaled term q. -/
theorem coneSpecialization {ι : Type*} [Fintype ι]
    (q : PowerSeries A) (a p : ι → PowerSeries A)
    (h : PowerSeries.map (Polynomial.C : A →+* Polynomial A) q +
      ∑ i, PowerSeries.rescale (1 + Polynomial.X) (PowerSeries.map Polynomial.C (a i)) *
        PowerSeries.map Polynomial.C (p i) = 0) :
    q + ∑ i, PowerSeries.C (PowerSeries.constantCoeff (a i)) * p i = 0 := by
  let ev := Polynomial.evalRingHom (-1 : A)
  have fixed (v : PowerSeries A) :
      PowerSeries.map ev (PowerSeries.map Polynomial.C v) = v := by
    ext n
    simp [PowerSeries.coeff_map, ev]
  have moving (v : PowerSeries A) :
      PowerSeries.map ev (PowerSeries.rescale (1 + Polynomial.X)
        (PowerSeries.map Polynomial.C v)) = PowerSeries.C (PowerSeries.constantCoeff v) := by
    rw [← PowerSeries.rescale_map, fixed]
    simp [ev]
  have e := congrArg (PowerSeries.map ev) h
  simpa only [map_zero, map_add, map_sum, map_mul, moving, fixed] using e

/-- Test (Q5) against any linear functional killing the three fixed rows,
in particular wedge with their product. Use C₂₁ = l(C₁₁−1) and r = H(1+lw). -/
theorem coneDifferential {k M : Type*} [Field k] [AddCommGroup M] [Module k M]
    (f : M →ₗ[k] k) (t l w H : k) (dt dl dw ds dr : M)
    (ht : t ≠ 0) (hs : ds = l • dt + t • dl)
    (hr : dr = H • (w • dl + l • dw))
    (h₁ : f dt = 0) (h₂ : f ds = 0) (h₃ : f dw = 0) :
    f dr = 0 := by
  have h : t * f dl = 0 := by simpa [hs, h₁] using h₂
  have hl := (mul_eq_zero.mp h).resolve_left ht
  simp [hr, h₃, hl]


/-- The three coordinate tests of (Q7) distinguish conjugations modulo scalars.
The matrices B and C in this lemma are the divided differences D_B and D_C
over the residue field, in the conjugate slicing basis. -/
theorem conjugationRows (B C X : Matrix (Fin 2) (Fin 2) A)
    (diag : C 0 0 = C 1 1) (sep : IsUnit (B 1 1 - B 0 0))
    (lower : IsUnit (C 1 0)) (upper : IsUnit (C 0 1))
    (hc : (X * C - C * X) 1 0 = 0)
    (hb : (X * B - B * X) 0 1 = 0)
    (ha : (X * C - C * X) 0 0 = 0) :
    X = Matrix.scalar (Fin 2) (X 0 0) := by
  simp only [Matrix.sub_apply, Matrix.mul_apply, Fin.sum_univ_two, diag] at hc hb ha
  have hd : X 1 1 = X 0 0 := by
    apply lower.mul_right_cancel
    linear_combination hc
  have hx : X 0 1 = 0 := by
    rw [hd] at hb
    apply sep.mul_right_cancel
    linear_combination hb
  have hy : X 1 0 = 0 := by
    rw [hx] at ha
    apply upper.mul_right_cancel
    linear_combination -ha
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.scalar, hx, hy, hd]


end Quaternionic
section Support
open Matrix
variable {R : Type*} [CommRing R]

/-- At a matrix with separated eigenvalues, any class fixed by conjugation
modulo scalars is a multiple of the class of E₁₁. Clear the inverse first. -/
theorem fixedClass (X : Matrix (Fin 2) (Fin 2) R) (a b c : R)
    (sep : IsUnit (a - b))
    (h : !![a, 0; 0, b] * X - X * !![a, 0; 0, b] =
      c • !![a, 0; 0, b]) :
    X = Matrix.scalar (Fin 2) (X 1 1) + (X 0 0 - X 1 1) • !![1, 0; 0, 0] := by
  have h₁ := congrArg (fun M => M 0 1) h
  have h₂ := congrArg (fun M => M 1 0) h
  simp [Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_two] at h₁ h₂
  have u : X 0 1 = 0 := by
    apply sep.mul_right_cancel
    linear_combination h₁
  have v : X 1 0 = 0 := by
    apply sep.mul_right_cancel
    linear_combination -h₂
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.scalar, u, v]

/-- Preservation of a moving complementary line in the slope chart.
In particular its upper entry vanishes when the diagonal is scalar. -/
theorem markedLine (a b d s l : R)
    (h : !![a, b; 0, d] *ᵥ ![s, 1] = l • ![s, 1]) :
    b = (d - a) * s := by
  have ht := congrFun h 0
  have hb := congrFun h 1
  simp [mulVec, dotProduct, Fin.sum_univ_two] at ht hb
  linear_combination ht - s * hb

/-- The six-trace test on the quotient by translations preserving T.
The separated quotient and its three generators are hypotheses. -/
theorem sixTraces {G : Type*} [Group G] (T : G → R) (s : Fin 3 → G)
    (generate : Subgroup.closure (Set.range s) = ⊤)
    (sep : ∀ a, (∀ h, T (a*h) = T h) → a = 1)
    (ch : ∀ g h, T (g*g*h) = T g * T (g*h) + T h)
    (single : ∀ i, T (s i) = 0)
    (pair : ∀ i j, i < j → T (s i * s j) = 0) (g : G) :
    T g ^ 2 = 0 := by
  have inv (a : G) (ha : T a = 0) : a⁻¹ = a := by
    apply inv_eq_of_mul_eq_one_right
    apply sep
    intro h
    rw [ch, ha, zero_mul, zero_add]
  have ordered (i j : Fin 3) (ij : i < j) : Commute (s i) (s j) := by
    have e := inv _ (pair i j ij)
    rw [_root_.mul_inv_rev, inv _ (single i), inv _ (single j)] at e
    exact e.symm
  have gen (x : G) : x ∈ Subgroup.closure (Set.range s) := by simp [generate]
  have central (i : Fin 3) (x : G) : Commute (s i) x := by
    induction gen x using Subgroup.closure_induction with
    | mem y hy =>
      obtain ⟨j, rfl⟩ := hy
      rcases lt_trichotomy i j with h | rfl | h
      · exact ordered i j h
      · exact Commute.refl _
      · exact (ordered j i h).symm
    | one => exact Commute.one_right _
    | mul _ _ _ _ hx hy => exact hx.mul_right hy
    | inv _ _ hx => exact hx.inv_right
  have all (x : G) : x⁻¹ = x ∧ ∀ y, Commute x y := by
    induction gen x using Subgroup.closure_induction with
    | mem z hz =>
      obtain ⟨i, rfl⟩ := hz
      exact ⟨inv _ (single i), central i⟩
    | one => exact ⟨inv_one, Commute.one_left⟩
    | mul x y _ _ hx hy =>
      refine ⟨?_, fun z => (hx.2 z).mul_left (hy.2 z)⟩
      rw [_root_.mul_inv_rev, hx.1, hy.1, (hy.2 x).eq]
    | inv _ _ hx => exact ⟨congrArg Inv.inv hx.1, fun z => (hx.2 z).inv_left⟩
  have h := ch g 1
  have sq : g*g = 1 := by exact (congrArg (g * ·) (all g).1.symm).trans (mul_inv_cancel g)
  rw [sq, mul_one, mul_one] at h
  rw [pow_two]
  exact add_right_cancel (h.symm.trans (zero_add (T 1)).symm)


/-- Count (C) and the two strict margins for crossing an intersection.
The cohomological, connectedness and dimension bounds are hypotheses. -/
theorem crossingCount (d m u inv rel n h red tr : ℤ)
    (hd : 2*m+u+2 < d) (hi : inv ≤ 1)
    (hr : 3*(1-d-m) + 3*d - 3*m - inv ≤ rel)
    (hn : 2*d + (1+6-2)*m + rel ≤ n) (hc : n-1 ≤ h)
    (hb : (m = 0 ∧ red ≤ d+u+3) ∨ (u+2 < m ∧ red ≤ 2*d-3*m+u+3+m))
    (ht : h-3-m-u ≤ tr) :
    2*d-m+2 ≤ n ∧ red < h ∧ d < tr := by
  omega

end Support


section Homology

variable {H V : Type*} [AddCommGroup H] [AddCommGroup V]

/-- On the lattice H, B/D has image in the elliptic plane. The map p is
pushforward and i its adjoint. We use p ∘ B = D p, the adjoint of B ∘ i = D i. -/
theorem projectorIdentity (B : H →ₗ[ℤ] H) (p : H →ₗ[ℤ] V) (i : V →ₗ[ℤ] H)
    (D m : ℤ) (image : ∀ x, ∃ v, B x = i v)
    (adjoint : ∀ x, p (B x) = D • p x) (degree : ∀ v, p (i v) = m • v)
    (x : H) : m • B x = D • i (p x) := by
  obtain ⟨v, hv⟩ := image x
  have h := congrArg i (adjoint x)
  rw [hv, degree, map_smul, map_smul] at h
  rw [hv]
  exact h

/-- The denominator of the projector is exactly m. Primitivity of the
inclusion gives a linear functional taking value 1 on its image. -/
theorem projectorDenominator (B : H →ₗ[ℤ] H) (p : H →ₗ[ℤ] V) (i : V →ₗ[ℤ] H)
    (D m d : ℤ) (hD : D ≠ 0)
    (identity : ∀ x, m • B x = D • i (p x)) (onto : Function.Surjective p)
    (linear : H →ₗ[ℤ] ℤ) (v : V) (primitive : linear (i v) = 1) :
    (∀ x, ∃ y, d • B x = D • y) ↔ m ∣ d := by
  constructor
  · intro h
    obtain ⟨x, hx⟩ := onto v
    obtain ⟨y, hy⟩ := h x
    have e := congrArg (fun z : H => linear (m • z)) hy
    rw [smul_comm m d, identity, hx, smul_comm m D, map_smul, map_smul,
        primitive, map_smul, map_smul, smul_eq_mul, smul_eq_mul, smul_eq_mul,
        smul_eq_mul, mul_one, mul_comm d D] at e
    exact ⟨linear y, mul_left_cancel₀ hD e⟩
  · rintro ⟨k, rfl⟩ x
    refine ⟨k • i (p x), ?_⟩
    rw [mul_comm m k, mul_smul, identity, smul_comm k D]

end Homology

#print axioms detOfRank
#print axioms maximalMinor
#print axioms inverseBranches
#print axioms cone
#print axioms strictCount
#print axioms cyclicCount
#print axioms matrixKernel
#print axioms inertiaCrossing
#print axioms inertiaTrace
#print axioms moveAcross
#print axioms inertiaSpan
#print axioms inertiaCube
#print axioms twistParity
#print axioms adjointModEight
#print axioms adjointEntries
#print axioms scalarRelation
#print axioms scalarConstraint
#print axioms coneSpecialization
#print axioms coneDifferential
#print axioms conjugationRows
#print axioms fixedClass
#print axioms markedLine
#print axioms sixTraces
#print axioms crossingCount
#print axioms projectorIdentity
#print axioms projectorDenominator
end Watkins
