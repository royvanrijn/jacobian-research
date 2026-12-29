import Mathlib.Data.ZMod.Basic
import Mathlib.Algebra.Field.Subfield.Basic
import Mathlib.Algebra.Ring.Subring.Basic
import Mathlib.RingTheory.TwoSidedIdeal.Operations
import Mathlib.Algebra.Algebra.Basic
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.RingTheory.PowerSeries.Basic
import Mathlib.Tactic.NoncommRing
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

section Branches

variable {A : Type*} [CommRing A] [IsDomain A]
  (σ : A ≃+* A) (inv : Function.Involutive σ) (u v : A)
  (first : u - σ u ≠ 0)
  (second : ∀ t, u - σ u ∣ (v - σ v) * t → u - σ u ∣ t)

include inv first second in
/-- An anti-invariant vanishing on the fixed scheme is a difference.
The first two hypotheses on the differences of parameters express regularity. -/
theorem fixedRestriction (z : A) (anti : σ z = -z)
    (van : ∃ a b, z = (u - σ u)*a + (v - σ v)*b) :
    ∃ w, z = w - σ w := by
  obtain ⟨a, b, rfl⟩ := van
  simp only [map_add, map_sub, map_mul, inv u, inv v] at anti
  have rel : (u - σ u)*(a - σ a) + (v - σ v)*(b - σ b) = 0 := by
    linear_combination anti
  obtain ⟨h, hb⟩ := second (σ b - b) ⟨a - σ a, by linear_combination -rel⟩
  have ha : a - σ a = (v - σ v)*h := by
    apply mul_left_cancel₀ first
    linear_combination rel + (v - σ v)*hb
  have hs := congrArg σ hb
  simp only [map_mul, map_sub, inv b, inv u] at hs
  have hf : σ h = h := by
    apply mul_left_cancel₀ first
    linear_combination hs + hb
  refine ⟨u*a + v*b - h*(σ u)*v, ?_⟩
  simp only [map_add, map_sub, map_mul, inv u, hf]
  linear_combination -(σ u)*ha + (σ v)*hb

include inv first second in
/-- Two branches preserving the anti-invariants and agreeing on the
fixed scheme add to zero in the quotient by differences. -/
theorem branchSum (x y : A) (ax : σ x = -x) (ay : σ y = -y)
    (same : ∃ a b, x - y = (u - σ u)*a + (v - σ v)*b) :
    ∃ w, x + y = w - σ w := by
  obtain ⟨w, hw⟩ := fixedRestriction σ inv u v first second (x-y)
    (by rw [map_sub, ax, ay]; ring) same
  exact ⟨w+y, by rw [map_add, ay]; linear_combination hw⟩

end Branches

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

/-- No finiteness assumption on the family of inertia differences.
A minimal nonzero stable subspace lies in every kernel. -/
theorem inertiaFixed {k V ι : Type*} [Field k] [AddCommGroup V] [Module k V]
    [FiniteDimensional k V] [Nontrivial V] (N : ι → V →ₗ[k] V)
    (sq : ∀ i x, N i (N i x) = 0)
    (comm : ∀ i j x, N i (N j x) = N j (N i x)) :
    ∃ x : V, x ≠ 0 ∧ ∀ i, N i x = 0 := by
  let T : Set (Submodule k V) := {W | (∃ x ∈ W, x ≠ 0) ∧
    ∀ i x, x ∈ W → N i x ∈ W}
  obtain ⟨v, hv⟩ := exists_ne (0 : V)
  have ht : (⊤ : Submodule k V) ∈ T := ⟨⟨v, by simp, hv⟩, by simp⟩
  obtain ⟨W, ⟨⟨x, hx, ne⟩, stable⟩, minimal⟩ :=
    (InvImage.wf (fun U : Submodule k V => Module.finrank k U) wellFounded_lt).has_min T ⟨⊤, ht⟩
  refine ⟨x, ne, fun i => ?_⟩
  by_contra hn
  apply minimal (W ⊓ LinearMap.ker (N i))
  · refine ⟨⟨N i x, ⟨stable i x hx, LinearMap.mem_ker.mpr (sq i x)⟩, hn⟩, ?_⟩
    rintro j y ⟨hy, hz⟩
    exact ⟨stable j y hy, LinearMap.mem_ker.mpr (by
      rw [comm, LinearMap.mem_ker.mp hz, map_zero])⟩
  · apply Submodule.finrank_lt_finrank_of_lt
    exact lt_of_le_not_ge inf_le_left (fun h => hn (LinearMap.mem_ker.mp (h hx).2))


/-- The two component weights with varying determinant force the
generic lengths of the one-sign exponent-five fibre. -/
theorem splitLengths (r s : ℕ) (mult : 8*r + 6*s = 28) : r = 2 ∧ s = 2 := by
  omega

/-- At seven the same comparison only needs to force evenness on the cone. -/
theorem coneParity (r s : ℕ) (mult : 2*r + s = 12) : 2 ∣ s := by
  omega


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
/-- Pair the four roots of the three-division polynomial. The two
monic quadratics have linear coefficients -t and t, constants p and q.
The product difference detects pair exchange in (Tw). -/
theorem pairResolvent {R : Type*} [CommRing R] (A B p q t d : R)
    (quad : p + q - t^2 = 2*A) (lin : t*(p-q) = 4*B)
    (constant : 3*p*q = -A^2) (root : d = 2*A - 3*(p+q)) :
    9*(p-q)^2 = d^2 - 4*A*d + 16*A^2 ∧ d^3 = -16*(4*A^3 + 27*B^2) := by
  have sq : 9*(p-q)^2 = d^2 - 4*A*d + 16*A^2 := by
    rw [root]
    linear_combination -12 * constant
  have sum : d + 4*A = -3*t^2 := by
    rw [root]
    linear_combination -3 * quad
  refine ⟨sq, ?_⟩
  calc
    d^3 = (d + 4*A)*(d^2 - 4*A*d + 16*A^2) - 64*A^3 := by ring
    _ = -27*(t*(p-q))^2 - 64*A^3 := by rw [← sq, sum]; ring
    _ = -16*(4*A^3 + 27*B^2) := by rw [lin]; ring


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

/-- The decomposition of the inertia element in (A). The coefficients i,j
witness membership of the last entry in (4,q). -/
theorem inertiaDecomposition (q r a b c d i j : A)
    (h : b - q*c = 4*i + q*j) :
    (2 : A) • !![a, b; c, d] =
      (2*d) • (1 : Matrix (Fin 2) (Fin 2) A) +
      (2*c) • !![r, q; 1, 0] + (a - d - r*c) • !![2, 0; 0, 0] +
      i • !![0, 8; 0, 0] +
      j • (!![2, 0; 0, 0] * !![r, q; 1, 0] - r • !![2, 0; 0, 0]) := by
  ext s t
  fin_cases s <;> fin_cases t <;>
    simp <;> try ring1
  linear_combination 2 * h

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

/-- In (Q3) subtract the lifted Kummer cocycle u. Multiplication by the
cyclotomic character is trivial on the image of the doubling map j. -/
theorem dividedCup {G M : Type*} [Mul G] [AddCommGroup M] (j : A →+ M)
    (inj : Function.Injective j) (χ : G → M →+ M)
    (fixed : ∀ g a, χ g (j a) = j a) (y u : G → M) (b v w : G → A)
    (formula : ∀ g h, y (g*h) = y g + χ g (y h) + j (b g * v h))
    (lift : ∀ g h, u (g*h) = u g + χ g (u h))
    (diff : ∀ g, y g = u g + j (w g)) (g h : G) :
    w (g*h) = w g + w h + b g * v h := by
  have e := formula g h
  rw [diff, diff, diff, lift, map_add, fixed, add_add_add_comm (u g) (j (w g)),
    add_assoc (u g + χ g (u h))] at e
  apply inj
  rw [map_add, map_add]
  exact add_left_cancel e

/-- The only possible normalized scalar line, and its exclusion when bF ≠ cF. -/
theorem scalarConstraint {k : Type*} [Field k] (b c v w : k)
    (nonzero : v ≠ 0 ∨ w ≠ 0) (hb : w = b * v) (hc : w = c * v) :
    v ≠ 0 ∧ b = c ∧ w / v = b := by
  have hv : v ≠ 0 := by
    intro h
    simp [h, hb] at nonzero
  exact ⟨hv, mul_right_cancel₀ hv (hb.symm.trans hc), (div_eq_iff hv).mpr hb⟩

/-- Group the cone series by total degree in its three amplitudes.
An invariant series has only its constant term. The polynomial variable
records the scaling increment in each degree. -/
theorem coneScaling (q : PowerSeries A)
    (h : PowerSeries.rescale (1 + Polynomial.X)
          (PowerSeries.map (Polynomial.C : A →+* Polynomial A) q) =
          PowerSeries.map Polynomial.C q) :
    q = PowerSeries.C (PowerSeries.constantCoeff q) := by
  let ev := Polynomial.evalRingHom (-1 : A)
  have fixed : PowerSeries.map ev (PowerSeries.map Polynomial.C q) = q := by
    ext n
    simp [PowerSeries.coeff_map, ev]
  have e := congrArg (PowerSeries.map ev) h
  rw [← PowerSeries.rescale_map, fixed] at e
  simpa [ev] using e.symm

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


/-- The trace in (Q6) over the vertical DVR. Here π reduces P_* to the product
of its residue fields, D is the differential matrix and M gives multiplication
in a free basis. The basis 1,x of the quadratic algebra gives the two blocks. -/
theorem quarterTrace {P S n : Type*} [CommRing P] [CommRing S]
    [Fintype n] [DecidableEq n] (π : P →+* S) (div : ∀ t, π t = 0 → 2 ∣ t)
    (M : P →+* Matrix n n A) (D : Matrix (Fin 4) (Fin 4) P)
    (h : (π.mapMatrix D).det = 0) :
    ∃ j : P, D.det = 2 * j ∧ ∀ a b q : P,
      (Matrix.fromBlocks (M (D.det * a)) (M (D.det * q * b))
        (M (D.det * b)) (M (D.det * a))).trace = 4 * (M (j * a)).trace := by
  obtain ⟨j, hj⟩ := div D.det (by rw [π.map_det]; exact h)
  refine ⟨j, hj, ?_⟩
  intro a b q
  rw [hj, mul_assoc 2 j a, two_mul (j * a), map_add]
  simp only [Matrix.trace, Matrix.diag_apply, Fintype.sum_sum_type,
    Matrix.fromBlocks_apply₁₁, Matrix.fromBlocks_apply₂₂, Matrix.add_apply,
    Finset.sum_add_distrib]
  ring


/-- In a triangular basis at distinct roots conjugation by B/x fixes
C and has nonzero derivative on the normalized Frobenius. -/
theorem distinctOrbit {k : Type*} [Field k] (u b c a d f : k)
    (hb : b ≠ 0) (sep : d ≠ a) :
    let U := !![u, b; 0, u]
    let V := !![1, c; 0, 1]
    let F := !![a, f; 0, d]
    U * V = V * U ∧ (U * F - F * U) 0 1 ≠ 0 := by
  dsimp only
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_two]
    ring
  · simp
    intro h
    apply mul_ne_zero hb (sub_ne_zero.mpr sep)
    linear_combination h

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

/-- The alternating pairing transforms by the determinant, even integrally. -/
theorem alternatingPairing (G : Matrix (Fin 2) (Fin 2) R) :
    Gᵀ * !![0, 1; -1, 0] * G = G.det • !![0, 1; -1, 0] := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_two, Matrix.det_fin_two] <;> ring

/-- The contragredient twisted by the determinant is the original action
in the basis given by the alternating pairing. No division by two occurs. -/
theorem dualTwist (G H : Matrix (Fin 2) (Fin 2) R) (gh : G * H = 1) :
    (G.det • Hᵀ) * !![0, 1; -1, 0] = !![0, 1; -1, 0] * G := by
  rw [smul_mul_assoc, ← mul_smul_comm, ← alternatingPairing G,
    ← Matrix.mul_assoc, ← Matrix.mul_assoc, ← Matrix.transpose_mul, gh,
    Matrix.transpose_one, Matrix.one_mul]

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

/-- Clear the inverse of the group commutator C by C * (V * U) = U * V. -/
theorem commutatorCut (U V C : Matrix (Fin 2) (Fin 2) R)
    (hu : U.det = 1) (hv : V.det = 1) (hc : C * (V * U) = U * V) :
    (U * V - V * U).det = 2 - C.trace := by
  have hd := congrArg Matrix.det hc
  simp only [Matrix.det_mul, hu, hv, mul_one] at hd
  rw [← hc, show C * (V * U) - V * U = (C - 1) * (V * U) by rw [sub_mul, one_mul],
      det_mul, det_mul, hv, hu, mul_one, mul_one]
  simp [Matrix.det_fin_two, Matrix.trace, Fin.sum_univ_two] at hd ⊢
  linear_combination hd

/-- If the first generator is nontrivial unipotent, put it in Jordan form.
This test applied to each other generator forces the same invariant line. -/
theorem jordanCut {k : Type*} [Field k] (a : k) (V : Matrix (Fin 2) (Fin 2) k)
    (h : (!![a, 1; 0, a] * V - V * !![a, 1; 0, a]).det = 0) : V 1 0 = 0 := by
  suffices hh : (V 1 0)^2 = 0 from sq_eq_zero_iff.mp hh
  simp [Matrix.det_fin_two, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_two] at h
  linear_combination -h

/-- When the first generator is scalar, the remaining pair may instead
have a member with distinct eigenvalues. Either coordinate line suffices. -/
theorem diagonalCut {k : Type*} [Field k] (a b : k) (V : Matrix (Fin 2) (Fin 2) k)
    (sep : a ≠ b) (h : (!![a, 0; 0, b] * V - V * !![a, 0; 0, b]).det = 0) :
    V 0 1 = 0 ∨ V 1 0 = 0 := by
  rw [← mul_eq_zero]
  apply (mul_eq_zero.mp (show (a-b)^2 * (V 0 1 * V 1 0) = 0 from ?_)).resolve_left
    (pow_ne_zero _ (sub_ne_zero.mpr sep))
  simp [Matrix.det_fin_two, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_two] at h
  linear_combination h

/-- A common denominator may vary with the vector and depth.
If the two integral actions agree on the test submodule, their
difference vanishes to each depth on the whole lattice. -/
theorem depthDescent {R W : Type*} [CommRing R] [AddCommGroup W] [Module R W]
    (p : R) (cancel : Function.Injective (fun w : W => p • w))
    (S : Submodule R W) (A B : Module.End R W)
    (test : ∀ x ∈ S, A x = B x)
    (approx : ∀ (y : W) (n : ℕ), ∃ (r : ℕ) (x : S) (z : W),
      p^r • y = x.val + p^(r+n) • z) (y : W) (n : ℕ) :
    ∃ z : W, A y - B y = p^n • z := by
  have inj (r : ℕ) : Function.Injective (fun w : W => p^r • w) := by
    induction r with
    | zero => simp [Function.Injective]
    | succ r ih =>
      rw [pow_succ']
      exact fun _ _ h => ih (cancel (by simpa only [mul_smul] using h))
  obtain ⟨r, x, z, h⟩ := approx y n
  refine ⟨A z - B z, inj r ?_⟩
  change p^r • (A y - B y) = p^r • p^n • (A z - B z)
  rw [smul_sub, ← A.map_smul, ← B.map_smul, h, map_add, map_add, test x x.property,
    add_sub_add_left_eq_sub, map_smul, map_smul, ← smul_sub, pow_add, mul_smul]


/-- In a finite part of a branch, the last two levels generate
modulo the translation difference X. Bound the fixed vectors of
a higher translation by applying successive powers to this sum. -/
theorem branchKernel {k V : Type*} [Field k] [AddCommGroup V] [Module k V]
    [FiniteDimensional k V] (X : Module.End k V) (P : Submodule k V)
    (gens : LinearMap.range X ⊔ P = ⊤) (small : Module.finrank k P ≤ 2) (n : ℕ) :
    Module.finrank k (LinearMap.ker (X^n)) ≤ 2*n := by
  induction n with
  | zero =>
    simp
    exact LinearMap.ker_eq_bot.mpr (fun x y h => h)
  | succ n ih =>
    have step : LinearMap.range (X^n) =
        LinearMap.range (X^(n+1)) ⊔ P.map (X^n) := by
      conv_lhs => rw [← Submodule.map_top, ← gens, Submodule.map_sup]
      rw [pow_succ, ← LinearMap.range_comp]
      rfl
    have bound := Submodule.finrank_sup_add_finrank_inf_eq
        (LinearMap.range (X^(n+1))) (P.map (X^n))
    rw [← step] at bound
    have h := Submodule.finrank_map_le (X^n) P
    have h₀ := LinearMap.finrank_range_add_finrank_ker (X^n)
    have h₁ := LinearMap.finrank_range_add_finrank_ker (X^(n+1))
    omega


/-- Reconstruct the original matrices B in Section 11. In the eigenbasis of z
the matrices A are multiplicative and both off-diagonal lists are nonzero.
Normalize the two eigenvectors to give P diagonal entries one. Beyond the
traces and the two roots, three field elements suffice in every characteristic. -/
theorem traceFrame {G F : Type*} [Mul G] [Field F]
    (A B : G → Matrix (Fin 2) (Fin 2) F) (P : Matrix (Fin 2) (Fin 2) F)
    (mul : ∀ g h, A (g * h) = A g * A h)
    (basis : ∀ g, B g * P = P * A g) (unit : P.det ≠ 0)
    (p₀ : P 0 0 = 1) (p₁ : P 1 1 = 1)
    (z : G) (l r : F) (diag : A z = !![l, 0; 0, r]) (sep : l ≠ r)
    (upper : ∃ i, A i 0 1 ≠ 0) (lower : ∃ j, A j 1 0 ≠ 0) :
    ∃ X : Finset F, X.card ≤ 3 ∧ ∀ K : Subfield F,
      l ∈ K → r ∈ K → (∀ g, (B g).trace ∈ K) → (∀ x ∈ X, x ∈ K) →
      ∀ g a b, B g a b ∈ K := by
  classical
  obtain ⟨i, hi⟩ := upper
  obtain ⟨j, hj⟩ := lower
  refine ⟨{P 0 1, P 1 0, A i 0 1}, ?_, ?_⟩
  · have step := Finset.card_insert_le (P 0 1) ({P 1 0, A i 0 1} : Finset F)
    have pair := Finset.card_insert_le (P 1 0) ({A i 0 1} : Finset F)
    rw [Finset.card_singleton] at pair
    omega
  intro K hl hr tr extra
  have Pmem (a b) : P a b ∈ K := by
    fin_cases a <;> fin_cases b
    · exact p₀.symm ▸ K.one_mem
    · exact extra _ (by simp)
    · exact extra _ (by simp)
    · exact p₁.symm ▸ K.one_mem
  have dmem : P.det ∈ K := by
    rw [Matrix.det_fin_two]
    exact K.sub_mem (K.mul_mem (Pmem _ _) (Pmem _ _)) (K.mul_mem (Pmem _ _) (Pmem _ _))
  have inK {a b : F} (hb : b ≠ 0) (bk : b ∈ K) (h : b * a ∈ K) : a ∈ K := by
    simpa only [mul_div_cancel_left₀ _ hb] using K.div_mem h bk
  have recover (g : G) : P * A g * P.adjugate = P.det • B g := by
    rw [← basis g, Matrix.mul_assoc, Matrix.mul_adjugate, Matrix.mul_smul, Matrix.mul_one]
  have td (g : G) : A g 0 0 + A g 1 1 ∈ K := by
    have e := congrArg Matrix.trace (recover g)
    rw [Matrix.trace_mul_cycle, Matrix.adjugate_mul, Matrix.smul_mul, Matrix.one_mul,
        Matrix.trace_smul, Matrix.trace_smul, smul_eq_mul, smul_eq_mul] at e
    have ht : (A g).trace ∈ K := by rw [mul_left_cancel₀ unit e]; exact tr g
    simpa [Matrix.trace, Fin.sum_univ_two] using ht
  have first (g : G) : A g 0 0 ∈ K := by
    have t := td (z*g)
    simp [mul, diag, Matrix.mul_apply, Fin.sum_univ_two] at t
    apply inK (sub_ne_zero.mpr sep) (K.sub_mem hl hr)
    rw [show (l-r) * A g 0 0 =
      (l * A g 0 0 + r * A g 1 1) - r * (A g 0 0 + A g 1 1) by ring]
    exact K.sub_mem t (K.mul_mem hr (td g))
  have pair (g h : G) : A g 0 1 * A h 1 0 ∈ K := by
    have t := first (g*h)
    rw [mul, Matrix.mul_apply, Fin.sum_univ_two] at t
    simpa using K.sub_mem t (K.mul_mem (first g) (first h))
  have cmem (g : G) : A g 1 0 ∈ K := inK hi (extra _ (by simp)) (pair i g)
  have Amem (g : G) (a b) : A g a b ∈ K := by
    fin_cases a <;> fin_cases b
    · exact first g
    · exact inK hj (cmem j) (by rw [mul_comm]; exact pair g j)
    · exact cmem g
    · simpa using K.sub_mem (td g) (first g)
  have Qmem (a b) : P.adjugate a b ∈ K := by
    rw [Matrix.adjugate_fin_two]
    fin_cases a <;> fin_cases b <;> simp [Pmem]
  have prod {X Y : Matrix (Fin 2) (Fin 2) F} (hX : ∀ a b, X a b ∈ K)
      (hY : ∀ a b, Y a b ∈ K) (a b) : (X * Y) a b ∈ K := by
    rw [Matrix.mul_apply, Fin.sum_univ_two]
    exact K.add_mem (K.mul_mem (hX _ _) (hY _ _)) (K.mul_mem (hX _ _) (hY _ _))
  intro g a b
  apply inK unit dmem
  have h := prod (prod Pmem (Amem g)) Qmem a b
  rw [recover] at h
  exact h

/-- Degree count over squares in Section 11. Take k to be the squares
of the ambient field F and Y a basis of the trace field K over its squares.
Only the resulting spanning property over k is needed. Adjoining each
element of X at most doubles the dimension, including inseparable cases. -/
theorem squareDegree {k F : Type*} [Field k] [Field F] [Algebra k F]
    [FiniteDimensional k F] (sq : ∀ a : F, ∃ t : k, algebraMap k F t = a * a)
    (K : Subfield F) (Y X : Finset F) (inside : ∀ a ∈ Y, a ∈ K)
    (cover : ∀ a ∈ K, a ∈ Submodule.span k (Y : Set F))
    (gen : ∀ L : Subfield F, (∀ t, algebraMap k F t ∈ L) → K ≤ L →
      (∀ a ∈ X, a ∈ L) → L = ⊤) :
    Module.finrank k F ≤ 2 ^ X.card * Y.card := by
  classical
  let stable (V : Submodule k F) (a : F) := ∀ b ∈ V, a * b ∈ V
  have build (S : Finset F) : ∃ V : Submodule k F,
      1 ∈ V ∧ (∀ a ∈ K, stable V a) ∧ (∀ a ∈ S, stable V a) ∧
        Module.finrank k V ≤ 2 ^ S.card * Y.card := by
    induction S using Finset.induction_on with
    | empty =>
      refine ⟨Submodule.span k (Y : Set F), cover 1 K.one_mem, ?_, by simp, ?_⟩
      · intro a ha b hb
        induction hb using Submodule.span_induction with
        | mem b h => exact cover _ (K.mul_mem ha (inside b h))
        | zero => simp
        | add x y _ _ hx hy => rw [mul_add]; exact Submodule.add_mem _ hx hy
        | smul t x _ h => rw [mul_smul_comm]; exact Submodule.smul_mem _ t h
      · rw [Finset.card_empty, pow_zero, one_mul]
        exact finrank_span_finset_le_card (R := k) Y
    | @insert x S hx ih =>
      obtain ⟨V, one, hk, hs, size⟩ := ih
      let f := LinearMap.mulLeft k x
      let W := V ⊔ V.map f
      have left : V ≤ W := le_sup_left
      have right (b : F) (hb : b ∈ V) : x * b ∈ W :=
        (show V.map f ≤ W from le_sup_right) (Submodule.mem_map.mpr ⟨b, hb, rfl⟩)
      have step (a) (ha : stable V a) : stable W a := by
        intro b hb
        obtain ⟨u, hu, _, ⟨v, hv, rfl⟩, rfl⟩ := Submodule.mem_sup.mp hb
        change a * (u + x * v) ∈ W
        rw [mul_add, mul_left_comm a x]
        exact W.add_mem (left (ha u hu)) (right _ (ha v hv))
      refine ⟨W, left one, fun a ha => step a (hk a ha), ?_, ?_⟩
      · intro a ha
        rcases Finset.mem_insert.mp ha with rfl | ha
        · intro b hb
          obtain ⟨u, hu, _, ⟨v, hv, rfl⟩, rfl⟩ := Submodule.mem_sup.mp hb
          obtain ⟨t, ht⟩ := sq a
          change a * (u + a * v) ∈ W
          rw [mul_add, ← mul_assoc, ← ht, ← Algebra.smul_def]
          exact W.add_mem (right u hu) (left (V.smul_mem t hv))
        · exact step a (hs a ha)
      · rw [Finset.card_insert_of_notMem hx, pow_succ, mul_right_comm]
        have h := Submodule.finrank_add_le_finrank_add_finrank V (V.map f)
        have h' := Submodule.finrank_map_le f V
        apply le_trans h
        omega
  obtain ⟨V, one, hk, hx, size⟩ := build X
  let L : Subfield F :=
    { carrier := stable V
      zero_mem' := by intro b _; simp
      one_mem' := by intro b hb; simpa
      add_mem' := by
        intro a b ha hb u hu
        rw [add_mul]
        exact V.add_mem (ha u hu) (hb u hu)
      neg_mem' := by intro a ha u hu; rw [neg_mul]; exact V.neg_mem (ha u hu)
      mul_mem' := by intro a b ha hb u hu; rw [mul_assoc]; exact ha _ (hb u hu)
      inv_mem' := by
        intro a ha u hu
        obtain ⟨t, ht⟩ := sq a
        have h := V.smul_mem t⁻¹ (ha u hu)
        rw [Algebra.smul_def, map_inv₀, ht, mul_inv, ← mul_assoc] at h
        by_cases nz : a = 0
        · simp [nz]
        · rw [mul_assoc a⁻¹ a⁻¹ a, inv_mul_cancel₀ nz, mul_one] at h
          exact h }
  have full : L = ⊤ := gen L (by
    intro t u hu
    rw [← Algebra.smul_def]
    exact V.smul_mem t hu) (fun {a} ha => hk a ha) hx
  have all : V = ⊤ := by
    apply top_unique
    intro a _
    have ha : stable V a := show a ∈ L from full.symm ▸ Subfield.mem_top a
    simpa using ha 1 one
  rw [all, finrank_top] at size
  exact size

/-- The completed chart loses at most three dimensions plus the marks.
The field generation statement from the completed coordinates and the
two degrees supplied by power series normalization are hypotheses. -/
theorem crossingDimension {G k F : Type*} [Mul G] [Field k] [Field F] [Algebra k F]
    [FiniteDimensional k F] (sq : ∀ a : F, ∃ t : k, algebraMap k F t = a * a)
    (A B : G → Matrix (Fin 2) (Fin 2) F) (P : Matrix (Fin 2) (Fin 2) F)
    (mul : ∀ g h, A (g * h) = A g * A h)
    (basis : ∀ g, B g * P = P * A g) (unit : P.det ≠ 0)
    (p₀ : P 0 0 = 1) (p₁ : P 1 1 = 1)
    (z : G) (l r : F) (diag : A z = !![l, 0; 0, r]) (sep : l ≠ r)
    (upper : ∃ i, A i 0 1 ≠ 0) (lower : ∃ j, A j 1 0 ≠ 0)
    (K : Subfield F) (hl : l ∈ K) (hr : r ∈ K) (tr : ∀ g, (B g).trace ∈ K)
    (Y marks : Finset F) (inside : ∀ a ∈ Y, a ∈ K)
    (cover : ∀ a ∈ K, a ∈ Submodule.span k (Y : Set F))
    (gen : ∀ L : Subfield F, (∀ t, algebraMap k F t ∈ L) → (∀ g a b, B g a b ∈ L) →
      (∀ a ∈ marks, a ∈ L) → L = ⊤)
    (c d m : ℕ) (fdeg : Module.finrank k F = 2 ^ c)
    (kdeg : Y.card = 2 ^ d) (lines : marks.card ≤ m) :
    c ≤ d + 3 + m := by
  classical
  obtain ⟨X, small, reconstruct⟩ :=
    traceFrame A B P mul basis unit p₀ p₁ z l r diag sep upper lower
  have bound : Module.finrank k F ≤ 2 ^ (X ∪ marks).card * Y.card := by
    apply squareDegree sq K Y (X ∪ marks) inside cover
    intro L base le extra
    refine gen L base (reconstruct L (le hl) (le hr) (fun g => le (tr g)) ?_) ?_
    · exact fun a ha => extra _ (Finset.mem_union.mpr (.inl ha))
    · exact fun a ha => extra _ (Finset.mem_union.mpr (.inr ha))
  rw [fdeg, kdeg, ← pow_add] at bound
  have e := (pow_le_pow_iff_right₀ (by decide : (1 : ℕ) < 2)).mp bound
  have h := Finset.card_union_le X marks
  omega

/-- Count (C) and the two strict margins for crossing an intersection.
The cohomological, connectedness and dimension bounds are hypotheses. -/
theorem crossingCount (d m u rel n h red tr : ℤ)
    (hd : 2*m+u+1 < d)
    (hr : 3*(1-d-m) + 3*d - 3*m ≤ rel)
    (hn : 2*d + (1+6-2)*m + rel ≤ n) (hc : n-1 ≤ h)
    (hb : (m = 0 ∧ red ≤ d+u+3) ∨ (u+1 < m ∧ red ≤ 2*d-3*m+u+3+m))
    (ht : h-3-m-u ≤ tr) :
    2*d-m+3 ≤ n ∧ red < h ∧ d < tr := by
  omega

end Support


section TraceDetection
open Matrix
variable {k G : Type*} [Field k] [Mul G]
local notation "Mat" => Matrix (Fin 2) (Fin 2) k

/-- A trace-invisible first order change is inner once the original
matrices span. The product rule is the cocycle identity for d g = c g * ρ g.
This test also works in characteristic two without dividing by the rank. -/
theorem traceDetection (ρ d : G → Mat)
    (mul : ∀ g h, ρ (g * h) = ρ g * ρ h)
    (rule : ∀ g h, d (g * h) = d g * ρ h + ρ g * d h)
    (full : ∀ A, A ∈ Submodule.span k (Set.range ρ))
    (zero : ∀ g, (d g).trace = 0) :
    ∃ B, ∀ g, d g = B * ρ g - ρ g * B := by
  let P := Submodule.span k (Set.range (fun g => (ρ g, d g)))
  have gen (g : G) : (ρ g, d g) ∈ P := Submodule.subset_span ⟨g, rfl⟩
  have lift (A : Mat) : ∃ D : Mat, (A, D) ∈ P := by
    induction full A using Submodule.span_induction with
    | mem _ h => obtain ⟨g, rfl⟩ := h; exact ⟨_, gen g⟩
    | zero => exact ⟨0, P.zero_mem⟩
    | add _ _ _ _ ih ij =>
      obtain ⟨X, hX⟩ := ih
      obtain ⟨Y, hY⟩ := ij
      exact ⟨X + Y, P.add_mem hX hY⟩
    | smul a _ _ ih =>
      obtain ⟨X, hX⟩ := ih
      exact ⟨a • X, P.smul_mem a hX⟩
  have tr (p : Mat × Mat) (hp : p ∈ P) : p.2.trace = 0 := by
    induction hp using Submodule.span_induction with
    | mem _ h => obtain ⟨g, rfl⟩ := h; exact zero g
    | zero => exact trace_zero _ _
    | add p q _ _ hp hq => simp [hp, hq]
    | smul a p _ hp => simp [hp]
  have left (g : G) (p : Mat × Mat) (hp : p ∈ P) :
      (ρ g * p.1, d g * p.1 + ρ g * p.2) ∈ P := by
    induction hp using Submodule.span_induction with
    | mem _ h =>
      obtain ⟨j, rfl⟩ := h
      simpa only [mul, rule] using gen (g * j)
    | zero => simp; exact P.zero_mem
    | add p q _ _ hp hq =>
      simpa only [Prod.fst_add, Prod.snd_add, Matrix.mul_add, Prod.mk_add_mk, add_add_add_comm]
        using P.add_mem hp hq
    | smul a p _ hp =>
      simpa only [Prod.smul_fst, Prod.smul_snd, Matrix.mul_smul, Prod.smul_mk, smul_add]
        using P.smul_mem a hp
  have ker (X : Mat) (hx : ((0 : Mat), X) ∈ P) : X = 0 := by
    have test (A : Mat) : (A * X).trace = 0 := by
      induction full A using Submodule.span_induction with
      | mem _ h =>
        obtain ⟨g, rfl⟩ := h
        simpa using tr _ (left g _ hx)
      | zero => simp
      | add A B _ _ ha hb => simp [Matrix.add_mul, ha, hb]
      | smul a A _ ha => simp [ha]
    have h₁ := test !![1, 0; 0, 0]
    have h₂ := test !![0, 1; 0, 0]
    have h₃ := test !![0, 0; 1, 0]
    have h₄ := test !![0, 0; 0, 1]
    simp [Matrix.trace, Matrix.vecMul, dotProduct, Fin.sum_univ_two] at h₁ h₂ h₃ h₄
    ext i j
    fin_cases i <;> fin_cases j <;> simp [h₁, h₂, h₃, h₄]
  obtain ⟨X, hx⟩ := lift !![1, 0; 0, 0]
  obtain ⟨Y, hy⟩ := lift !![0, 0; 1, 0]
  refine ⟨!![X 0 0, Y 0 0; X 1 0, Y 1 0], ?_⟩
  intro g
  have col (A Z : Mat) (hz : (A, Z) ∈ P) (j : Fin 2)
      (e : ρ g * A = ρ g 0 j • !![1, 0; 0, 0] + ρ g 1 j • !![0, 0; 1, 0]) :
      d g * A + ρ g * Z - (ρ g 0 j • X + ρ g 1 j • Y) = 0 := by
    apply ker
    have m := P.sub_mem (left g _ hz) (P.add_mem (P.smul_mem (ρ g 0 j) hx)
        (P.smul_mem (ρ g 1 j) hy))
    rw [← sub_eq_zero.mpr e]
    exact m
  have a := col _ _ hx 0 (by
    ext i j
    fin_cases j <;> fin_cases i <;> simp [Matrix.mul_apply, Fin.sum_univ_two])
  have b := col _ _ hy 1 (by
    ext i j
    fin_cases j <;> fin_cases i <;> simp [Matrix.mul_apply, Fin.sum_univ_two])
  ext i j
  have hi := congrArg (fun Z : Mat => Z i 0) a
  have hj := congrArg (fun Z : Mat => Z i 0) b
  simp [Matrix.mul_apply, Fin.sum_univ_two] at hi hj
  fin_cases j <;> fin_cases i <;> simp [Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_two] at hi hj ⊢
  · linear_combination hi
  · linear_combination hi
  · linear_combination hj
  · linear_combination hj

end TraceDetection

section TraceIdeal
open Matrix
variable {R n ι : Type*} [CommRing R] [Fintype n] [DecidableEq n]

/-- At auxiliary inertia put A = r(τ) - 1.  A spanning family of tests
gives the entry ideal itself, including over a nonreduced base. -/
theorem inertiaTraceIdeal (A : Matrix n n R) (B : ι → Matrix n n R)
    (full : ∀ X, X ∈ Submodule.span R (Set.range B)) :
    Ideal.span (Set.range fun j => (A * B j).trace) =
      Ideal.span (Set.range fun p : n × n => A p.1 p.2) := by
  let I := Ideal.span (Set.range fun j => (A * B j).trace)
  let J := Ideal.span (Set.range fun p : n × n => A p.1 p.2)
  apply le_antisymm
  · apply Ideal.span_le.mpr
    rintro _ ⟨j, rfl⟩
    simp only [trace, diag_apply, Matrix.mul_apply]
    apply J.sum_mem
    intro i _
    apply J.sum_mem
    intro k _
    exact J.mul_mem_right _ (Ideal.subset_span ⟨(i, k), rfl⟩)
  · have test (X : Matrix n n R) : (X * A).trace ∈ I := by
      induction full X using Submodule.span_induction with
      | mem X h =>
        obtain ⟨j, rfl⟩ := h
        rw [trace_mul_comm]
        exact Ideal.subset_span ⟨j, rfl⟩
      | zero => simp
      | add X Y _ _ hx hy =>
        rw [Matrix.add_mul, trace_add]
        exact I.add_mem hx hy
      | smul a X _ hx =>
        rw [Matrix.smul_mul, trace_smul]
        exact I.smul_mem a hx
    apply Ideal.span_le.mpr
    rintro _ ⟨⟨i, k⟩, rfl⟩
    simpa [trace_single_mul] using test (single k i 1)

end TraceIdeal


section OrdinaryLine
open Matrix
variable {R n ι σ : Type*} [CommRing R] [Fintype n] [DecidableEq n]

/-- The integral operator in (Line) uses just four traces and two scalars. -/
theorem lineTrace (A H B : Matrix n n R) (a b : R) :
    (((A - a • 1) * (H - b • 1)) * B).trace =
      ((A * H) * B).trace - b * (A * B).trace -
        (a * (H * B).trace - (a * b) * B.trace) := by
  simp only [Matrix.sub_mul, Matrix.mul_sub, Matrix.smul_mul, Matrix.mul_smul,
    Matrix.one_mul, Matrix.mul_one, trace_sub, trace_smul, smul_eq_mul, mul_assoc]
  ring

/-- If all conjugates H s of inertia A satisfy the trace test against
a spanning family B, the a-eigenspace is invariant under the local action P.
A unit difference of roots permits the truncated coefficient rings in (Arrows). -/
theorem inertiaEigenspace {k : Type*} [CommRing k]
    (A : Matrix n n k) (B : ι → Matrix n n k) (H P : σ → Matrix n n k)
    (a b : k) (sep : IsUnit (a - b))
    (conj : ∀ s, H s * P s = P s * A)
    (full : ∀ X, X ∈ Submodule.span k (Set.range B))
    (test : ∀ s j, ((A * H s) * B j).trace - b * (A * B j).trace -
         (a * (H s * B j).trace - (a * b) * (B j).trace) = 0)
    (s : σ) (v : n → k) (eig : A *ᵥ v = a • v) :
    A *ᵥ (P s *ᵥ v) = a • (P s *ᵥ v) := by
  let D := (A - a • 1) * (H s - b • 1)
  have zero : D = 0 := by
    have I : Ideal.span (Set.range fun j => (D * B j).trace) ≤ ⊥ := by
      apply Ideal.span_le.mpr
      rintro _ ⟨j, rfl⟩
      exact Ideal.mem_bot.mpr ((lineTrace A (H s) (B j) a b).trans (test s j))
    rw [inertiaTraceIdeal D B full] at I
    ext i j
    exact Ideal.mem_bot.mp (I (Ideal.subset_span ⟨(i, j), rfl⟩))
  have ev : H s *ᵥ (P s *ᵥ v) = a • (P s *ᵥ v) := by
    rw [mulVec_mulVec, conj, ← mulVec_mulVec, eig, mulVec_smul]
  have z : D *ᵥ (P s *ᵥ v) = 0 := by rw [zero, zero_mulVec]
  dsimp only [D] at z
  rw [← mulVec_mulVec, sub_mulVec (H s), ev, smul_mulVec, one_mulVec,
    ← sub_smul, mulVec_smul, sub_mulVec, smul_mulVec, one_mulVec] at z
  obtain ⟨c, hc⟩ := isUnit_iff_exists_inv'.mp sep
  have cancel := congrArg (fun w : n → k => c • w) z
  simp only [← mul_smul, hc, one_smul, smul_zero] at cancel
  exact sub_eq_zero.mp cancel

/-- With the smooth sign first in (Arrows), the disk test forces the
lower left entry to vanish, including over truncated coefficient rings. -/
theorem truncatedLowerEntry (A : Matrix (Fin 2) (Fin 2) R)
    (B : ι → Matrix (Fin 2) (Fin 2) R) (H P : σ → Matrix (Fin 2) (Fin 2) R)
    (a b : R) (sep : IsUnit (a - b)) (diag : A = !![a, 0; 0, b])
    (conj : ∀ s, H s * P s = P s * A)
    (full : ∀ X, X ∈ Submodule.span R (Set.range B))
    (test : ∀ s j, ((A * H s) * B j).trace - b * (A * B j).trace -
         (a * (H s * B j).trace - (a * b) * (B j).trace) = 0)
    (s : σ) : P s 1 0 = 0 := by
  have eig : A *ᵥ ![1, 0] = a • ![1, 0] := by
    ext i
    fin_cases i <;> simp [diag, mulVec, dotProduct, Fin.sum_univ_two]
  have z := congrFun (inertiaEigenspace A B H P a b sep conj full test s _ eig) 1
  simp [diag, mulVec, dotProduct, Fin.sum_univ_two] at z
  have hz : (a - b) * P s 1 0 = 0 := by rw [sub_mul, z, sub_self]
  obtain ⟨c, hc⟩ := isUnit_iff_exists_inv'.mp sep
  have w := congrArg (c * ·) hz
  simpa only [← mul_assoc, hc, one_mul, mul_zero] using w

end OrdinaryLine

section AuxiliaryLevel
universe u
variable {R : Type*} {X Y : Type u} [CommRing R] [AddCommGroup X] [Module R X]
    [AddCommGroup Y] [Module R Y]

/-- Equations (Min) in raw matrix coordinates. The two off-diagonal
minors carry the unit i + x. No division by 2 is involved. -/
theorem tameMinors (i x v w a t b c : R) (hi : i ^ 2 = -1) :
    let τ := !![i + x, v; w, -(i + x)]
    let φ := !![1 + a + (i + x) * t, b; c, 1 + a]
    τ.det = 1 - (x * (x + 2 * i) + v * w) ∧
    φ * τ - τ * φ =
      !![w * b - v * c, (i + x) * (v * t - 2 * b);
         (i + x) * (2 * c - w * t), v * c - w * b] := by
  dsimp only
  constructor
  · simp [Matrix.det_fin_two]
    linear_combination -hi
  · ext j k
    fin_cases j <;> fin_cases k <;>
      simp <;> ring

/-- The two identities (Edge) and a single unit recover both old copies.
No inverse to the index c or freeness of either module is assumed. -/
theorem edgeIsomorphism (P : X →ₗ[R] Y) (D : Y →ₗ[R] X) (c t : R)
    (hu : IsUnit (t^2 - c^2))
    (old : ∀ x, D (P (D (P x) - c • x)) - c • (D (P x) - c • x) = t^2 • x)
    (edge : ∀ y, P (D (P (D y) - c • y)) - c • (P (D y) - c • y) = t^2 • y) :
    Function.Bijective P ∧ Function.Bijective D := by
  obtain ⟨u, h⟩ := hu
  have inv {M : Type u} [AddCommGroup M] [Module R M] (B : M →ₗ[R] M)
      (sq : ∀ x, B (B x - c • x) - c • (B x - c • x) = t^2 • x) :
      Function.Bijective B := by
    have eq (x : M) : B (B x - c • x - c • x) = (u : R) • x := by
      rw [h, sub_smul, ← sq, smul_sub, pow_two, mul_smul, map_sub, map_smul,
          ← sub_add_eq_sub_sub, sub_add_cancel]
    have cancel (x : M) : (↑(u⁻¹) : R) • ((u : R) • x) = x := by
      rw [← mul_smul, Units.inv_mul, one_smul]
    constructor
    · intro x y he
      have e : (u : R) • x = (u : R) • y := by
        rw [← eq, ← eq]
        simp only [map_sub, map_smul, he]
      exact (cancel x).symm.trans ((congrArg (fun z : M => (↑(u⁻¹) : R) • z) e).trans
        (cancel y))
    · intro x
      exact ⟨(↑(u⁻¹) : R) • (B x - c • x - c • x), by rw [map_smul, eq, cancel]⟩
  have hx := inv (D.comp P) old
  have hy := inv (P.comp D) edge
  exact ⟨⟨fun _ _ h' => hx.1 (congrArg D h'), fun y => by
            obtain ⟨z, hz⟩ := hy.2 y
            exact ⟨D z, hz⟩⟩,
         ⟨fun _ _ h' => hy.1 (congrArg P h'), fun x => by
            obtain ⟨z, hz⟩ := hx.2 x
            exact ⟨P z, hz⟩⟩⟩

end AuxiliaryLevel

section Parity
open Matrix

/-- In a basis z, αz with α² = -1 on four-torsion, no anticommuting
operator has determinant one. The basis and Galois action are inputs. -/
theorem fourTorsionSign (B : Matrix (Fin 2) (Fin 2) (ZMod 4))
    (h : B * !![0, -1; 1, 0] = -(!![0, -1; 1, 0] * B)) :
    B.det ≠ 1 := by
  have h₀ := congrArg (fun M => M 0 0) h
  have h₁ := congrArg (fun M => M 1 0) h
  simp [Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_two] at h₀ h₁
  rw [Matrix.det_fin_two, h₀, h₁]
  exact (show ∀ x y : ZMod 4, x * -x - y * y ≠ 1 from by decide) _ _

end Parity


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
#print axioms fixedRestriction
#print axioms branchSum
#print axioms cone
#print axioms strictCount
#print axioms cyclicCount
#print axioms matrixKernel
#print axioms inertiaFixed
#print axioms splitLengths
#print axioms coneParity
#print axioms inertiaCrossing
#print axioms inertiaTrace
#print axioms moveAcross
#print axioms inertiaSpan
#print axioms inertiaCube
#print axioms pairResolvent
#print axioms twistParity
#print axioms inertiaDecomposition
#print axioms adjointModEight
#print axioms adjointEntries
#print axioms dividedCup
#print axioms scalarConstraint
#print axioms coneScaling
#print axioms coneDifferential
#print axioms quarterTrace
#print axioms distinctOrbit
#print axioms conjugationRows
#print axioms alternatingPairing
#print axioms dualTwist
#print axioms fixedClass
#print axioms markedLine
#print axioms commutatorCut
#print axioms jordanCut
#print axioms diagonalCut
#print axioms depthDescent
#print axioms branchKernel
#print axioms traceFrame
#print axioms squareDegree
#print axioms crossingDimension
#print axioms crossingCount
#print axioms traceDetection
#print axioms inertiaTraceIdeal
#print axioms lineTrace
#print axioms inertiaEigenspace
#print axioms truncatedLowerEntry
#print axioms tameMinors
#print axioms edgeIsomorphism
#print axioms fourTorsionSign
#print axioms projectorIdentity
#print axioms projectorDenominator
end Watkins
