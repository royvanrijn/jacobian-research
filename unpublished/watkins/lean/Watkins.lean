import Mathlib.Algebra.Algebra.Basic
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.RingTheory.PowerSeries.Basic
import Mathlib.RingTheory.AdicCompletion.Basic
import Mathlib.RingTheory.LocalRing.Basic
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
variable {K A : Type*} [Field K] [Ring A] [Algebra K A]

/-- Formula (P). Write f' and g' for the determinant times the inverse.
Both identities are in the full algebra before taking the corner. -/
theorem cornerTrace (e f f' g g' : A) (a b t u : K)
    (idem : e * e = e) (left : e * f = a • e) (right : f' * e = b • e)
    (tg : g + g' = t • (1 : A)) (tfg : f * g + g' * f' = u • (1 : A)) :
    (a - b) • (e * g * e) = (u - b * t) • e := by
  have h := congrArg (fun z => e * z * e) tg
  have h' := congrArg (fun z => e * z * e) tfg
  rw [mul_add, add_mul, mul_smul_comm, mul_one, smul_mul_assoc, idem] at h
  rw [mul_add, add_mul, ← mul_assoc e f, left, smul_mul_assoc, smul_mul_assoc,
      ← mul_assoc e g', mul_assoc (e * g') f', right, mul_smul_comm,
      mul_smul_comm, mul_one, smul_mul_assoc, idem] at h'
  rw [sub_smul, sub_smul, ← h', mul_smul, ← h, smul_add, add_sub_add_right_eq_sub]

/-- Two successive off-diagonal factors vanish when compression to e
agrees with a character on g, h and gh. No commutativity of A is used. -/
theorem offDiagonalZero (e g h : A) (x y : K)
    (eg : e * g * e = x • e) (eh : e * h * e = y • e)
    (egh : e * (g * h) * e = (x * y) • e) :
    e * g * (1 - e) * h * e = 0 := by
  rw [mul_sub, mul_one, eg, sub_mul, sub_mul, mul_assoc e g h,
      egh, smul_mul_assoc, smul_mul_assoc, eh, mul_smul, sub_self]

end Fibres

section Residues

/-- Group the terms in b,c,f by total degree. Each scaling factor
is polynomial in T, so the specialization T = -1 is coefficientwise. -/
theorem coneScaling {A : Type*} [CommRing A] (f : PowerSeries A)
    (invariant : PowerSeries.rescale (1 + Polynomial.X)
      (PowerSeries.map (Polynomial.C : A →+* Polynomial A) f) =
      PowerSeries.map (Polynomial.C : A →+* Polynomial A) f) :
    f = PowerSeries.C (PowerSeries.constantCoeff f) := by
  rw [← PowerSeries.rescale_zero_apply]
  ext n
  have h := congrArg (PowerSeries.coeff n) invariant
  rw [PowerSeries.coeff_rescale, PowerSeries.coeff_map] at h
  have e := congrArg (Polynomial.eval (-1)) h
  rw [PowerSeries.coeff_rescale]
  simpa using e.symm


/-- In a component having only the scalar vertical prime, take A to be
its vertical DVR and S the invariant elements in H[1/2] regular there.
The geometric input is the digit step. No completeness of A is needed. -/
theorem invariantDigits {O A : Type*} [CommRing O] [CommRing A]
    (i : O →+* A) (p : O)
    [IsPrecomplete (Ideal.span {p}) O]
    [IsHausdorff (Ideal.span {i p}) A]
    (S : Set A) (step : ∀ x : S, ∃ d : O, ∃ y : S, x.val = i d + i p * y.val)
    (x : S) : ∃ c : O, x.val = i c := by
  classical
  choose d next h using step
  let z : ℕ → S := Nat.rec x (fun _ a => next a)
  let f : ℕ → O := Nat.rec 0 (fun n b => b + p ^ n * d (z n))
  have hs (n : ℕ) : f (n+1) = f n + p ^ n * d (z n) := rfl
  have approx (n : ℕ) : x.val = i (f n) + (i p) ^ n * (z n).val := by
    induction n with
    | zero => simp [f, z]
    | succ n ih =>
      calc
        x.val = i (f n) + (i p) ^ n * (z n).val := ih
        _ = _ := by
          rw [h (z n), hs, map_add, map_mul, map_pow, pow_succ]
          change _ = _ + _ * (next (z n)).val
          ring
  have compatible {m n : ℕ} (hmn : m ≤ n) : p ^ m ∣ f m - f n := by
    induction n, hmn using Nat.le_induction with
    | base => simp
    | succ n hn ih =>
      rw [hs, ← sub_sub]
      exact dvd_sub ih (dvd_mul_of_dvd_left (pow_dvd_pow p hn) _)
  obtain ⟨c, hc⟩ := IsPrecomplete.prec' (I := Ideal.span {p}) f (by
    intro m n hmn
    rw [SModEq.sub_mem, Ideal.smul_eq_mul, Ideal.mul_top,
        Ideal.span_singleton_pow, Ideal.mem_span_singleton]
    exact compatible hmn)
  refine ⟨c, (IsHausdorff.eq_iff_smodEq (I := Ideal.span {i p})).mpr ?_⟩
  intro n
  specialize hc n
  rw [SModEq.sub_mem, Ideal.smul_eq_mul, Ideal.mul_top,
      Ideal.span_singleton_pow, Ideal.mem_span_singleton] at hc ⊢
  obtain ⟨t, ht⟩ := hc
  refine ⟨i t + (z n).val, ?_⟩
  have eq := congrArg i ht
  rw [map_sub, map_mul, map_pow] at eq
  rw [approx n, add_sub_right_comm, eq, mul_add]

/-- Two closed specializations of the finite local algebra P[h]
agree if each residue scalar has a common lift. -/
theorem closedResidues {A k : Type*} [CommRing A] [IsLocalRing A] [Field k]
    (f g : A →+* k) (lift : ∀ a : k, ∃ b : A, f b = a ∧ g b = a) (x : A) :
    f x = g x := by
  by_contra hn
  obtain ⟨a, fa, ga⟩ := lift (g x)
  obtain ⟨b, fb, _⟩ := lift (f x - g x)⁻¹
  rcases IsLocalRing.isUnit_or_isUnit_one_sub_self ((x - a) * b) with h | h
  · have ne := (h.map g).ne_zero
    simp [ga] at ne
  · have ne := (h.map f).ne_zero
    simp [fa, fb, mul_inv_cancel₀ (sub_ne_zero.mpr hn)] at ne

/-- Transfer the zero residue of the squared half-trace. In the
vertical DVR u is the unit x² and 2d is the normalized trace. -/
theorem dividedTrace {A k K V : Type*} [CommRing A] [IsLocalRing A] [Field k]
    [Field K] [CommRing V] (f g : A →+* k) (lift : ∀ a : k, ∃ b : A, f b = a ∧ g b = a)
    (j : k →+* K) (r : V →+* K) (ker : ∀ v, r v = 0 → 2 ∣ v) (u d : V) (hu : IsUnit u)
    (h : A) (zero : f h = 0) (scalar : j (g h) = r u * r d ^ 2) :
    (4 : V) ∣ 2 * d := by
  rw [← closedResidues f g lift h, zero, map_zero] at scalar
  have hd : r d = 0 := by
    by_contra hne
    exact mul_ne_zero (hu.map r).ne_zero (pow_ne_zero 2 hne) scalar.symm
  obtain ⟨t, ht⟩ := ker d hd
  refine ⟨t, ?_⟩
  rw [ht]
  ring

end Residues

section Quaternionic
open Matrix
variable {A : Type*} [CommRing A]

/-- A lift of a unipotent upper triangular matrix modulo two. -/
def dyadicLift (b : A) (H : Matrix (Fin 2) (Fin 2) A) :=
  !![1 + 2 * H 0 0, b + 2 * H 0 1; 2 * H 1 0, 1 + 2 * H 1 1]

/-- The central subgroup in the modulo-four calculation. -/
def dyadicCentre (a d : A) := !![1 + 2*a, 2*d; 0, 1 + 2*a]

/-- Every square has the required two-parameter form. -/
theorem squareModFour (four : (4 : A) = 0) (b : A) (H : Matrix (Fin 2) (Fin 2) A) :
    dyadicLift b H * dyadicLift b H =
      dyadicCentre (b * H 1 0) (b * (1 + H 0 0 + H 1 1)) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [dyadicLift, dyadicCentre, Matrix.mul_apply, Fin.sum_univ_two]
  · linear_combination (H 0 0 + H 0 0 ^ 2 + H 0 1 * H 1 0) * four
  · linear_combination (H 0 1 + H 0 0 * H 0 1 + H 0 1 * H 1 1) * four
  · linear_combination (H 1 0 + H 1 0 * H 0 0 + H 1 1 * H 1 0) * four
  · linear_combination (H 1 1 + H 1 1 ^ 2 + H 0 1 * H 1 0) * four

/-- This subgroup commutes with every lift. -/
theorem centralModFour (four : (4 : A) = 0) (b a d : A) (H : Matrix (Fin 2) (Fin 2) A) :
    dyadicLift b H * dyadicCentre a d = dyadicCentre a d * dyadicLift b H := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [dyadicLift, dyadicCentre, Matrix.mul_apply, Fin.sum_univ_two]
  · linear_combination -(d * H 1 0) * four
  · linear_combination (d * (H 0 0 - H 1 1)) * four
  · ring
  · linear_combination d * H 1 0 * four

/-- If F commutes with C and the top right entry of C is a unit, the
two inertia trace equations imply the Frobenius trace equation. -/
theorem frobeniusTrace (B C F : Matrix (Fin 2) (Fin 2) A)
    (unit : IsUnit (C 0 1)) (h : F * C = C * F)
    (hb : B.trace = 0) (hbc : (B * C).trace = 0) :
    (B * F).trace = 0 := by
  have h₀ := congrArg (fun M => M 0 0) h
  have h₁ := congrArg (fun M => M 0 1) h
  apply unit.mul_right_cancel
  simp [Matrix.trace, Matrix.mul_apply, Fin.sum_univ_two] at h₀ h₁ hb hbc ⊢
  linear_combination (F 0 0 * C 0 1 - F 0 1 * C 0 0) * hb + F 0 1 * hbc -
    B 0 1 * h₀ - B 1 1 * h₁

/-- Cayley–Hamilton in the normalization of the inertia generator. -/
theorem inertiaSquare (B : Matrix (Fin 2) (Fin 2) A)
    (hb : B.trace = 0) (hd : B.det = -1) : B * B = 1 := by
  simp [Matrix.det_fin_two, Matrix.trace, Fin.sum_univ_two] at hb hd
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_two]
  · linear_combination B 0 0 * hb - hd
  · linear_combination B 0 1 * hb
  · linear_combination B 1 0 * hb
  · linear_combination B 1 1 * hb - hd

/-- (Q5) from the image of (Rel), after clearing the inverses on the right.
The input relation is B²FC = CF, obtained from B²[F,C] = 1. -/
theorem traceFromRelation (B C F : Matrix (Fin 2) (Fin 2) A)
    (unit : IsUnit (C 0 1)) (rel : B * B * (F * C) = C * F)
    (hd : B.det = -1) (hb : B.trace = 0) (hbc : (B * C).trace = 0) :
    (B * F).trace = 0 := by
  rw [inertiaSquare B hb hd, one_mul] at rel
  exact frobeniusTrace B C F unit rel hb hbc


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


#print axioms fixedClass
#print axioms markedLine
#print axioms sixTraces
#print axioms crossingCount
#print axioms cornerTrace
#print axioms offDiagonalZero
#print axioms coneScaling
#print axioms invariantDigits
#print axioms closedResidues
#print axioms dividedTrace
#print axioms projectorIdentity
#print axioms projectorDenominator
#print axioms conjugationRows
#print axioms inertiaSquare
#print axioms traceFromRelation
#print axioms squareModFour
#print axioms centralModFour
#print axioms frobeniusTrace
#print axioms detOfRank
#print axioms maximalMinor
#print axioms inverseBranches
#print axioms cone
#print axioms strictCount
#print axioms cyclicCount
end Watkins
