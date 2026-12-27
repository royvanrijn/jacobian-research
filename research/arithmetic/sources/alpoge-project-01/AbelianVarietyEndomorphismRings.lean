import Mathlib

set_option autoImplicit false
set_option relaxedAutoImplicit false
set_option maxSynthPendingDepth 3

/-! Uniform endomorphism rings: for every dimension `g` and degree bound `d`, one finite set of at most
`bound g d = (a d)^a` subrings of `M_2g(ℤ)`, `a = ack 6 (g + 9)`, each an order bounded by `bound g d`, contains (up to
ring isomorphism) the endomorphism rings over `K` and over `ℚ̄` of every `g`-dimensional abelian variety over a number
field `K` of degree at most `d`.
Proved in the source as `TorsionPoints.uniformEndRings` (project 01). -/

namespace AbelianVarietyEndomorphismRings

section

open CategoryTheory AlgebraicGeometry MonObj NumberField IsDedekindDomain IntermediateField Height Module Matrix

abbrev Algebraic := AlgebraicClosure ℚ

abbrev Ground := IntermediateField ℚ Algebraic

structure AbelianVariety (K : Type) [Field K] extends Grp (Over (Spec (.of K))) where
  proper : IsProper X.hom
  integral : GeometricallyIntegral X.hom

variable {K : Ground} {R S : Type} [CommRing R] [CommRing S]

noncomputable abbrev specMap (i : R →+* S) : Spec (.of S) ⟶ Spec (.of R) := Spec.map (CommRingCat.ofHom i)

namespace AbelianVariety

variable (A : AbelianVariety K)

noncomputable def dimension : ℕ := ((topologicalKrullDim A.X.left).unbotD 0).toNat

end AbelianVariety

end

noncomputable section

section

open Module Matrix

attribute [local instance] LieRing.ofAssociativeRing LieAlgebra.ofAssociativeAlgebra

def bound (g d : ℕ) : ℕ := (ack 6 (g + 9) * d) ^ ack 6 (g + 9)

variable {ι : Type} [Fintype ι] [DecidableEq ι]

def Small {κ ι : Type} (X : ℕ) (S : Set (Matrix κ ι ℤ)) : Prop := S ⊆ AddSubgroup.closure {a ∈ S | ∀ i j, |a i j| ≤ X}

def traceDiscr {R : Type} [Ring R] {r : ℕ} (b : Basis (Fin r) ℤ R) : ℤ :=
  (of fun i j => LinearMap.trace ℤ R (LinearMap.mulLeft ℤ (b i * b j))).det

def Order (X : ℕ) (R : Subring (Matrix ι ι ℤ)) : Prop :=
  Small X (R : Set (Matrix ι ι ℤ)) ∧ ∃ (r : ℕ) (b : Basis (Fin r) ℤ R), traceDiscr b ≠ 0 ∧ |traceDiscr b| ≤ X

end

section

open CategoryTheory AlgebraicGeometry MonObj NumberField Module

attribute [local instance] LieRing.ofAssociativeRing LieAlgebra.ofAssociativeAlgebra

abbrev Matrix2g (g : ℕ) (R : Type) := Matrix (Fin g ⊕ Fin g) (Fin g ⊕ Fin g) R

section
variable {F : Type} [Field F] (G : Grp (Over (Spec (.of F))))

def HasEndRing (R : Type) [Ring R] : Prop := ∃ φ : R ≃ (G ⟶ G), ∀ a b,
  φ (a * b) = φ b ≫ φ a ∧ (φ (a + b)).hom.hom = (φ a).hom.hom * (φ b).hom.hom

end

variable {K : Ground} (A : AbelianVariety K)

abbrev geometricGrp : Grp (Over (Spec (.of Algebraic))) := (Over.pullback (specMap (algebraMap K Algebraic))).mapGrp.obj A.toGrp

def UniformEndRings : Prop := ∀ g d, ∃ S : Finset (Subring (Matrix2g g ℤ)), S.card ≤ bound g d ∧ (∀ R ∈ S, Order (bound g d) R) ∧
  ∀ (K : Ground) [NumberField K] (A : AbelianVariety K), finrank ℚ K ≤ d → A.dimension = g →
    (∃ R ∈ S, HasEndRing (geometricGrp A) R) ∧ ∃ R ∈ S, HasEndRing A.toGrp R

end

def Statement : Prop := UniformEndRings

end

end AbelianVarietyEndomorphismRings
