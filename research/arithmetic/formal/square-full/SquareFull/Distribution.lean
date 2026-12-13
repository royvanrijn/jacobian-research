import SquareFull.Common

/-! Exact finite bounds before applying harmonic summation. -/
noncomputable section
namespace SquareFull
open Finset
open scoped Classical

abbrev Vector3 := ℕ × ℕ × ℕ
def lcm3 (y : Vector3) := (y.1.lcm y.2.1).lcm y.2.2

def joint (X : ℕ) (T : ℝ) (S : Set Vector3) :=
  ((triples X).filter fun p => cubes p ∈ S ∧ (content p : ℝ) ≤ T).card

/-- Weight one gives the upper count. The cube of the lcm gives the lower
count. For weights greater than T even the k = 1 fiber is empty. -/
def weighted (X : ℕ) (T : ℝ) (S : Set Vector3) (weight : Vector3 → ℕ) :=
  ∑ k ∈ Icc 1 X, ((primitiveRoots (X/k^2)).filter fun p =>
    cubes p ∈ S ∧ ((k^2 * weight (cubes p) : ℕ) : ℝ) ≤ T).card

theorem sandwich (X : ℕ) (T : ℝ) (S : Set Vector3) :
    weighted X T S (fun y => lcm3 y ^ 3) ≤ joint X T S ∧
    joint X T S ≤ weighted X T S (fun _ => 1) := by
  have eq (w : Vector3 → ℕ) : weighted X T S w =
      ((triples X).filter fun p => cubes p ∈ S ∧
        ((common p ^ 2 * w (cubes p) : ℕ) : ℝ) ≤ T).card :=
    by
      unfold weighted
      convert! (commonByRoot X (fun k => {y | y ∈ S ∧ ((k^2 * w y : ℕ) : ℝ) ≤ T})).symm using 1
      · apply sum_congr rfl
        intro k _
        apply congrArg Finset.card
        ext p
        simp only [mem_filter,Set.mem_ofPred_eq]
      · apply congrArg Finset.card
        ext p
        simp only [mem_filter,Set.mem_ofPred_eq]
  rw [eq,eq]
  constructor
  · apply card_le_card
    intro p hp
    obtain ⟨hp,hs,hle⟩ := mem_filter.mp hp
    obtain ⟨a,b,c,_⟩ := mem_triples.mp hp
    have pos : 0 < common p := (mem_Icc.mp (unscale_triple hp).1).1
    have pe : 0 < ell p := Nat.lcm_pos (Nat.lcm_pos a.cube_pos b.cube_pos) c.cube_pos
    exact mem_filter.mpr ⟨hp,hs,le_trans (Nat.cast_le.mpr
      (Nat.le_of_dvd (Nat.mul_pos (pow_pos pos 2) (pow_pos pe 3)) (content_bounds hp).2)) hle⟩
  · apply card_le_card
    intro p hp
    obtain ⟨hp,hs,hle⟩ := mem_filter.mp hp
    obtain ⟨a,_,_⟩ := mem_triples.mp hp
    have pos : 0 < content p := Nat.gcd_pos_of_pos_left _ (Nat.gcd_pos_of_pos_left _ a.1)
    refine mem_filter.mpr ⟨hp,hs,?_⟩
    rw [mul_one]
    exact le_trans (Nat.cast_le.mpr (Nat.le_of_dvd pos (content_bounds hp).1)) hle

end SquareFull
