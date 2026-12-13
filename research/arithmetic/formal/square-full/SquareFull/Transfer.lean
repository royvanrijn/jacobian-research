import SquareFull.Tail

/-! Removing the cube cutoff from a conic estimate. The conic estimate is
a hypothesis here. No asymptotic formula is assumed for the omitted tail. -/
noncomputable section
namespace SquareFull
open Finset Real
open scoped Classical

def trunc (s : Finset Pair) (Y : ℝ) :=
  s.filter fun p => (cube p.1 : ℝ) ≤ Y ∧ (cube p.2 : ℝ) ≤ Y ∧ (cube (p.1+p.2) : ℝ) ≤ Y

theorem omitted {X : ℕ} (s : Finset Pair) (hs : s ⊆ triples X) (Y : ℝ) :
    s.card ≤ (trunc s Y).card + (tail X Y).card := by
  apply le_trans _ (card_union_le _ _)
  apply card_le_card
  intro p hp
  have huge {a : ℕ} (ha : Full a) (lt : Y < cube a) : Huge Y a :=
    ⟨root a,cube a,ha.root_pos,lt,ha.val⟩
  obtain ⟨a,b,c,_⟩ := mem_triples.mp (hs hp)
  by_cases t : (cube p.1 : ℝ) ≤ Y ∧ (cube p.2 : ℝ) ≤ Y ∧ (cube (p.1+p.2) : ℝ) ≤ Y
  · exact mem_union_left _ (mem_filter.mpr ⟨hp,t⟩)
  apply mem_union_right
  apply mem_filter.mpr
  refine ⟨hs hp,?_⟩
  rcases lt_or_ge Y (cube p.1 : ℝ) with u|u
  · exact .inl (huge a u)
  rcases lt_or_ge Y (cube p.2 : ℝ) with v|v
  · exact .inr (.inl (huge b v))
  exact .inr (.inr (huge c (lt_of_not_ge fun w => t ⟨u,v,w⟩)))

/-- An estimate at the optimal cutoff for either choice of primitivity.
The implicit constant can depend on epsilon but not on the integer height. -/
def TruncatedEstimate (s : ℕ → Finset Pair) (C : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ B : ℝ, 0 < B ∧ ∀ X : ℕ, 0 < X →
    |((trunc (s X) ((X:ℝ)^((1:ℝ)/7))).card : ℝ) - C*√(X:ℝ)| ≤ B*(X:ℝ)^((3:ℝ)/7+ε)

def FullEstimate (s : ℕ → Finset Pair) (C : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ B : ℝ, 0 < B ∧ ∀ X : ℕ, 0 < X →
    |((s X).card : ℝ) - C*√(X:ℝ)| ≤ B*(X:ℝ)^((3:ℝ)/7+ε)

/-- The large-parameter range preserves the entire 1/14 saving. -/
theorem removeCutoff {s : ℕ → Finset Pair} {C : ℝ} (hs : ∀ X, s X ⊆ triples X)
    (bound : TruncatedEstimate s C) : FullEstimate s C := by
  intro ε he
  obtain ⟨B,hB,h⟩ := bound ε he
  obtain ⟨D,hD,d⟩ := tailBound he
  refine ⟨B+D,by positivity,?_⟩
  intro X hx
  let Y := (X:ℝ)^((1:ℝ)/7)
  have tail' := d X hx ((1:ℝ)/7)
  rw [show (1-(1:ℝ)/7)/2 = (3:ℝ)/7 by norm_num] at tail'
  have u := Nat.cast_le (α := ℝ) |>.mpr (omitted (s X) (hs X) Y)
  rw [Nat.cast_add] at u
  have l : ((trunc (s X) Y).card : ℝ) ≤ (s X).card :=
    Nat.cast_le.mpr (card_le_card (filter_subset _ _))
  have b := abs_le.mp (h X hx)
  unfold Y at u l
  have pos : 0 ≤ D*(X:ℝ)^((3:ℝ)/7+ε) := by positivity
  apply abs_le.mpr
  constructor <;> linarith

theorem primitiveEstimates {c C : ℝ}
    (p : TruncatedEstimate primitive c) (q : TruncatedEstimate primitiveRoots C) :
    FullEstimate primitive c ∧ FullEstimate primitiveRoots C :=
  ⟨removeCutoff (fun _ => filter_subset _ _) p,removeCutoff (fun _ => filter_subset _ _) q⟩

end SquareFull

noncomputable section
namespace SquareFull
open Finset Real
open scoped Classical

/-- The count omitted by the canonical cube cutoff in any subfamily. -/
def above (s : Finset Pair) (T : ℝ) := s \ trunc s T

/-- Corollary 3.1 with exponent zero, for real heights and all positive cutoffs. -/
theorem realTail {ε : ℝ} (he : 0 < ε) :
    ∃ B : ℝ, 0 < B ∧ ∀ X T : ℝ, 1 ≤ X → 0 < T → ∀ s ⊆ triples ⌊X⌋₊,
      ((above s T).card : ℝ) ≤ B * X^((1:ℝ)/2+ε) / √T := by
  obtain ⟨B,hB,h⟩ := tailBoundAt he
  refine ⟨B,hB,?_⟩
  intro X T hx ht s hs
  have hc : (above s T).card ≤ (tail ⌊X⌋₊ T).card := by
    unfold above
    rw [card_sdiff_of_subset (show trunc s T ⊆ s from filter_subset _ _)]
    exact Nat.sub_le_iff_le_add.mpr (by rw [add_comm]; exact omitted s hs T)
  apply (Nat.cast_le.mpr hc).trans
  apply (h _ (Nat.floor_pos.mpr hx) _ ht).trans
  exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left
    (Real.rpow_le_rpow (by positivity) (Nat.floor_le (by linarith)) (by positivity)) hB.le)
    (Real.sqrt_nonneg _)

/-- The precise tail T(1/7,1/14) for the primitive-root count. -/
theorem rootTail {ε : ℝ} (he : 0 < ε) :
    ∃ B : ℝ, 0 < B ∧ ∀ X : ℝ, 1 ≤ X →
      ((above (primitiveRoots ⌊X⌋₊) (X^((1:ℝ)/7))).card : ℝ)
        ≤ B * X^((3:ℝ)/7+ε) := by
  obtain ⟨B,hB,h⟩ := realTail he
  refine ⟨B,hB,?_⟩
  intro X hx
  have pos := zero_lt_one.trans_le hx
  apply (h X (X^((1:ℝ)/7)) hx (by positivity) _ (filter_subset _ _)).trans
  rw [Real.sqrt_eq_rpow, ← Real.rpow_mul pos.le, mul_div_assoc, ← Real.rpow_sub pos]
  exact le_of_eq (by congr 2; ring)

end SquareFull
