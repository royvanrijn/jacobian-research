import SquareFull.Pointwise

/-! Public statements with the predicates and summation sets expanded. -/
noncomputable section
namespace SquareFull
open Finset
open scoped Classical

/-- No representation is required to exist. The unit is square-full.
Both orders are counted, but a diagonal representation counts only once. -/
theorem erdos943_explicit :
    ∀ ε : ℝ, 0 < ε → ∃ C : ℝ, 0 < C ∧ ∀ N : ℕ, 0 < N →
      (↑(((Icc 1 N ×ˢ Icc 1 N).filter fun ab : ℕ × ℕ =>
        (∀ p : ℕ, Nat.Prime p → p ∣ ab.1 → p^2 ∣ ab.1) ∧
        (∀ p : ℕ, Nat.Prime p → p ∣ ab.2 → p^2 ∣ ab.2) ∧
        ab.1 + ab.2 = N).card) : ℝ) ≤ C * (N:ℝ)^ε := by
  intro ε he
  obtain ⟨C,hC,h⟩ := erdos943 he
  refine ⟨C,hC,fun N hn => le_trans ?_ (h N hn)⟩
  apply Nat.cast_le.mpr
  apply card_le_card
  intro p hp
  obtain ⟨hp,a,b,e⟩ := mem_filter.mp hp
  obtain ⟨ha,hb⟩ := mem_product.mp hp
  simp only [sq] at a b
  exact mem_filter.mpr ⟨hp,⟨(mem_Icc.mp ha).1,a⟩,⟨(mem_Icc.mp hb).1,b⟩,e⟩

/-- Fixed dimension in Theorem 1.1 at real cutoffs. The two counts share one implicit constant. -/
theorem radical_realHeight {m : ℕ} (hm : 0 < m) (V : ProductBound m) {ε : ℝ} (he : 0 < ε) :
    ∃ C : ℝ, 0 < C ∧ ∀ (X : ℝ) (N : ℕ), 2 ≤ X → 0 < N → (N:ℝ) ≤ 2*X →
      (↑((pairs true N ⌊X⌋₊).card + (pairs false N ⌊X⌋₊).card) : ℝ) ≤ C*X^ε * (UniqueFactorizationMonoid.radical N : ℕ)^((2:ℝ)/m) := by
  obtain ⟨B,hB,h⟩ := radical_bound hm V he
  refine ⟨2*B,by positivity,?_⟩
  intro X N hx hn _
  have f : 0 < ⌊X⌋₊ := Nat.floor_pos.mpr (by linarith)
  have both (b : Bool) : ((pairs b N ⌊X⌋₊).card : ℝ) ≤ B*X^ε * (UniqueFactorizationMonoid.radical N : ℕ)^((2:ℝ)/m) := by
    by_cases hN : N ≤ 2*⌊X⌋₊
    · exact (h b N _ hn f hN).trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left
        (Real.rpow_le_rpow (by positivity) (Nat.floor_le (by linarith)) he.le) hB.le) (by positivity))
    · have e : pairs b N ⌊X⌋₊ = ∅ := by
        apply eq_empty_of_forall_notMem
        intro p hp
        obtain ⟨hp,_,_,eq⟩ := mem_filter.mp hp
        obtain ⟨a,c⟩ := mem_product.mp hp
        have := (mem_Icc.mp a).2
        have := (mem_Icc.mp c).2
        unfold Eqn at eq
        split at eq <;> omega
      rw [e,card_empty,Nat.cast_zero]
      have : 0 < X := by linarith
      positivity
  rw [Nat.cast_add]
  linarith [both true,both false]

/-- Theorem 1.1 at real cutoffs. The two counts share one implicit constant. -/
theorem realHeight {ε : ℝ} (he : 0 < ε) :
    ∃ C : ℝ, 0 < C ∧ ∀ (X : ℝ) (N : ℕ), 2 ≤ X → 0 < N → (N:ℝ) ≤ 2*X →
      (↑((pairs true N ⌊X⌋₊).card + (pairs false N ⌊X⌋₊).card) : ℝ) ≤ C*X^ε := by
  obtain ⟨B,hB,h⟩ := pointwise he
  refine ⟨2*B,by positivity,?_⟩
  intro X N hx hn _
  have f : 0 < ⌊X⌋₊ := Nat.floor_pos.mpr (by linarith)
  have both (b : Bool) : ((pairs b N ⌊X⌋₊).card : ℝ) ≤ B*X^ε := by
    by_cases hN : N ≤ 2*⌊X⌋₊
    · exact (h b N _ hn f hN).trans (mul_le_mul_of_nonneg_left
        (Real.rpow_le_rpow (by positivity) (Nat.floor_le (by linarith)) he.le) hB.le)
    · have e : pairs b N ⌊X⌋₊ = ∅ := by
        apply eq_empty_of_forall_notMem
        intro p hp
        obtain ⟨hp,_,_,eq⟩ := mem_filter.mp hp
        obtain ⟨a,c⟩ := mem_product.mp hp
        have := (mem_Icc.mp a).2
        have := (mem_Icc.mp c).2
        unfold Eqn at eq
        split at eq <;> omega
      rw [e,card_empty,Nat.cast_zero]
      have : 0 < X := by linarith
      positivity
  rw [Nat.cast_add]
  linarith [both true,both false]

end SquareFull

namespace SquareFull

/-- Fixed-dimensional bound with the rational product input discharged. -/
theorem radical_uniform {m : ℕ} (hm : 0 < m) {ε : ℝ} (he : 0 < ε) :
    ∃ C : ℝ, 0 < C ∧ ∀ (X : ℝ) (N : ℕ), 2 ≤ X → 0 < N → (N:ℝ) ≤ 2*X →
      (↑((pairs true N ⌊X⌋₊).card + (pairs false N ⌊X⌋₊).card) : ℝ) ≤
        C*X^ε * (UniqueFactorizationMonoid.radical N : ℕ)^((2:ℝ)/m) :=
  radical_realHeight hm (product m) he

end SquareFull
