import SquareFull.Pointwise
import SquareFull.Common

/-! The large-cube tail for all ordered triples, before either primitivity test.
We even allow non-squarefree witnesses in the upper bound. -/
noncomputable section
namespace SquareFull
open Finset Real
open scoped Classical

def Huge (Y : ℝ) (n : ℕ) : Prop :=
  ∃ x y : ℕ, 0 < x ∧ Y < y ∧ x^2*y^3 = n

def entries (X : ℕ) (Y : ℝ) := (Icc 1 X).filter (Huge Y)

private def step (X y : ℕ) := 4 * √(X:ℝ) / √(y:ℝ)

private lemma telescoping {x y X : ℕ} (hy : 0 < y) (h : x^2*y^3 ≤ X) :
    (x:ℝ) ≤ step X y - step X (y+1) := by
  let a := √(y:ℝ)
  let b := √((y:ℝ)+1)
  have ha : 0 < a := by unfold a; positivity
  have hb : 0 < b := by unfold b; positivity
  have ea : a^2 = (y:ℝ) := Real.sq_sqrt (by positivity)
  have eb : b^2 = (y:ℝ)+1 := Real.sq_sqrt (by positivity)
  have hab : a ≤ b := Real.sqrt_le_sqrt (by linarith)
  have hy' : (1:ℝ) ≤ y := by exact_mod_cast hy
  have lb : b*(b+a) ≤ 4*y := by nlinarith [mul_le_mul_of_nonneg_left hab hb.le]
  have l : b ≤ 4*y*(b-a) := by
    apply le_of_mul_le_mul_right _ (show 0 < b+a by positivity)
    nlinarith only [lb, congrArg (4*(y:ℝ) * ·) ea, congrArg (4*(y:ℝ) * ·) eb]
  have fac : (x:ℝ)*y*a ≤ √(X:ℝ) := by
    apply Real.le_sqrt_of_sq_le
    rw [mul_pow,ea,mul_pow]
    convert! (Nat.cast_le (α := ℝ)).mpr h using 1
    push_cast
    ring
  unfold step
  rw [Nat.cast_add, Nat.cast_one, div_sub_div _ _ ha.ne' hb.ne', le_div_iff₀ (mul_pos ha hb)]
  linarith only [mul_le_mul_of_nonneg_left l (show 0 ≤ (x:ℝ)*a by positivity),
    mul_le_mul_of_nonneg_right fac (sub_nonneg.mpr hab)]

theorem entries_bound (X : ℕ) {Y : ℝ} (hy : 0 < Y) :
    ((entries X Y).card : ℝ) ≤ 4 * √(X:ℝ) / √Y := by
  let m := ⌊Y⌋₊+1
  let n := max m (X+1)
  let W := fun y => (Icc 1 ⌊step X y - step X (y+1)⌋₊).image fun x : ℕ => x^2*y^3
  have sub : entries X Y ⊆ (Ico m n).biUnion W := by
    intro k hk
    obtain ⟨hk,x,y,hx,hY,rfl⟩ := mem_filter.mp hk
    have hu := (mem_Icc.mp hk).2
    have hm : m ≤ y := (Nat.floor_lt hy.le).mpr hY
    have hp : 0 < y := lt_of_lt_of_le (Nat.succ_pos _) hm
    have yl : y ≤ X := (Nat.le_of_dvd ((mem_Icc.mp hk).1)
      (dvd_mul_of_dvd_right (dvd_pow_self _ (by decide : 3 ≠ 0)) _)).trans hu
    exact mem_biUnion.mpr ⟨y, mem_Ico.mpr ⟨hm,Nat.lt_of_lt_of_le (Nat.lt_succ_of_le yl)
      (le_max_right _ _)⟩, mem_image.mpr
        ⟨x, mem_Icc.mpr ⟨hx,Nat.le_floor (telescoping hp hu)⟩, rfl⟩⟩
  have count := (card_le_card sub).trans card_biUnion_le
  apply (Nat.cast_le.mpr count).trans
  rw [Nat.cast_sum]
  calc
    _ ≤ ∑ y ∈ Ico m n, (-step X (y+1) - -step X y) := by
      apply sum_le_sum
      intro y h
      have hp : 0 < y := lt_of_lt_of_le (Nat.succ_pos _) (mem_Ico.mp h).1
      have h0 := telescoping (x := 0) (X := X) hp (by simp)
      rw [Nat.cast_zero] at h0
      apply (Nat.cast_le.mpr (card_image_le (s := Icc 1 ⌊step X y - step X (y+1)⌋₊)
        (f := fun x => x^2*y^3))).trans
      rw [Nat.card_Icc, Nat.add_sub_cancel]
      linarith [Nat.floor_le h0]
    _ ≤ step X m := by
      rw [sum_Ico_sub (fun y => -step X y) (show m ≤ n from le_max_left _ _)]
      have : 0 ≤ step X n := by unfold step; positivity
      linarith
    _ ≤ _ := by
      unfold step
      have lt : Y < (m:ℝ) := by simpa [m] using Nat.lt_floor_add_one Y
      gcongr

def tail (X : ℕ) (Y : ℝ) :=
  (triples X).filter fun p => Huge Y p.1 ∨ Huge Y p.2 ∨ Huge Y (p.1+p.2)

private def ends (X n : ℕ) :=
  pairs true n X ∪ ((pairs false n X).image fun p => (n,p.2)) ∪
    ((pairs false n X).image fun p => (p.2,n))

private theorem tail_cover (X : ℕ) (Y : ℝ) :
    tail X Y ⊆ (entries X Y).biUnion (ends X) := by
  rintro ⟨a,b⟩ h
  obtain ⟨h,hh⟩ := mem_filter.mp h
  obtain ⟨h,ha,hb,hc,le⟩ := mem_filter.mp h
  obtain ⟨ax,bx⟩ := mem_product.mp h
  have cx := mem_Icc.mpr ⟨hc.1,le⟩
  rcases hh with h|h|h
  · exact mem_biUnion.mpr ⟨a,mem_filter.mpr ⟨ax,h⟩,
      mem_union.mpr (.inl (mem_union.mpr (.inr (mem_image.mpr
        ⟨(a+b,b),mem_filter.mpr ⟨mem_product.mpr ⟨cx,bx⟩,hc,hb,rfl⟩, rfl⟩))))⟩
  · exact mem_biUnion.mpr ⟨b,mem_filter.mpr ⟨bx,h⟩,
      mem_union.mpr (.inr (mem_image.mpr
        ⟨(a+b,a),mem_filter.mpr ⟨mem_product.mpr ⟨cx,ax⟩,hc,ha,add_comm a b⟩,rfl⟩))⟩
  · exact mem_biUnion.mpr ⟨a+b,mem_filter.mpr ⟨cx,h⟩,
      mem_union.mpr (.inl (mem_union.mpr (.inl (mem_filter.mpr
        ⟨mem_product.mpr ⟨ax,bx⟩,ha,hb,rfl⟩))))⟩

/-- The counting argument is uniform in an arbitrary positive threshold. -/
theorem tailBoundAt {ε : ℝ} (he : 0 < ε) :
    ∃ B : ℝ, 0 < B ∧ ∀ (X : ℕ), 0 < X → ∀ Y : ℝ, 0 < Y →
      ((tail X Y).card : ℝ) ≤ B * (X:ℝ)^((1:ℝ)/2+ε) / √Y := by
  obtain ⟨C,hC,h⟩ := pointwise he
  refine ⟨12*C,by positivity,?_⟩
  intro X hx Y hy
  have count := (card_le_card (tail_cover X Y)).trans card_biUnion_le
  apply (Nat.cast_le.mpr count).trans
  rw [Nat.cast_sum]
  calc
    _ ≤ ∑ _n ∈ entries X Y, 3 * C * (X:ℝ)^ε := by
      apply sum_le_sum
      intro n hn
      obtain ⟨hp,hl⟩ := mem_Icc.mp (mem_filter.mp hn).1
      have h' := h true n X hp hx (by omega)
      have h'' := h false n X hp hx (by omega)
      have lim : (ends X n).card ≤ (pairs true n X).card +
          (pairs false n X).card + (pairs false n X).card :=
        (card_union_le _ _).trans (Nat.add_le_add
          ((card_union_le _ _).trans (Nat.add_le_add_left card_image_le _)) card_image_le)
      apply (Nat.cast_le.mpr lim).trans
      push_cast
      linarith
    _ ≤ (4 * √(X:ℝ) / √Y) * (3 * C * (X:ℝ)^ε) := by
      rw [sum_const, nsmul_eq_mul]
      exact mul_le_mul_of_nonneg_right (entries_bound X hy) (by positivity)
    _ = _ := by
      rw [Real.sqrt_eq_rpow, Real.rpow_add (by positivity)]
      ring

/-- Uniform in the cutoff and valid even with arbitrary common divisor. -/
theorem tailBound {ε : ℝ} (he : 0 < ε) :
    ∃ B : ℝ, 0 < B ∧ ∀ (X : ℕ), 0 < X → ∀ v : ℝ,
      ((tail X ((X:ℝ)^v)).card : ℝ) ≤ B * (X:ℝ)^((1-v)/2+ε) := by
  obtain ⟨B,hB,h⟩ := tailBoundAt he
  refine ⟨B,hB,fun X hx v => ?_⟩
  apply (h X hx ((X:ℝ)^v) (by positivity)).trans
  rw [Real.sqrt_eq_rpow, ← Real.rpow_mul (by positivity), mul_div_assoc,
      ← Real.rpow_sub (by positivity)]
  exact le_of_eq (by congr 2; ring)

end SquareFull
