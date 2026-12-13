module

public import SquareFull.FCDefs
public import SquareFull.Pointwise
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

@[expose] public section

open AdditiveCombinatorics Nat Filter
namespace SquareFull
open Finset
open scoped Classical

theorem full_iff_powerful (a : ℕ) : Full a ↔ 0 < a ∧ Powerful a := by
  constructor
  · rintro ⟨ha,h⟩
    refine ⟨ha,fun p hp => ?_⟩
    obtain ⟨pr,d,_⟩ := Nat.mem_primeFactors.mp hp
    simpa only [sq] using h p pr d
  · rintro ⟨ha,h⟩
    refine ⟨ha,fun p pr d => ?_⟩
    simpa only [sq] using h p (Nat.mem_primeFactors.mpr ⟨pr,d,ha.ne'⟩)

/-- At positive n, the only possible extra representations are (0,n) and
(n,0). Both occur exactly when n is powerful. -/
theorem sumRep_exact {n : ℕ} (hn : 0 < n) :
    sumRep {n | Powerful n} n = (pairs true n n).card + if Powerful n then 2 else 0 := by
  let ends : Finset (ℕ × ℕ) := if Powerful n then {(0,n),(n,0)} else ∅
  have hc : ends.card = if Powerful n then 2 else 0 := by
    by_cases h : Powerful n <;> simp [ends,h,hn.ne',Ne.symm hn.ne']
  have hd : Disjoint (pairs true n n) ends := by
    apply disjoint_left.mpr
    intro p hp
    obtain ⟨_,ha,hb,_⟩ := mem_filter.mp hp
    have a_pos := ha.1
    have b_pos := hb.1
    by_cases h : Powerful n <;> simp [ends,h]
    constructor <;> rintro rfl <;> simp_all
  erw [sumRep_def {n | Powerful n} n, ← hc, ← card_union_of_disjoint hd]
  apply congrArg Finset.card
  ext ⟨a,b⟩
  simp only [mem_filter,Finset.HasAntidiagonal.mem_antidiagonal,mem_union,pairs,mem_product,
    mem_Icc,full_iff_powerful,Eqn,ite_true]
  change (a+b=n ∧ Powerful a ∧ Powerful b) ↔ _
  have hz : Powerful 0 := by simp [Nat.Powerful, Nat.Full]
  by_cases ha : a = 0
  · subst a
    by_cases h : Powerful n <;> simp [ends,h,hz,Ne.symm hn.ne'] <;> grind
  by_cases hb : b = 0
  · subst b
    by_cases h : Powerful n <;> simp [ends,h,hz,Ne.symm hn.ne'] <;> grind
  by_cases h : Powerful n <;> simp [ends,h,ha,hb] <;> grind

/-- Absorb the two endpoints and the implied constant before forming
the exponent. Adding one makes the logarithm safe even for empty counts. -/
lemma sumRep_eventually {ε : ℝ} (he : 0 < ε) :
    ∀ᶠ n : ℕ in atTop, (sumRep {n | Powerful n} n : ℝ) + 1 ≤ (n:ℝ)^ε := by
  obtain ⟨C,hC,h⟩ := erdos943 (half_pos he)
  have ht : Tendsto (fun n : ℕ => (n:ℝ)^(ε/2)) atTop atTop :=
    (tendsto_rpow_atTop (half_pos he)).comp tendsto_natCast_atTop_atTop
  filter_upwards [eventually_gt_atTop 0,ht.eventually (eventually_ge_atTop (C+3))] with n hn hu
  have e : (sumRep {n | Powerful n} n : ℝ) ≤ ((pairs true n n).card : ℝ) + 2 := by
    exact_mod_cast (show sumRep {n | Powerful n} n ≤ (pairs true n n).card + 2 by
      rw [sumRep_exact hn]; split <;> omega)
  have u : C+3 ≤ (n:ℝ)^(ε/2) := hu
  have v : (1:ℝ) ≤ (n:ℝ)^(ε/2) := by linarith
  calc
    _ ≤ (C+3)*(n:ℝ)^(ε/2) := by linarith [h n hn]
    _ ≤ (n:ℝ)^(ε/2)*(n:ℝ)^(ε/2) := mul_le_mul_of_nonneg_right u (by positivity)
    _ = _ := by rw [← Real.rpow_add (by positivity), add_halves]

end SquareFull

namespace Erdos943

theorem erdos_943 :
    ∃ (o : ℕ → ℝ), o =o[atTop] (1 : ℕ → ℝ) ∧ ∀ᶠ n in atTop, (sumRep {n | Powerful n} n) ≤ (n : ℝ)^(o n) := by
  refine ⟨fun n => Real.log ((sumRep {n | Powerful n} n : ℝ) + 1) / Real.log (n:ℝ), ?_, ?_⟩
  · apply Asymptotics.isLittleO_iff.mpr
    intro ε he
    filter_upwards [eventually_gt_atTop 1, SquareFull.sumRep_eventually he] with n hn hu
    have h : (1:ℝ) < n := by exact_mod_cast hn
    have hp := Real.log_pos h
    have hm := Real.log_nonneg (show (1:ℝ) ≤ (sumRep {n | Powerful n} n : ℝ) + 1 by
      exact le_add_of_nonneg_left (Nat.cast_nonneg _))
    simp only [Pi.one_apply, norm_one, mul_one, Real.norm_eq_abs,
      abs_of_nonneg (div_nonneg hm hp.le)]
    apply (div_le_iff₀ hp).mpr
    rw [← Real.log_rpow (zero_lt_one.trans h)]
    exact Real.log_le_log (by positivity) hu
  · filter_upwards [eventually_gt_atTop 1] with n hn
    have h : (1:ℝ) < n := by exact_mod_cast hn
    rw [Real.rpow_def_of_pos (zero_lt_one.trans h),
      mul_div_cancel₀ _ (Real.log_pos h).ne',Real.exp_log (by positivity)]
    exact le_add_of_nonneg_right zero_le_one

end Erdos943
