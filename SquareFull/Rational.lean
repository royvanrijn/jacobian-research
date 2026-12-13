module

public import SquareFull.Grid
public import OAI.NumberTheory.Vojta.Unbounded.LinearForms.JointRadical
public import OAI.NumberTheory.Transcendence.Arith.AlgHeight.Basic
public import OAI.NumberTheory.Transcendence.Arith.Place.Value
public import OAI.NumberTheory.Transcendence.Arith.Place.Product
public import OAI.NumberTheory.Transcendence.Arith.Gauge.NFLaws
public import Mathlib.NumberTheory.Height.NumberField

@[expose] public section

open OAI.NumberTheory.Transcendence.Arith OAI.NumberTheory.Vojta.Unbounded
open LinearForms Finset Real UniqueFactorizationMonoid

/-! Specialization of the joint radical bound to primitive additive triples. -/
noncomputable section
namespace SquareFull

lemma Triple.height_coord (q : Triple) : height q.coord = log q.w := by
  have hw : (0 : ℤ) < q.w := by exact_mod_cast q.hw
  have hr : Nat.Coprime (q.u : ℤ).natAbs (q.w : ℤ).natAbs := by simpa using q.red
  have hn := Rat.num_div_eq_of_coprime hw hr
  have hd := Rat.den_div_eq_of_coprime hw hr
  simp only [Int.cast_natCast, Int.natCast_inj] at hn hd
  have huw : q.u ≤ q.w := by rw [← q.add]; omega
  rw [height_eq, Rat.logHeight₁_eq_log_max, Triple.coord, hn, hd,
    Int.natAbs_natCast, max_eq_right huw]
  simp

private lemma unitAt (v : FinPlace ℚ) (n : ℕ) (h : ¬v.resPrime.val ∣ n) :
    v.abv (n : ℚ) = 1 := by
  have h' := (v.abv_eq_one_iff (n : NumberField.RingOfIntegers ℚ)).mpr
    (mt (v.natCast_mem _).mp h)
  simpa using h'

private lemma good (v : FinPlace ℚ) (q : Triple) (h : ¬v.resPrime.val ∣ q.terms) :
    v.abv q.coord = 1 ∧ v.abv (1-q.coord) = 1 := by
  have hu := unitAt v q.u (fun d => h (dvd_mul_of_dvd_left (dvd_mul_of_dvd_left d _) _))
  have hv := unitAt v q.v (fun d => h (dvd_mul_of_dvd_left (dvd_mul_of_dvd_right d _) _))
  have hw := unitAt v q.w (fun d => h (dvd_mul_of_dvd_right d _))
  have he : 1 - q.coord = (q.v : ℚ) / q.w := by
    have hh : (q.w : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr q.hw.ne'
    unfold Triple.coord
    field_simp
    have eq : (q.u:ℚ) + q.v = q.w := by exact_mod_cast q.add
    linarith
  rw [he, Triple.coord, map_div₀, map_div₀, hu, hv, hw, div_one]
  exact ⟨rfl,rfl⟩

private def primeBelow : Place ℚ → ℕ
  | .fin v => v.resPrime.val
  | .inf _ => 0

/-- Each nonzero place contribution injects into a prime of the product,
even when that prime occurs in several coordinates. -/
lemma joint_le {m : ℕ} (q : Fin m → Triple) :
    Gauge.mean (jointRad fun i => (q i).coord) ≤
      log (radical (∏ i, (q i).terms) : ℕ) := by
  classical
  let f := jointRad fun i => (q i).coord
  let N := ∏ i, (q i).terms
  have hn : N ≠ 0 := by
    apply Finset.prod_ne_zero_iff.mpr
    intro i _
    exact (Nat.mul_pos (Nat.mul_pos (q i).hu (q i).hv) (q i).hw).ne'
  have hf (w : Place ℚ) (h : f w ≠ 0) : ∃ v : FinPlace ℚ, w = .fin v ∧
      v.resPrime.val ∈ N.primeFactors ∧ f w = log (v.resPrime.val : ℝ) := by
    cases w with
    | inf w => exfalso; apply h; unfold f jointRad; split <;> rfl
    | fin v =>
      have d : v.resPrime.val ∣ N := by
        by_contra nd
        apply h
        exact ite_eq_left fun i => good v (q i) (fun hd =>
          nd (hd.trans (dvd_prod_of_mem _ (mem_univ i))))
      refine ⟨v, rfl, Nat.mem_primeFactors.mpr ⟨v.resPrime.property, d, hn⟩, ?_⟩
      have de : v.e * v.f = 1 := Place.rat_deg (.fin v)
      have ee : v.e = 1 := Nat.eq_one_of_dvd_one ⟨v.f, de.symm⟩
      unfold f jointRad at h ⊢
      split
      · rename_i e; exact (h (ite_eq_left e)).elim
      · simp [OAI.NumberTheory.Vojta.Geometry.ArithmeticJacobian.step, ee]
  rw [Gauge.mean_place, Nat.radical_eq_prod_primeFactors, Nat.cast_prod, Real.log_prod
    (fun p hp => Nat.cast_ne_zero.mpr (Nat.prime_of_mem_primeFactors hp).ne_zero)]
  simp only [Place.rat_weight, one_mul]
  change ∑ᶠ w, f w ≤ ∑ p ∈ N.primeFactors, log (p : ℝ)
  by_cases hs : (Function.support f).Finite
  · rw [finsum_eq_sum_of_support_subset f (s := hs.toFinset) (by simp)]
    apply Finset.sum_le_sum_of_injOn primeBelow
    · intro v hv w hw he
      obtain ⟨a, rfl, _⟩ := hf v (hs.mem_toFinset.mp hv)
      obtain ⟨b, rfl, _⟩ := hf w (hs.mem_toFinset.mp hw)
      exact congrArg Place.fin (FinPlace.rat_resPrime_injective (Subtype.ext he))
    · intro p hp
      obtain ⟨w, hw, rfl⟩ := mem_image.mp hp
      obtain ⟨a, rfl, ha, _⟩ := hf w (hs.mem_toFinset.mp hw)
      exact ha
    · intro v hv
      obtain ⟨a, rfl, _, e⟩ := hf v (hs.mem_toFinset.mp hv)
      exact e.le
    · exact fun a _ _ => Real.log_natCast_nonneg _
  · rw [finsum_of_infinite_support hs]
    exact Finset.sum_nonneg fun _ _ => Real.log_natCast_nonneg _

theorem product_of_joint (J : JointRadicalBound) (m : ℕ) : ProductBound m := by
  intro ρ hρ _
  obtain ⟨P, hp, H⟩ := J (Fin m) ρ hρ
  obtain ⟨C, hc⟩ := H 1 one_pos
  refine ⟨P, C * cost 1 ℚ, hp, ?_⟩
  intro q hq
  have h := hc ℚ (fun i => (q i).coord) (by rwa [MvPolynomial.aeval_eq_eval])
    (fun i => div_ne_zero (Nat.cast_ne_zero.mpr (q i).hu.ne')
      (Nat.cast_ne_zero.mpr (q i).hw.ne')) (by
        intro i
        apply ne_of_lt
        apply (div_lt_one (Nat.cast_pos.mpr (q i).hw)).mpr
        exact Nat.cast_lt.mpr (by rw [← (q i).add]; exact Nat.lt_add_of_pos_right (q i).hv))
  simp only [Triple.height_coord] at h
  exact h.trans (add_le_add_left (joint_le q) _)

end SquareFull
