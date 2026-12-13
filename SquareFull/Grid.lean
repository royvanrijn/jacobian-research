module

public import Mathlib.Combinatorics.Nullstellensatz
public import Mathlib.RingTheory.Radical.NatInt
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Tactic

@[expose] public section


/-! The rational product inequality and the grid argument.
The weights need only cover the primes away from a fixed integer B. -/
noncomputable section
namespace SquareFull
open UniqueFactorizationMonoid Finset Real

structure Triple where
  u : ℕ
  v : ℕ
  w : ℕ
  hu : 0 < u
  hv : 0 < v
  add : u + v = w
  red : u.Coprime w

def Triple.coord (q : Triple) : ℚ := (q.u : ℚ) / q.w
def Triple.terms (q : Triple) : ℕ := q.u * q.v * q.w
lemma Triple.hw (q : Triple) : 0 < q.w := q.add ▸ Nat.add_pos_left q.hu _

/-- Equation (1), with the exceptional set given by an affine equation. -/
def ProductBound (m : ℕ) : Prop :=
  ∀ ρ : ℝ, 0 < ρ → ρ < 1 → ∃ (P : MvPolynomial (Fin m) ℚ) (K : ℝ), P ≠ 0 ∧
    ∀ q : Fin m → Triple, MvPolynomial.eval (fun i => (q i).coord) P ≠ 0 →
      (1 - ρ) * ∑ i, log ((q i).w : ℝ) ≤
        log (radical (∏ i, (q i).terms) : ℕ) + K

lemma radCover {m B : ℕ} (q : Fin m → Triple) (c : Fin m → ℕ)
    (hB : 0 < B) (hc : ∀ i, 0 < c i)
    (cover : ∀ i p, Nat.Prime p → p ∣ (q i).terms → p ∣ B ∨ p ∣ c i) :
    radical (∏ i, (q i).terms) ∣ B * ∏ i, c i := by
  have pos := Nat.mul_pos hB (Finset.prod_pos (s := univ) fun i _ => hc i)
  apply (Nat.radical_dvd_iff pos.ne').mpr
  intro p hp
  obtain ⟨pp, hd, _⟩ := Nat.mem_primeFactors.mp hp
  obtain ⟨i, hi, h⟩ := (pp.prime.dvd_finsetProd_iff _).mp hd
  refine Nat.mem_primeFactors.mpr ⟨pp, pp.dvd_mul.mpr ?_, pos.ne'⟩
  exact (cover i p pp h).imp_right fun d => d.trans (dvd_prod_of_mem c hi)

lemma jointLog {m B : ℕ} (q : Fin m → Triple) (c : Fin m → ℕ)
    (hB : 0 < B) (hc : ∀ i, 0 < c i)
    (cover : ∀ i p, Nat.Prime p → p ∣ (q i).terms → p ∣ B ∨ p ∣ c i) :
    log (radical (∏ i, (q i).terms) : ℕ) ≤ log B + ∑ i, log (c i) := by
  have h := Nat.le_of_dvd (Nat.mul_pos hB (Finset.prod_pos (s := univ) fun i _ => hc i))
    (radCover q c hB hc cover)
  have hc' : ∀ i ∈ (univ : Finset (Fin m)), (c i : ℝ) ≠ 0 :=
    fun i _ => Nat.cast_ne_zero.mpr (hc i).ne'
  rw [← Real.log_prod hc', ← Real.log_mul (by positivity) (Finset.prod_ne_zero_iff.mpr hc'),
    ← Nat.cast_prod, ← Nat.cast_mul]
  exact Real.log_le_log (Nat.cast_pos.mpr (Nat.pos_of_ne_zero radical_ne_zero))
    (Nat.cast_le.mpr h)

/-- The coordinate may be any injection on the selected set. Repetitions in
the Cartesian power are essential here. -/
theorem grid {α : Type*} {m : ℕ} (P : MvPolynomial (Fin m) ℚ) (hP : P ≠ 0)
    (E : Finset α) (f : α → ℚ) (hf : Set.InjOn f E)
    (van : ∀ g : Fin m → α, (∀ i, g i ∈ E) → MvPolynomial.eval (f ∘ g) P = 0) :
    E.card ≤ P.totalDegree := by
  by_contra! h
  apply hP
  apply MvPolynomial.eq_zero_of_eval_zero_at_prod_finset P (fun _ => E.image f)
  · intro i
    rw [card_image_of_injOn hf]
    exact (P.degreeOf_le_totalDegree i).trans_lt h
  · intro x hx
    choose g hg he using fun i => mem_image.mp (hx i)
    rw [show x = f ∘ g from (funext he).symm]
    exact van g hg

/-- A common prime cover with a strict logarithmic saving. There is no
dependence of the exceptional polynomial on the cover or on the heights. -/
theorem shared {m : ℕ} (hm : 0 < m) (V : ProductBound m)
    {ρ : ℝ} (hr : 0 < ρ) (hr' : ρ < 1) :
    ∃ (D : ℕ) (K : ℝ), ∀ {α : Type} (E : Finset α) (q : α → Triple)
      (B : ℕ) (c : α → ℕ), 0 < B → Set.InjOn (fun a => (q a).coord) E →
      (∀ a ∈ E, 0 < c a) →
      (∀ a ∈ E, ∀ p, Nat.Prime p → p ∣ (q a).terms → p ∣ B ∨ p ∣ c a) →
      (∀ a ∈ E, log B + m * log (c a) + K < m * ((1-ρ) * log (q a).w)) →
      E.card ≤ D := by
  obtain ⟨P, K, hP, hV⟩ := V ρ hr hr'
  refine ⟨P.totalDegree, K, ?_⟩
  intro α E q B c hB inj hc cover gap
  apply grid P hP E _ inj
  intro g hg
  by_contra h
  have h₁ := hV (q ∘ g) h
  have h₂ := jointLog (q ∘ g) (c ∘ g) hB (fun i => hc _ (hg i))
    (fun i => cover _ (hg i))
  have : Nonempty (Fin m) := ⟨⟨0, hm⟩⟩
  have h₃ := Finset.sum_lt_sum_of_nonempty (univ_nonempty (α := Fin m))
    (fun i _ => gap _ (hg i))
  simp only [sum_add_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul,
    ← mul_sum] at h₃
  have h₄ := mul_le_mul_of_nonneg_left (h₁.trans (add_le_add_left h₂ K))
    (Nat.cast_nonneg (α := ℝ) m)
  simp only [Function.comp_apply] at h₄
  linarith

end SquareFull
