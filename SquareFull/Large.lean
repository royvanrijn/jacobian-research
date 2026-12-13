module

public import SquareFull.Count
public import Mathlib.Analysis.SpecialFunctions.Pow.Real

@[expose] public section


noncomputable section
namespace SquareFull
open Finset Real UniqueFactorizationMonoid
variable {plus : Bool} {N X m : ℕ}

def threshold (m N X : ℕ) (ρ K : ℝ) :=
  exp (2*|K|) * (radical N : ℕ) ^ ((2:ℝ)/m) * (2*(X:ℝ)) ^ (2*ρ)

lemma rad_pos (N : ℕ) : 0 < (radical N : ℕ) := Nat.pos_of_ne_zero radical_ne_zero

lemma Rep.gap (r : Rep plus N X) (hm : 0 < m) {ρ K : ℝ} (hr : 0 < ρ)
    (h : threshold m N X ρ K < ((r.A*r.C:ℕ) : ℝ)) :
    log (radical N : ℕ) + m * log (r.x*r.z : ℕ) + K <
      m * ((1-ρ)*log r.triple.w) := by
  have hw := r.triple.hw
  have hU : r.U ≤ r.triple.w := by
    have := r.triple.add
    rcases r.shape with ⟨e,_,_⟩|⟨_,_,e⟩ <;> omega
  have hV : r.V ≤ r.triple.w := by
    have := r.triple.add
    rcases r.shape with ⟨_,e,_⟩|⟨_,e,_⟩ <;> omega
  have hwX : r.triple.w ≤ 2*X := by
    have := r.triple.add
    have := r.gu
    have := r.gv
    rcases r.shape with ⟨e,e',_⟩|⟨_,_,e⟩ <;> omega
  have u : (r.A*r.C)*(r.x*r.z)^2 ≤ r.triple.w^2 := by
    calc
      _ = r.U*r.V := by unfold U V; ring
      _ ≤ _ := by rw [sq]; exact Nat.mul_le_mul hU hV
  have ha := Nat.mul_pos r.hA r.hC
  have hx := Nat.mul_pos r.hx r.hz
  have hX : 0 < X := r.pu.trans_le r.gu
  have rb := rad_pos N
  have b := Real.log_le_log (Nat.cast_pos.mpr (Nat.mul_pos ha (pow_pos hx 2)))
    (Nat.cast_le.mpr u)
  rw [Nat.cast_mul, Nat.cast_pow, Nat.cast_pow, log_mul (by positivity) (by positivity),
    log_pow, log_pow] at b
  have l := Real.log_le_log (Nat.cast_pos.mpr hw) (Nat.cast_le.mpr hwX)
  rw [Nat.cast_mul, Nat.cast_ofNat] at l
  unfold threshold at h
  have e := Real.log_lt_log (by positivity) h
  rw [log_mul (by positivity) (by positivity), log_mul (by positivity) (by positivity),
    log_exp, log_rpow (by positivity), log_rpow (by positivity)] at e
  have mf : (1:ℝ) ≤ m := by exact_mod_cast hm
  have me := mul_lt_mul_of_pos_left e (show (0:ℝ)<m by positivity)
  have cancel : (m:ℝ)*(2/m) = 2 := by field_simp
  have kr : K ≤ (m:ℝ)*|K| := (le_abs_self K).trans (le_mul_of_one_le_left (abs_nonneg _) mf)
  push_cast at b
  push_cast at me
  push_cast
  linarith only [me, kr, congrArg (· * log (radical N : ℕ)) cancel,
    mul_le_mul_of_nonneg_left b (Nat.cast_nonneg (α := ℝ) m),
    mul_le_mul_of_nonneg_left l (show 0 ≤ (m:ℝ)*ρ by positivity)]

theorem countBound (hm : 0 < m) (V : ProductBound m) {ρ : ℝ} (hr : 0 < ρ) (hr' : ρ < 1) :
    ∃ (D : ℕ) (K : ℝ), ∀ (plus : Bool) (N X : ℕ), 0 < N → 0 < X → N ≤ 2*X →
      (pairs plus N X).card ≤ (budget X ^ 4 * ⌊threshold m N X ρ K⌋₊ + D) * budget X := by
  classical
  obtain ⟨D,K,H⟩ := shared hm V hr hr'
  refine ⟨D,K,?_⟩
  intro plus N X hn hx hnx
  let S := pairs plus N X
  choose f hf using fun i : ↥S => reduction hn i
  have inj : Function.Injective (fun i => (f i).pair) := by
    intro i j e
    exact Subtype.ext ((hf i).symm.trans (e.trans (hf j)))
  change S.card ≤ _
  rw [← card_attach (s := S)]
  refine le_trans ?_ (Nat.mul_le_mul_left _
    (tau_le (X := X) hn (by nlinarith)))
  refine byKey S.attach (fun i => (f i).g) _ _
    (fun i _ => Nat.mem_divisors.mpr ⟨(f i).gd,hn.ne'⟩) ?_
  intro s _ i _ hg
  let J := ⌊threshold m N X ρ K⌋₊
  let pred := fun j => (f j).A*(f j).C ≤ J
  rw [← card_filter_add_card_filter_not (s := s) pred]
  apply Nat.add_le_add
  · exact small f inj hx hnx _ (f i).g J (fun j hj => hg j (mem_filter.mp hj).1)
      (fun j hj => (mem_filter.mp hj).2)
  · apply H _ (fun j => (f j).triple) (radical N) (fun j => (f j).x*(f j).z) (rad_pos N)
    · intro a ha b hb he
      exact inj ((f a).coord_inj (f b) ((hg a (mem_filter.mp ha).1).trans
        (hg b (mem_filter.mp hb).1).symm) he)
    · exact fun j _ => Nat.mul_pos (f j).hx (f j).hz
    · exact fun j _ => (f j).cover
    · intro j hj
      apply (f j).gap hm hr
      exact lt_of_not_ge (fun e => (mem_filter.mp hj).2 (Nat.le_floor e))

end SquareFull
