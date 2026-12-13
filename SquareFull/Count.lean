module

public import SquareFull.Reduction

@[expose] public section


/-! Finite counting, with the maximum divisor function absorbing dyadic depths. -/
namespace SquareFull
open Finset
variable {plus : Bool} {N X : ℕ} {α : Type}

def budget (X : ℕ) := (Icc 1 ((2*X)^2)).sup fun k => k.divisors.card

lemma tau_le {k : ℕ} (hk : 0 < k) (h : k ≤ (2*X)^2) :
    k.divisors.card ≤ budget X :=
  Finset.le_sup (f := fun k : ℕ => k.divisors.card) (mem_Icc.mpr ⟨hk,h⟩)

lemma depth_le (hx : 0 < X) : Nat.log 2 X + 1 ≤ budget X := by
  have t := tau_le (X := X) (show 0 < 2 ^ Nat.log 2 X by positivity)
    ((Nat.pow_log_le_self _ hx.ne').trans (by nlinarith))
  simpa [Nat.divisors_prime_pow Nat.prime_two] using t

lemma byKey {β : Type} [DecidableEq β] (s : Finset α) (key : α → β)
    (target : Finset β) (k : ℕ) (maps : ∀ i ∈ s, key i ∈ target)
    (bound : ∀ (t : Finset α), t ⊆ s → ∀ i ∈ t, (∀ j ∈ t, key j = key i) → t.card ≤ k) :
    s.card ≤ k*target.card := by
  apply card_le_mul_card_image_of_maps_to maps
  intro b _
  let t := s.filter (fun i => key i = b)
  by_cases h : t.Nonempty
  · obtain ⟨i,hi⟩ := h
    exact bound t (filter_subset _ _) i hi fun j hj =>
      (mem_filter.mp hj).2.trans (mem_filter.mp hi).2.symm
  · change t.card ≤ k
    simp [not_nonempty_iff_eq_empty.mp h]

namespace Rep
variable (r : Rep plus N X)
lemma xle : r.x^2 ≤ X := (Nat.le_mul_of_pos_left _ r.hA).trans r.gu
lemma zle : r.z^2 ≤ X := (Nat.le_mul_of_pos_left _ r.hC).trans r.gv
lemma xzUnit : r.n.Coprime (r.x*r.z) := by
  apply Nat.Coprime.mul_right
  · exact r.units.1.of_dvd_right (dvd_mul_of_dvd_right (dvd_pow_self _ (by decide : 2 ≠ 0)) _)
  · exact r.units.2.of_dvd_right (dvd_mul_of_dvd_right (dvd_pow_self _ (by decide : 2 ≠ 0)) _)
lemma coeffLe : r.A*r.C ≤ (2*X)^2 := by
  have ha := (Nat.le_mul_of_pos_right r.A (pow_pos r.hx 2)).trans r.gu
  have hc := (Nat.le_mul_of_pos_right r.C (pow_pos r.hz 2)).trans r.gv
  rw [sq]
  exact Nat.mul_le_mul (by omega) (by omega)

def code (s : Rep plus N X) :=
  (r.n.gcd (s.x*r.z+r.x*s.z), Nat.log 2 (s.x^2), Nat.log 2 (s.z^2))

lemma code_inj (s t : Rep plus N X) (gs : s.g = r.g) (gt : t.g = r.g)
    (as' : s.A = r.A) (at' : t.A = r.A) (cs : s.C = r.C) (ct : t.C = r.C)
    (eq : r.code s = r.code t) : s.pair = t.pair := by
  have ns : s.n = r.n := Nat.eq_of_mul_eq_mul_left s.hg
    (s.target.trans (by rw [gs,r.target]))
  have nt : t.n = r.n := Nat.eq_of_mul_eq_mul_left t.hg
    (t.target.trans (by rw [gt,r.target]))
  have es := s.eqn
  have et := t.eqn
  rw [ns,as',cs] at es
  rw [nt,at',ct] at et
  simp only [code, Prod.mk.injEq] at eq
  have ca : r.n.Coprime r.A := r.units.1.of_dvd_right (dvd_mul_right _ _)
  have hc := sameDivisor r.hn r.xzUnit (slopeSq ca es r.eqn) (slopeSq ca et r.eqn) eq.1
  obtain ⟨ex,ez⟩ := sliceUnique r.hn r.hA r.hC s.hx s.hz t.hx t.hz es et eq.2.1 eq.2.2 hc
  unfold pair U V
  rw [gs,gt,as',at',cs,ct,ex,ez]
end Rep

variable (f : α → Rep plus N X) (inj : Function.Injective (fun i => (f i).pair))
include inj

lemma fixedCoeff (hx : 0 < X) (hn : N ≤ 2*X) (s : Finset α) (r : Rep plus N X)
    (g : ∀ j ∈ s, (f j).g = r.g) (a : ∀ j ∈ s, (f j).A = r.A)
    (c : ∀ j ∈ s, (f j).C = r.C) : s.card ≤ budget X ^ 3 := by
  let L := range (Nat.log 2 X + 1)
  have card : s.card ≤ (r.n.divisors ×ˢ L ×ˢ L).card := by
    apply Finset.card_le_card_of_injOn (fun i => r.code (f i))
    · intro i _
      exact mem_product.mpr ⟨Nat.mem_divisors.mpr ⟨Nat.gcd_dvd_left _ _,r.hn.ne'⟩,
        mem_product.mpr ⟨mem_range.mpr (Nat.lt_succ_of_le (Nat.log_mono_right (b := 2) (f i).xle)),
          mem_range.mpr (Nat.lt_succ_of_le (Nat.log_mono_right (b := 2) (f i).zle))⟩⟩
    · intro i hi j hj h
      exact inj (r.code_inj _ _ (g i hi) (g j hj) (a i hi) (a j hj) (c i hi) (c j hj) h)
  simp only [card_product, L, card_range] at card
  have ht := tau_le (X := X) r.hn ((Nat.le_of_dvd r.np r.nd).trans (by nlinarith))
  exact card.trans (by rw [show budget X ^ 3 = budget X * (budget X * budget X) by ring]
                       exact Nat.mul_le_mul ht (Nat.mul_le_mul (depth_le hx) (depth_le hx)))

lemma small (hx : 0 < X) (hn : N ≤ 2*X) (s : Finset α) (g J : ℕ)
    (hg : ∀ i ∈ s, (f i).g = g) (hJ : ∀ i ∈ s, (f i).A*(f i).C ≤ J) :
    s.card ≤ budget X ^ 4 * J := by
  rw [← show (Icc 1 J).card = J by simp]
  refine byKey s (fun i => (f i).A*(f i).C) _ _
    (fun i hi => mem_Icc.mpr ⟨Nat.mul_pos (f i).hA (f i).hC,hJ i hi⟩) ?_
  intro t ts i _ h
  have ht := tau_le (Nat.mul_pos (f i).hA (f i).hC) (f i).coeffLe
  rw [pow_succ]
  refine le_trans ?_ (Nat.mul_le_mul_left _ ht)
  refine byKey t (fun j => (f j).A) _ _ (fun j hj => Nat.mem_divisors.mpr
    ⟨by rw [← h j hj]; exact dvd_mul_right _ _, (Nat.mul_pos (f i).hA (f i).hC).ne'⟩) ?_
  intro u ut k hk eq
  refine fixedCoeff f inj hx hn u (f k)
    (fun j hj => (hg j (ts (ut hj))).trans (hg k (ts (ut hk))).symm) eq ?_
  intro j hj
  apply Nat.eq_of_mul_eq_mul_left (f k).hA
  have e := (h j (ut hj)).trans (h k (ut hk)).symm
  rwa [eq j hj] at e

end SquareFull
