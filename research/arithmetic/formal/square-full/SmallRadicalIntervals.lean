import SquareFull.Grid
import SquareFull.Product
import SquareFull.Canonical

/-! Small radicals in intervals, from the product inequality used for #943.
Run from formal/square-full with bash check_intervals.sh. -/

noncomputable section
namespace SmallRadicalIntervals
open SquareFull UniqueFactorizationMonoid Finset Real

private def point (n N : ℕ) (hn : 0 < n) (lt : n < N) : Triple where
  u := n / n.gcd N
  v := (N - n) / n.gcd N
  w := N / n.gcd N
  hu := Nat.div_pos (Nat.le_of_dvd hn (Nat.gcd_dvd_left _ _)) (Nat.gcd_pos_of_pos_left _ hn)
  hv := Nat.div_pos (Nat.le_of_dvd (Nat.sub_pos_of_lt lt)
    (Nat.dvd_sub (Nat.gcd_dvd_right _ _) (Nat.gcd_dvd_left _ _))) (Nat.gcd_pos_of_pos_left _ hn)
  add := by
    apply Nat.eq_of_mul_eq_mul_left (Nat.gcd_pos_of_pos_left N hn)
    rw [mul_add, Nat.mul_div_cancel' (Nat.gcd_dvd_left n N),
      Nat.mul_div_cancel' (Nat.dvd_sub (Nat.gcd_dvd_right n N) (Nat.gcd_dvd_left n N)),
      Nat.mul_div_cancel' (Nat.gcd_dvd_right n N), Nat.add_sub_of_le lt.le]
  red := Nat.coprime_div_gcd_div_gcd (Nat.gcd_pos_of_pos_left _ hn)

private lemma coord {n N : ℕ} (hn : 0 < n) (lt : n < N) :
    (point n N hn lt).coord = (n : ℚ) / N := by
  have gd : (↑(n.gcd N) : ℚ) ≠ 0 := by exact_mod_cast (Nat.gcd_pos_of_pos_left N hn).ne'
  change (↑(n / n.gcd N) : ℚ) / ↑(N / n.gcd N) = _
  rw [Nat.cast_div (Nat.gcd_dvd_left _ _) gd, Nat.cast_div (Nat.gcd_dvd_right _ _) gd,
      div_div_div_cancel_right₀ gd]

private lemma cover {n N : ℕ} (hn : 0 < n) (lt : n < N) (p : ℕ) (pp : p.Prime)
    (h : p ∣ (point n N hn lt).terms) :
    p ∣ radical N ∨ p ∣ radical n * (point n N hn lt).v := by
  have rad {a : ℕ} (ha : 0 < a) (d : p ∣ a) : p ∣ radical a := by
    rw [Nat.radical_eq_prod_primeFactors]
    exact dvd_prod_of_mem id (Nat.mem_primeFactors.mpr ⟨pp,d,ha.ne'⟩)
  rw [Triple.terms, pp.dvd_mul, pp.dvd_mul] at h
  rcases h with (h | h) | h
  · exact .inr (dvd_mul_of_dvd_left (rad hn (h.trans
      (Nat.div_dvd_of_dvd (Nat.gcd_dvd_left n N)))) _)
  · exact .inr (dvd_mul_of_dvd_right h _)
  · exact .inl (rad (hn.trans lt) (h.trans (Nat.div_dvd_of_dvd (Nat.gcd_dvd_right n N))))

private lemma cancel {n N : ℕ} (hn : 0 < n) (lt : n < N) :
    let q := point n N hn lt
    log (↑(radical n * q.v) : ℝ) - log q.w = log (radical n : ℕ) + log (↑N - (n : ℝ)) - log N := by
  have gd : (↑(n.gcd N) : ℝ) ≠ 0 := by exact_mod_cast (Nat.gcd_pos_of_pos_left N hn).ne'
  have r : (↑(radical n) : ℝ) ≠ 0 := by exact_mod_cast (Nat.radical_pos n).ne'
  have hN : (↑N : ℝ) ≠ 0 := by exact_mod_cast (hn.trans lt).ne'
  have d : (↑N : ℝ) - n ≠ 0 := (sub_pos.mpr (by exact_mod_cast lt)).ne'
  dsimp only [point]
  rw [Nat.cast_mul, Nat.cast_div (Nat.dvd_sub (Nat.gcd_dvd_right n N)
    (Nat.gcd_dvd_left n N)) gd, Nat.cast_sub lt.le, Nat.cast_div (Nat.gcd_dvd_right n N) gd,
    log_mul r (div_ne_zero d gd), log_div d gd, log_div hN gd]
  ring

/-- The anchor and the individual costs may vary freely subject to this log gap. -/
theorem anchored {m : ℕ} (hm : 0 < m) (V : ProductBound m)
    {ρ : ℝ} (hr : 0 < ρ) (hr' : ρ < 1) :
    ∃ (D : ℕ) (K : ℝ), ∀ (N : ℕ) (E : Finset ℕ),
      (∀ n ∈ E, 0 < n ∧ n < N) →
      (∀ n ∈ E, log (radical N : ℕ) + m * (log (radical n : ℕ) + log (↑N - (n : ℝ))) + K
         < m * ((1-ρ) * log N)) → E.card ≤ D := by
  obtain ⟨D,K,h⟩ := shared hm V hr hr'
  refine ⟨D,K,?_⟩
  intro N E good gap
  let q (a : E) := point a.val N (good _ a.property).1 (good _ a.property).2
  rw [← card_attach]
  refine h E.attach q (radical N) (fun a => radical a.val * (q a).v)
    (Nat.radical_pos _) ?_ ?_ ?_ ?_
  · intro a _ b _ eq
    dsimp only [q] at eq
    rw [coord, coord] at eq
    have ne : (N : ℚ) ≠ 0 := by
      exact_mod_cast ((good _ a.property).1.trans (good _ a.property).2).ne'
    exact Subtype.ext (by exact_mod_cast (div_left_inj' ne).mp eq)
  · exact fun a _ => Nat.mul_pos (Nat.radical_pos _) (q a).hv
  · exact fun a _ => cover (good _ a.property).1 (good _ a.property).2
  · intro a _
    have c := cancel (good _ a.property).1 (good _ a.property).2
    have w : log (q a).w ≤ log N := log_le_log (by exact_mod_cast (q a).hw)
      (by exact_mod_cast Nat.div_le_self N (a.val.gcd N))
    have err := mul_le_mul_of_nonneg_left w (mul_nonneg (Nat.cast_nonneg (α := ℝ) m) hr.le)
    dsimp only [q] at err ⊢
    linarith only [gap _ a.property, congrArg (fun x : ℝ => (m : ℝ) * x) c, err]

/-- Remove the top interval, then repeat below it. The estimate also holds for
closed intervals of length zero and needs no upper restriction on the length. -/
private lemma pack {X L C : ℝ} (hL : 0 < L) (hC : 0 ≤ C) (ok : ℕ → Prop)
    (localBound : ∀ (N : ℕ) (F : Finset ℕ), ok N →
      (∀ n ∈ F, ok n ∧ n < N ∧ (N : ℝ) - n ≤ L) → (F.card : ℝ) + 1 ≤ C)
    (E : Finset ℕ) (Y : ℝ) (hy : 0 ≤ Y)
    (mem : ∀ n ∈ E, ok n ∧ X ≤ n ∧ (n : ℝ) ≤ X + Y) :
    (E.card : ℝ) ≤ C * (1 + Y / L) := by
  induction E using Finset.strongInductionOn generalizing Y with
  | _ E ih =>
    by_cases ne : E.Nonempty
    · let N := E.max' ne
      have hN : N ∈ E := E.max'_mem ne
      let F := E.filter (fun n : ℕ => (N : ℝ) - n ≤ L)
      let G := E.filter (fun n : ℕ => ¬ (N : ℝ) - n ≤ L)
      have top : (F.card : ℝ) ≤ C := by
        have nf : N ∈ F := mem_filter.mpr ⟨hN, by simpa using hL.le⟩
        rw [← card_erase_add_one nf, Nat.cast_add, Nat.cast_one]
        apply localBound N _ (mem _ hN).1
        intro n hn
        obtain ⟨neq, hf⟩ := mem_erase.mp hn
        obtain ⟨he,hd⟩ := mem_filter.mp hf
        exact ⟨(mem _ he).1, lt_of_le_of_ne (le_max' E n he) neq, hd⟩
      have split : (F.card : ℝ) + G.card = E.card := by
        rw [← Nat.cast_add]
        congr 1
        exact card_filter_add_card_filter_not (s := E) (fun n : ℕ => (N : ℝ) - n ≤ L)
      rw [← split]
      by_cases ng : G.Nonempty
      · have rest : ∀ n ∈ G, ok n ∧ X ≤ n ∧ (n : ℝ) ≤ X + (Y - L) := by
          intro n hn
          obtain ⟨he,hd⟩ := mem_filter.mp hn
          exact ⟨(mem _ he).1, (mem _ he).2.1, by linarith [(mem _ hN).2.2]⟩
        obtain ⟨n,hn⟩ := ng
        have hY : 0 ≤ Y - L := by linarith [(rest _ hn).2.1,(rest _ hn).2.2]
        have ss : G ⊂ E := filter_ssubset.mpr ⟨N,hN,by simp [hL.le]⟩
        refine (add_le_add top (ih G ss (Y-L) hY rest)).trans_eq ?_
        rw [sub_div, div_self hL.ne']
        ring
      · rw [not_nonempty_iff_eq_empty.mp ng,card_empty,Nat.cast_zero,add_zero]
        exact top.trans (le_mul_of_one_le_right hC (le_add_of_nonneg_right (div_nonneg hy hL.le)))
    · rw [not_nonempty_iff_eq_empty.mp ne,card_empty,Nat.cast_zero]
      positivity

/-- Fixed-dimensional interval bound. The factor R^(1/m) pays for the anchor. -/
theorem interval {m : ℕ} (hm : 0 < m) (V : ProductBound m)
    {ρ : ℝ} (hr : 0 < ρ) (hr' : ρ < 1) :
    ∃ (C A : ℝ), 0 < C ∧ 0 < A ∧ ∀ (X Y R : ℝ) (E : Finset ℕ),
      0 < X → 0 ≤ Y → 0 < R →
      (∀ n ∈ E, X ≤ n ∧ (n : ℝ) ≤ X + Y ∧ (radical n : ℕ) ≤ R) →
      (E.card : ℝ) ≤ C * (1 + Y / (A * X ^ (1-ρ) / R ^ (1 + 1 / (m : ℝ)))) := by
  obtain ⟨D,K,h⟩ := anchored hm V hr hr'
  have mp : (0 : ℝ) < m := by exact_mod_cast hm
  let A := exp (-(K+1) / m)
  have ap : 0 < A := exp_pos _
  refine ⟨D+1,A,by positivity,ap,?_⟩
  intro X Y R E hx hy hr0 he
  let L := A * X ^ (1-ρ) / R ^ (1 + 1 / (m : ℝ))
  have lp : 0 < L := by unfold L; positivity
  have sil : log R + m * (log R + log L) + K < m * ((1-ρ) * log X) := by
    have e : log R + m * (log R + log L) + K = m * ((1-ρ) * log X) - 1 := by
      unfold L
      rw [log_div (by positivity) (by positivity), log_mul ap.ne' (by positivity),
        log_rpow hx, log_rpow hr0]
      unfold A
      rw [log_exp]
      field_simp
      ring
    linarith
  let ok (n : ℕ) := X ≤ (n : ℝ) ∧ (radical n : ℕ) ≤ R
  apply pack lp (by positivity) ok _ E Y hy
  · intro n hn
    obtain ⟨a,b,c⟩ := he _ hn
    exact ⟨⟨a,c⟩,a,b⟩
  · intro N F hN hf
    suffices F.card ≤ D by exact add_le_add_left (by exact_mod_cast this) _
    apply h N F
    · intro n hn
      exact ⟨by exact_mod_cast hx.trans_le (hf _ hn).1.1, (hf _ hn).2.1⟩
    · intro n hn
      obtain ⟨an,lt,d⟩ := hf _ hn
      have lg {a : ℕ} (ha : ok a) : log (radical a : ℕ) ≤ log R :=
        log_le_log (by exact_mod_cast Nat.radical_pos a) ha.2
      have ld := log_le_log (sub_pos.mpr (by exact_mod_cast lt)) d
      have lx := log_le_log hx hN.1
      exact lt_of_le_of_lt (add_le_add_left (add_le_add (lg hN)
        (mul_le_mul_of_nonneg_left (add_le_add (lg an) ld) mp.le)) K)
          (sil.trans_le (mul_le_mul_of_nonneg_left
            (mul_le_mul_of_nonneg_left lx (sub_nonneg.mpr hr'.le)) mp.le))

/-- Uniform in the radical cap. The dimension is chosen before X, Y, R and E. -/
theorem uniform {δ : ℝ} (hd : 0 < δ) :
    ∃ C : ℝ, 0 < C ∧ ∀ (X Y R : ℝ) (E : Finset ℕ),
      1 ≤ X → 0 ≤ Y → Y ≤ X → 0 < R →
      (∀ n ∈ E, X ≤ n ∧ (n : ℝ) ≤ X + Y ∧ (radical n : ℕ) ≤ R) →
      (E.card : ℝ) ≤ C * (1 + Y * R * X ^ (-1 + δ)) := by
  let ρ := min (δ/2) (1/2)
  have hr : 0 < ρ := lt_min (by positivity) (by norm_num)
  have hr' : ρ < 1 := lt_of_le_of_lt (min_le_right _ _) (by norm_num)
  obtain ⟨m,hm⟩ := exists_nat_gt (1/ρ)
  have mp : (0 : ℝ) < m := (by positivity : 0 < 1/ρ).trans hm
  have sm : 1 / (m : ℝ) ≤ ρ := (div_le_iff₀ mp).mpr (by
    rw [mul_comm]; exact ((div_lt_iff₀ hr).mp hm).le)
  obtain ⟨C,A,cp,ap,h⟩ := interval (by exact_mod_cast mp : 0 < m) (product m) hr hr'
  refine ⟨C * (1 + 2 / A),by positivity,?_⟩
  intro X Y R E hx hy hyx rp he
  have xp : 0 < X := lt_of_lt_of_le zero_lt_one hx
  let B := min R (2 * X)
  have bp : 0 < B := lt_min rp (by positivity)
  have cap : ∀ n ∈ E, X ≤ n ∧ (n : ℝ) ≤ X + Y ∧ (radical n : ℕ) ≤ B := by
    intro n hn
    obtain ⟨a,b,c⟩ := he _ hn
    have d := Nat.radical_le_self_iff.mpr (by exact_mod_cast (xp.trans_le a).ne' : n ≠ 0)
    exact ⟨a,b,le_min c (le_trans (Nat.cast_le.mpr d) (by linarith))⟩
  have small : B ^ (1 / (m : ℝ)) ≤ 2 * X ^ ρ := by
    calc
      _ ≤ (2 * X) ^ (1 / (m : ℝ)) := rpow_le_rpow bp.le (min_le_right _ _) (by positivity)
      _ ≤ (2 * X) ^ ρ := rpow_le_rpow_of_exponent_le (by linarith) sm
      _ ≤ _ := by
        rw [mul_rpow (by norm_num : (0 : ℝ) ≤ 2) xp.le]
        exact mul_le_mul_of_nonneg_right ((rpow_le_rpow_of_exponent_le (by norm_num : (1:ℝ) ≤ 2) hr'.le).trans (rpow_one _).le) (by positivity)
  have loss : Y / (A * X ^ (1-ρ) / B ^ (1 + 1 / (m : ℝ))) ≤
      (2/A) * (Y * R * X ^ (-1 + δ)) := by
    calc
      _ = (Y / (A * X ^ (1-ρ))) * (B * B ^ (1 / (m : ℝ))) := by
        rw [rpow_add bp, rpow_one, div_div_eq_mul_div]
        ring
      _ ≤ (Y / (A * X ^ (1-ρ))) * (R * (2 * X ^ ρ)) :=
        mul_le_mul_of_nonneg_left (mul_le_mul (min_le_left _ _) small (by positivity) rp.le)
          (by positivity)
      _ = 2/A * (Y * R * X ^ (-1 + (ρ+ρ))) := by
        rw [show -1 + (ρ+ρ) = ρ - (1-ρ) by ring, rpow_sub xp ρ (1-ρ)]
        ring
      _ ≤ _ := by
        have r : ρ ≤ δ / 2 := min_le_left _ _
        gcongr
        linarith
  refine (h X Y B E xp hy bp cap).trans ?_
  rw [mul_assoc C]
  have pos : 0 ≤ 2 / A := by positivity
  have pos2 : 0 ≤ Y * R * X ^ (-1 + δ) := by positivity
  exact mul_le_mul_of_nonneg_left (by linarith) cp.le

private lemma radSq {n : ℕ} (f : Full n) : (radical n)^2 ≤ n := by
  let c := f.canonical
  have d : radical n ∣ c.x * c.y := by
    apply (Nat.radical_dvd_iff (Nat.mul_pos c.hx c.hy).ne').mpr
    intro p hp
    obtain ⟨pp,div,_⟩ := Nat.mem_primeFactors.mp hp
    rw [← c.val, pp.dvd_mul] at div
    exact Nat.mem_primeFactors.mpr ⟨pp,pp.dvd_mul.mpr
      (div.imp (fun h => pp.dvd_of_dvd_pow h) (fun h => pp.dvd_of_dvd_pow h)),
      (Nat.mul_pos c.hx c.hy).ne'⟩
  calc
    _ ≤ (c.x * c.y)^2 := Nat.pow_le_pow_left (Nat.le_of_dvd (Nat.mul_pos c.hx c.hy) d) _
    _ ≤ c.x^2 * c.y^3 := by
      rw [mul_pow]
      exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_right c.hy (by decide))
    _ = n := c.val

open scoped Classical

/-- Subpower upper bound in the half-open interval of Erdős #942, including
the square on the left. The predicate on the occupants is explicit. -/
theorem squareInterval {ε : ℝ} (he : 0 < ε) :
    ∃ C : ℝ, 0 < C ∧ ∀ q : ℕ, 0 < q →
      (↑(((Ico (q^2) ((q+1)^2)).filter fun n : ℕ =>
        ∀ p : ℕ, p.Prime → p ∣ n → p^2 ∣ n).card) : ℝ) ≤ C * (q : ℝ)^ε := by
  obtain ⟨C,cp,h⟩ := uniform (by positivity : 0 < ε/2)
  refine ⟨5*C+3,by positivity,?_⟩
  intro q hq
  by_cases q1 : q = 1
  · subst q
    rw [Nat.cast_one,one_rpow,mul_one]
    have b : ((Ico (1^2) ((1+1)^2)).filter fun n : ℕ =>
        ∀ p : ℕ, p.Prime → p ∣ n → p^2 ∣ n).card ≤ 3 :=
      (card_filter_le _ _).trans (by norm_num)
    linarith [show (↑(((Ico (1^2) ((1+1)^2)).filter fun n : ℕ =>
        ∀ p : ℕ, p.Prime → p ∣ n → p^2 ∣ n).card) : ℝ) ≤ 3 by exact_mod_cast b]
  have q2 : (2 : ℝ) ≤ q := by exact_mod_cast (by omega : 2 ≤ q)
  have qp : (0 : ℝ) < q := by positivity
  have one : (1 : ℝ) ≤ (q : ℝ)^ε := one_le_rpow (by linarith) he.le
  refine (h ((q : ℝ)^2) (2 * q) (2 * q) _ (by nlinarith) (by positivity)
    (by nlinarith) (by positivity) ?_).trans ?_
  · intro n hn
    obtain ⟨hi,hp⟩ := mem_filter.mp hn
    obtain ⟨a,b⟩ := mem_Ico.mp hi
    have f : Full n := ⟨lt_of_lt_of_le (by positivity) a,by simpa only [pow_two] using hp⟩
    have u : n ≤ q^2 + 2*q := by nlinarith
    have v : radical n ≤ 2*q := by nlinarith [radSq f]
    exact ⟨by exact_mod_cast a,by exact_mod_cast u,by exact_mod_cast v⟩
  · have eq : 2 * (q : ℝ) * (2 * q) * ((q : ℝ)^2) ^ (-1 + ε/2) = 4 * (q : ℝ)^ε := by
      rw [← rpow_natCast_mul qp.le, Nat.cast_ofNat, show 2 * (-1 + ε / 2) = ε - 2 by ring,
          rpow_sub qp, rpow_two]
      field_simp
      ring
    rw [eq]
    nlinarith

end SmallRadicalIntervals

#print axioms SmallRadicalIntervals.squareInterval
