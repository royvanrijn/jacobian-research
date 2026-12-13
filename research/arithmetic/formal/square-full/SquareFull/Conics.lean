import SquareFull.Distribution

/-! Exact fixed-conic model. Coordinates are positive, ordered and primitive
as roots. Primitive entries impose a second gcd test. -/
noncomputable section
namespace SquareFull
open Finset
open scoped Classical

def roots (p : Pair) : Vector3 := (root p.1,root p.2,root (p.1+p.2))

def box (X : ℕ) := Icc 1 X ×ˢ Icc 1 X ×ˢ Icc 1 X

def conic (X : ℕ) (y : Vector3) :=
  (box X).filter fun x =>
    x.1^2*y.1^3 + x.2.1^2*y.2.1^3 = x.2.2^2*y.2.2^3 ∧
    x.2.2^2*y.2.2^3 ≤ X ∧ gcd3 x.1 x.2.1 x.2.2 = 1

def fromRoots (x y : Vector3) : Pair := (x.1^2*y.1^3,x.2.1^2*y.2.1^3)

lemma roots_inverse {p : Pair} {X : ℕ} (h : p ∈ triples X) :
    fromRoots (roots p) (cubes p) = p := by
  obtain ⟨a,b,_⟩ := mem_triples.mp h
  exact Prod.ext a.val b.val

lemma toConic {p : Pair} {X : ℕ} (h : p ∈ primitiveRoots X) :
    roots p ∈ conic X (cubes p) := by
  obtain ⟨h,hc⟩ := mem_filter.mp h
  obtain ⟨a,b,c,he⟩ := mem_triples.mp h
  have within {n : ℕ} (hn : Full n) (le : n ≤ X) : root n ∈ Icc 1 X :=
    mem_Icc.mpr ⟨hn.root_pos,(Nat.le_of_dvd hn.1 hn.root_dvd).trans le⟩
  apply mem_filter.mpr
  refine ⟨mem_product.mpr ⟨within a ((Nat.le_add_right _ _).trans he),
    mem_product.mpr ⟨within b ((Nat.le_add_left _ _).trans he),within c he⟩⟩,?_,?_,hc⟩
  · simp only [roots,cubes,a.val,b.val,c.val]
  · simpa only [roots,cubes,c.val] using he

def Admissible (y : Vector3) := 0 < y.1 ∧ 0 < y.2.1 ∧ 0 < y.2.2 ∧
  Squarefree y.1 ∧ Squarefree y.2.1 ∧ Squarefree y.2.2

lemma ofConic {x y : Vector3} {X : ℕ} (hy : Admissible y) (hx : x ∈ conic X y) :
    fromRoots x y ∈ primitiveRoots X ∧ cubes (fromRoots x y) = y ∧
      roots (fromRoots x y) = x := by
  obtain ⟨box',e,h,g⟩ := mem_filter.mp hx
  obtain ⟨i,j⟩ := mem_product.mp box'
  obtain ⟨j,k⟩ := mem_product.mp j
  obtain ⟨u,v,w,a,b,c⟩ := hy
  let p := fromRoots x y
  let ca : Coordinates p.1 := ⟨x.1,y.1,(mem_Icc.mp i).1,u,a,rfl⟩
  let cb : Coordinates p.2 := ⟨x.2.1,y.2.1,(mem_Icc.mp j).1,v,b,rfl⟩
  let cc : Coordinates (p.1+p.2) := ⟨x.2.2,y.2.2,(mem_Icc.mp k).1,w,c,e.symm⟩
  have ha := ca.full.canonical.unique ca
  have hb := cb.full.canonical.unique cb
  have hc := cc.full.canonical.unique cc
  have r : roots p = x := Prod.ext ha.1 (Prod.ext hb.1 hc.1)
  have f : p ∈ triples X := mem_triples.mpr ⟨ca.full,cb.full,cc.full,e.le.trans h⟩
  have he : common p = 1 := by
    change gcd3 (roots p).1 (roots p).2.1 (roots p).2.2 = 1
    rwa [r]
  exact ⟨mem_filter.mpr ⟨f,he⟩,Prod.ext ha.2 (Prod.ext hb.2 hc.2),r⟩

/-- Bijection with arbitrary extra restrictions, for example primitive entries.
Squarefree factors may share primes. -/
theorem conicFiber (X : ℕ) (y : Vector3) (hy : Admissible y) (test : Pair → Prop) :
    ((primitiveRoots X).filter fun p => cubes p = y ∧ test p).card =
      ((conic X y).filter fun x => test (fromRoots x y)).card := by
  apply card_bij' (fun p _ => roots p) (fun x _ => fromRoots x y)
  · intro p hp
    obtain ⟨h,e,t⟩ := mem_filter.mp hp
    rw [← e]
    exact mem_filter.mpr ⟨toConic h, by rwa [roots_inverse (mem_filter.mp h).1]⟩
  · intro x hx
    obtain ⟨h,t⟩ := mem_filter.mp hx
    obtain ⟨f,e,_⟩ := ofConic hy h
    exact mem_filter.mpr ⟨f,e,t⟩
  · intro p hp
    obtain ⟨h,e,_⟩ := mem_filter.mp hp
    rw [← e]
    exact roots_inverse (mem_filter.mp h).1
  · intro x hx
    exact (ofConic hy (mem_filter.mp hx).1).2.2

theorem primitive_subset (X : ℕ) : primitive X ⊆ primitiveRoots X := by
  intro p hp
  obtain ⟨h,hc⟩ := mem_filter.mp hp
  have d := (content_bounds h).1
  rw [hc,sq] at d
  exact mem_filter.mpr ⟨h,Nat.eq_one_of_dvd_one ((dvd_mul_right _ _).trans d)⟩

def vectors (X : ℕ) := (box X).filter Admissible

lemma vector_mem {p : Pair} {X : ℕ} (h : p ∈ triples X) : cubes p ∈ vectors X := by
  obtain ⟨a,b,c,he⟩ := mem_triples.mp h
  have within {n : ℕ} (hn : Full n) (le : n ≤ X) : cube n ∈ Icc 1 X := by
    have d : cube n ∣ n := (dvd_mul_of_dvd_right
      (dvd_pow_self _ (by decide : 3 ≠ 0)) _).trans (dvd_of_eq hn.val)
    exact mem_Icc.mpr ⟨hn.cube_pos,(Nat.le_of_dvd hn.1 d).trans le⟩
  exact mem_filter.mpr ⟨mem_product.mpr ⟨within a ((Nat.le_add_right _ _).trans he),
    mem_product.mpr ⟨within b ((Nat.le_add_left _ _).trans he),within c he⟩⟩,
    a.cube_pos,b.cube_pos,c.cube_pos,a.canonical.sf,b.canonical.sf,c.canonical.sf⟩

theorem rootSum (X : ℕ) :
    (primitiveRoots X).card = ∑ y ∈ vectors X, (conic X y).card := by
  rw [card_eq_sum_card_fiberwise (s := primitiveRoots X) (f := cubes) (t := vectors X)
    (fun p hp => vector_mem (mem_filter.mp hp).1)]
  refine sum_congr rfl fun y hy => ?_
  simpa using conicFiber X y (mem_filter.mp hy).2 (fun _ => True)

theorem primitiveSum (X : ℕ) :
    (primitive X).card = ∑ y ∈ vectors X,
      ((conic X y).filter fun x => content (fromRoots x y) = 1).card := by
  rw [card_eq_sum_card_fiberwise (s := primitive X) (f := cubes) (t := vectors X)
    (fun p hp => vector_mem (mem_filter.mp hp).1)]
  refine sum_congr rfl fun y hy => ?_
  convert! conicFiber X y (mem_filter.mp hy).2 (fun p => content p = 1) using 1
  case e'_3 =>
    apply congrArg Finset.card
    ext p
    simp only [mem_filter]
  apply congrArg Finset.card
  ext p
  simp only [mem_filter]
  exact ⟨fun h => ⟨primitive_subset _ h.1,h.2,(mem_filter.mp h.1).2⟩,
    fun h => ⟨mem_filter.mpr ⟨(mem_filter.mp h.1).1,h.2.2⟩,h.2.1⟩⟩

end SquareFull
