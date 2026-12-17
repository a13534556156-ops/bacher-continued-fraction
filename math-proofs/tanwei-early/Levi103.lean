import Std

/-! 探微 · #103. Finite, unnormalized, signed test on a disconnected pair
of simple 3-uniform hypergraphs. No Mathlib; no native evaluation.
The bipartite contraction is a square for every symmetric kernel over
every scalar system with the displayed elementary sum/product laws.
A tuple list may enumerate all nine-tuples with multiplicity; the weight
is arbitrary, in particular the product of the nine vertex weights. -/
namespace Tanwei.Levi103
abbrev Hyper := List (List Nat)
def M : Hyper :=
  [[0,1,3],[1,5,7],[2,6,7],[3,6,8],[2,4,5],[0,3,5],[1,2,6],[4,7,8],[0,4,8]]
def MT : Hyper :=
  [[0,5,8],[0,1,6],[2,4,6],[0,3,5],[4,7,8],[1,4,5],[2,3,6],[1,2,7],[3,7,8]]

def valid (T : Hyper) : Bool :=
  T.length == 9 && T.all (fun e =>
    e.length == 3 && decide (e.Pairwise (· < ·)) && e.all (· < 9)) &&
  decide T.Nodup

def inc (T : Hyper) : List (Nat × Nat) :=
  (List.range T.length).flatMap fun i => (T[i]!).map fun j => (i,j)
theorem incidence : (inc MT).Perm ((inc M).map Prod.swap) := by decide +kernel

def total (T : Hyper) (g : Nat → Int) : Int :=
  ((List.range (2^9)).map fun mask =>
    (T.map fun e => g ((e.filter fun j => mask.testBit j).length)).prod).sum
def w : Nat → Int
  | 0 => -1
  | 2 => 2
  | _ => 0

set_option maxRecDepth 4000 in
set_option maxHeartbeats 8000000 in
theorem values : total M w = -65 ∧ total MT w = 511 := by decide +kernel

section
variable {R : Type} [Add R] [Zero R] [Mul R] [One R] {X : Type}

omit [Add R] [Zero R] in
private theorem mulperm (mc : ∀ x y z : R, x * (y * z) = y * (x * z))
    {L K : List R} (h : L.Perm K) : L.prod = K.prod := by
  induction h with
  | nil => rfl
  | cons _ _ ih => simp only [List.prod_cons, ih]
  | swap x y l => simp only [List.prod_cons]; exact mc _ _ _
  | trans _ _ ih jh => exact ih.trans jh

omit [Mul R] [One R] in
private theorem addsum (ac : ∀ x y z : R, x + (y + z) = y + (x + z))
    (aa : ∀ x y z : R, (x + y) + z = x + (y + z)) (az : ∀ x : R, 0 + x = x) (L : List X) (f g : X → R) :
    (L.map (fun x => f x + g x)).sum = (L.map f).sum + (L.map g).sum := by
  induction L with
  | nil => simp only [List.map_nil, List.sum_nil, az]
  | cons x l ih =>
    simp only [List.map_cons, List.sum_cons, ih]
    rw [aa, aa, ac (g x)]

omit [Mul R] [One R] in
private theorem flip (ac : ∀ x y z : R, x + (y + z) = y + (x + z))
    (aa : ∀ x y z : R, (x + y) + z = x + (y + z)) (az : ∀ x : R, 0 + x = x) (L K : List X) (f : X → X → R) :
    (L.map fun x => (K.map fun y => f x y).sum).sum =
    (K.map fun y => (L.map fun x => f x y).sum).sum := by
  induction L with
  | nil =>
    induction K with
    | nil => rfl
    | cons y k ih => simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, az] at ih ⊢; exact ih
  | cons x l ih =>
    simp only [List.map_cons, List.sum_cons, ih]
    exact (addsum ac aa az K (fun y => f x y) (fun y => (l.map fun z => f z y).sum)).symm

def levi (T : Hyper) (L : List (Nat → X)) (weight : (Nat → X) → R)
    (W : X → X → R) : R :=
  (L.map fun u => (L.map fun v => (weight u * weight v) *
    ((inc T).map fun e => W (u e.1) (v e.2)).prod).sum).sum

theorem square (ac : ∀ x y z : R, x + (y + z) = y + (x + z))
    (aa : ∀ x y z : R, (x + y) + z = x + (y + z)) (az : ∀ x : R, 0 + x = x)
    (mc : ∀ x y z : R, x * (y * z) = y * (x * z))
    (cm : ∀ x y : R, x * y = y * x)
    (L : List (Nat → X)) (weight : (Nat → X) → R)
    (W : X → X → R) (hs : ∀ x y, W x y = W y x) :
    ∃ z : R, levi M L weight W * levi MT L weight W = z * z := by
  refine ⟨levi M L weight W, ?_⟩
  have h : levi MT L weight W = levi M L weight W := by
    unfold levi
    rw [flip ac aa az]
    congr 1
    apply congrArg (List.map · L)
    funext v
    congr 1
    apply congrArg (List.map · L)
    funext u
    rw [cm (weight u) (weight v)]
    rw [mulperm mc (incidence.map (fun e => W (u e.1) (v e.2)))]
    simp only [List.map_map, Function.comp_def, Prod.swap]
    congr 2
    apply congrArg (List.map · (inc M))
    funext e
    exact hs _ _
  rw [h]

end
theorem finite_counterexample :
    valid M = true ∧ valid MT = true ∧ total M w * total MT w < 0 ∧
    ∀ (X : Type) (L : List (Nat → X)) (weight : (Nat → X) → Int)
      (W : X → X → Int), (∀ x y, W x y = W y x) →
        0 ≤ levi M L weight W * levi MT L weight W := by
  refine ⟨by decide, by decide, ?_, ?_⟩
  · rw [values.1, values.2]; decide
  · intro X L weight W hs
    obtain ⟨z, hz⟩ := square Int.add_left_comm Int.add_assoc Int.zero_add Int.mul_left_comm Int.mul_comm L weight W hs
    rw [hz]
    by_cases h : 0 ≤ z
    · exact Int.mul_nonneg h h
    · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)

#print axioms square
#print axioms finite_counterexample
end Tanwei.Levi103
