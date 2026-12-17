import Std

/-! 探微 · #75, rank-two end of the K₃,₃ Gram question. Instead of rotating
a binary cubic at its extremum, the coefficient identity below explicitly
expresses 256 times its grid contraction as a sum of products of squares. -/

open Lean.Grind Std
namespace Tanwei.K33Binary

abbrev Histogram := Nat × Nat × Nat × Nat

private def index (h : Histogram) : Nat :=
  343*h.1 + 49*h.2.1 + 7*h.2.2.1 + h.2.2.2

private def lineWeight (bits : Nat) (isColumn : Bool) (i : Nat) : Nat :=
  ((List.range 3).filter fun j => bits.testBit (if isColumn then 3*j+i else 3*i+j)).length

private def hist (bits : Nat) : Histogram :=
  let l := (List.range 3).map (lineWeight bits false) ++
    (List.range 3).map (lineWeight bits true)
  (l.count 0, l.count 1, l.count 2, l.count 3)

private def rows : List Histogram := (List.range 512).map hist
private def cert : List (Histogram × Nat) :=
  [((0,0,0,6),1), ((0,0,2,4),9), ((0,0,4,2),18), ((0,0,6,0),6), ((0,1,2,3),18), ((0,1,4,1),36), ((0,2,2,2),36), ((0,2,4,0),45), ((0,3,2,1),36), ((0,4,0,2),9), ((0,4,2,0),45), ((0,6,0,0),6), ((1,0,3,2),6), ((1,1,3,1),36), ((1,2,3,0),36), ((1,3,1,1),36), ((1,4,1,0),36), ((2,0,4,0),9), ((2,2,2,0),36), ((2,3,0,1),6), ((2,4,0,0),18), ((3,2,1,0),18), ((4,2,0,0),9), ((6,0,0,0),1)]


private def insert (a : Histogram) : List Histogram → List Histogram
  | [] => [a]
  | b :: bs => if index a ≤ index b then a :: b :: bs else b :: insert a bs
private def sorted : List Histogram → List Histogram
  | [] => []
  | a :: bs => insert a (sorted bs)

private theorem insert_perm (a : Histogram) (l : List Histogram) :
    (insert a l).Perm (a::l) := by
  induction l with
  | nil => rfl
  | cons b bs ih =>
    rw [insert]
    split
    · rfl
    · exact (ih.cons b).trans (.swap a b bs)

private theorem sort_perm (l : List Histogram) : (sorted l).Perm l := by
  induction l with
  | nil => rfl
  | cons a bs ih => exact (insert_perm a _).trans (ih.cons a)

set_option maxRecDepth 8000 in
set_option maxHeartbeats 0 in
private theorem hist_exact :
    sorted rows =
      cert.flatMap (fun p => List.replicate p.2 p.1) := by decide +kernel

section Ring
variable {R : Type} [CommRing R]
attribute [local instance] Semiring.natCast

private theorem sum_perm {l m : List R} (h : l.Perm m) : l.sum = m.sum := by
  induction h with
  | nil => rfl
  | cons _ _ ih => simp only [List.sum_cons,ih]
  | swap x y l => simp only [List.sum_cons]; grind
  | trans _ _ ih jh => exact ih.trans jh

private theorem sum_rep (x : R) (n : Nat) :
    (List.replicate n x).sum = (n:R)*x := by
  induction n with
  | zero => simp [Semiring.natCast_zero,Semiring.zero_mul]
  | succ n ih =>
    rw [List.replicate_succ,List.sum_cons,ih,Semiring.natCast_succ]
    grind

private theorem sum_append' (l m : List R) : (l++m).sum = l.sum + m.sum := by
  induction l with
  | nil => simp [show ∀ a : R, 0+a=a by intro a; grind]
  | cons a l ih => simp only [List.cons_append,List.sum_cons,ih]; grind

private theorem flat_sum (l : List (Histogram × Nat)) (f : Histogram → R) :
    ((l.flatMap fun p => List.replicate p.2 p.1).map f).sum =
      (l.map fun p => (p.2:R) * f p.1).sum := by
  induction l with
  | nil => rfl
  | cons p l ih => simp only [List.flatMap_cons,List.map_append,sum_append',
    List.map_replicate,sum_rep,List.map_cons,List.sum_cons,ih]

private def monomial (a b c d : R) (h : Histogram) : R :=
  a^h.1 * b^h.2.1 * c^h.2.2.1 * d^h.2.2.2

def contraction (a b c d : R) : R := (rows.map (monomial a b c d)).sum

private theorem grouped (a b c d : R) :
    contraction a b c d = (cert.map fun p => (p.2:R) * monomial a b c d p.1).sum := by
  unfold contraction
  rw [← sum_perm ((sort_perm rows).map _),
    hist_exact,flat_sum]

def H (a b c d : R) : R := (a-3*c)^2+(3*b-d)^2
def J (a b c d : R) : R := (a+c)^2+(b+d)^2
def U (a b c d : R) : R :=
  (a-3*c)*(a+c)+(3*b-d)*(b+d)+(a+c)^2-(b+d)^2
def V (a b c d : R) : R :=
  (3*b-d)*(a+c)-(a-3*c)*(b+d)+2*(a+c)*(b+d)

set_option maxHeartbeats 0 in
theorem identity (a b c d : R) :
    256 * contraction a b c d =
      (12*H a b c d+36*J a b c d)*((U a b c d)^2+(V a b c d)^2) +
      H a b c d*(H a b c d-2*J a b c d)^2 + (H a b c d)^2*J a b c d +
      47*H a b c d*(J a b c d)^2+15*(J a b c d)^3 := by
  rw [grouped]
  simp only [cert,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,
    monomial,H,J,U,V]
  grind


section Ordered
variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

private theorem square_nonneg (x : R) : 0 ≤ x^2 := by
  rw [Semiring.pow_succ, Semiring.pow_one]
  by_cases h : 0 ≤ x
  · exact OrderedRing.mul_nonneg h h
  · exact OrderedRing.mul_nonneg_of_nonpos_of_nonpos
      (Preorder.le_of_lt (LinearOrder.lt_of_not_le h))
      (Preorder.le_of_lt (LinearOrder.lt_of_not_le h))

theorem nonnegative (a b c d : R) : 0 ≤ contraction a b c d := by
  have hh : 0 ≤ H a b c d := by
    unfold H
    have := square_nonneg (a-3*c)
    have := square_nonneg (3*b-d)
    grind
  have hj : 0 ≤ J a b c d := by
    unfold J
    have := square_nonneg (a+c)
    have := square_nonneg (b+d)
    grind
  have hs : 0 ≤ (U a b c d)^2 + (V a b c d)^2 := by
    have := square_nonneg (U a b c d)
    have := square_nonneg (V a b c d)
    grind
  have hu := OrderedRing.mul_nonneg (OrderedRing.ofNat_nonneg (R:=R) 12) hh
  have hv := OrderedRing.mul_nonneg (OrderedRing.ofNat_nonneg (R:=R) 36) hj
  have hsum : 0 ≤ 12 * H a b c d + 36 * J a b c d := by grind
  have h1 := OrderedRing.mul_nonneg hsum hs
  have h2 := OrderedRing.mul_nonneg hh (square_nonneg (H a b c d-2*J a b c d))
  have h3 := OrderedRing.mul_nonneg (square_nonneg (H a b c d)) hj
  have h4 := OrderedRing.mul_nonneg
    (OrderedRing.mul_nonneg (OrderedRing.ofNat_nonneg (R:=R) 47) hh) (square_nonneg (J a b c d))
  have h5 : 0 ≤ 15*(J a b c d)^3 := by
    rw [Semiring.pow_succ]
    exact OrderedRing.mul_nonneg (OrderedRing.ofNat_nonneg (R:=R) 15)
      (OrderedRing.mul_nonneg (square_nonneg _) hj)
  have hmain := identity a b c d
  by_cases h : 0 ≤ contraction a b c d
  · exact h
  have hp : (0 : R) < 256 := by
    have := OrderedRing.zero_lt_one (R:=R)
    grind
  have hn := OrderedRing.mul_lt_mul_of_pos_left (LinearOrder.lt_of_not_le h) hp
  rw [Semiring.mul_zero] at hn
  rw [hmain] at hn
  grind

end Ordered
end Ring
#print axioms identity
#print axioms nonnegative
end Tanwei.K33Binary
