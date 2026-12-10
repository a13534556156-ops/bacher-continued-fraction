import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Fourteen rational orbits in Bacher's iteration

Only the fourteen initial values in Roland Bacher's MathOverflow question 429432
(https://mathoverflow.net/questions/429432/) are asserted
to converge here. The continued fraction is computed from the reduced
rational numerator and positive denominator by Euclidean division.
-/

set_option warningAsError true
set_option maxRecDepth 2000
open Filter
open scoped Topology

namespace Bacher14
/-- Run the two-integer Euclidean algorithm, emitting the quotient at every step. -/
def euclidFuel : Nat → Nat → Nat → List Nat
  | 0, _, _ => []
  | f + 1, p, q =>
      if q = 0 then [] else p / q :: euclidFuel f q (p % q)

private theorem euclidFuel_agree (f g p q : Nat) (hf : q ≤ f) (hg : q ≤ g) :
    euclidFuel f p q = euclidFuel g p q := by
  induction f generalizing g p q with
  | zero =>
    have hz : q = 0 := by omega
    subst q
    cases g <;> rfl
  | succ f ih =>
    cases g with
    | zero =>
      have hz : q = 0 := by omega
      subst q
      rfl
    | succ g =>
      by_cases hq : q = 0
      · subst q
        rfl
      · simp only [euclidFuel, if_neg hq]
        have hrem := Nat.mod_lt p (Nat.pos_of_ne_zero hq)
        rw [ih g q (p % q) (by omega) (by omega)]

/-- The starting denominator supplies enough fuel: a nonzero next remainder is smaller. -/
def euclid (p q : Nat) : List Nat := euclidFuel q p q

theorem euclid_zero (p : Nat) : euclid p 0 = [] := rfl

theorem euclid_step (p q : Nat) (hq : 0 < q) :
    euclid p q = p / q :: euclid q (p % q) := by
  cases q with
  | zero => omega
  | succ q =>
    unfold euclid
    simp only [euclidFuel, Nat.succ_ne_zero, if_false]
    have hrem := Nat.mod_lt p hq
    rw [euclidFuel_agree q (p % q.succ) q.succ (p % q.succ) (Nat.le_of_lt_succ hrem) (Nat.le_refl _)]

theorem euclid_scale (p q c : Nat) (hc : 0 < c) :
    euclid (p * c) (q * c) = euclid p q := by
  by_cases hq : 0 < q
  · rw [euclid_step (p * c) (q * c) (Nat.mul_pos hq hc), euclid_step p q hq,
      Nat.mul_div_mul_right p q hc, Nat.mul_mod_mul_right,
      euclid_scale q (p % q) c hc]
  · have hz : q = 0 := by omega
    simp [hz, euclid_zero]
termination_by q
decreasing_by exact Nat.mod_lt p hq

inductive CanonTail : List Nat → Prop
  | last {a} : 2 ≤ a → CanonTail [a]
  | more {a b l} : 1 ≤ a → CanonTail (b :: l) → CanonTail (a :: b :: l)

theorem euclid_tail (p q : Nat) (hq : 0 < q) (hqp : q < p) :
    CanonTail (euclid p q) := by
  rw [euclid_step p q hq]
  by_cases h : p % q = 0
  · rw [h, euclid_zero]
    apply CanonTail.last
    have he := Nat.div_add_mod p q
    rw [h, Nat.add_zero] at he
    by_cases hlo : 2 ≤ p / q
    · exact hlo
    · have hi : p / q ≤ 1 := by omega
      have hb := Nat.mul_le_mul_left q hi
      rw [Nat.mul_one, he] at hb
      omega
  · have hr := Nat.pos_of_ne_zero h
    have hqr := Nat.mod_lt p hq
    have ih := euclid_tail q (p % q) hr hqr
    rw [euclid_step q (p % q) hr] at ih ⊢
    exact CanonTail.more (Nat.div_pos (Nat.le_of_lt hqp) hq) ih
termination_by q
decreasing_by exact Nat.mod_lt p hq

theorem euclid_canonical (p q : Nat) (hq : 0 < q) :
    ∃ a l, euclid p q = a :: l ∧ (l = [] ∨ CanonTail l) := by
  refine ⟨p / q, euclid q (p % q), euclid_step p q hq, ?_⟩
  by_cases h : p % q = 0
  · left
    rw [h, euclid_zero]
  · exact Or.inr (euclid_tail q (p % q) (Nat.pos_of_ne_zero h) (Nat.mod_lt p hq))

private theorem euclid_one (p : Nat) : euclid p 1 = [p] := by
  rw [euclid_step p 1 (by decide), Nat.div_one, Nat.mod_one, euclid_zero]

private theorem tail_sum_nat (m : Nat) (hm : 2 ≤ m) :
    (euclid (3 * m - 1) m).sum = m + 2 := by
  by_cases h2 : m = 2
  · subst m
    decide
  have hm0 : 0 < m := by omega
  have hsplit : 3 * m - 1 = (m - 1) + m * 2 := by omega
  have hrem : m - 1 < m := by omega
  have hdiv : (3 * m - 1) / m = 2 := by
    rw [hsplit, Nat.add_mul_div_left _ _ hm0, Nat.div_eq_of_lt hrem, Nat.zero_add]
  have hmod : (3 * m - 1) % m = m - 1 := by
    rw [hsplit, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hrem]
  have hr1 : 1 < m - 1 := by omega
  have hr0 : 0 < m - 1 := by omega
  have hsplit' : m = 1 + (m - 1) * 1 := by omega
  have hdiv' : m / (m - 1) = 1 := calc
    _ = (1 + (m - 1) * 1) / (m - 1) := congrArg (fun z => z / (m - 1)) hsplit'
    _ = 1 := by
      rw [Nat.add_mul_div_left _ _ hr0, Nat.div_eq_of_lt hr1, Nat.zero_add]
  have hmod' : m % (m - 1) = 1 := calc
    _ = (1 + (m - 1) * 1) % (m - 1) := congrArg (fun z => z % (m - 1)) hsplit'
    _ = 1 := by rw [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hr1]
  rw [euclid_step _ _ hm0, hdiv, hmod, euclid_step _ _ hr0, hdiv', hmod', euclid_one]
  simp only [List.sum_cons, List.sum_nil]
  omega

/-- Interpret a finite list as a simple continued fraction.
The empty tail contributes zero, so a singleton is just its integer. -/
def cfValue : List ℕ → ℚ
  | [] => 0
  | a :: as => a + (cfValue as)⁻¹

theorem euclid_value (p q : ℕ) : cfValue (euclid p q) = (p : ℚ) / q := by
  by_cases hq : 0 < q
  · rw [euclid_step p q hq, cfValue, euclid_value q (p % q), inv_div]
    have hn : (q : ℚ) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt hq)
    have he : (q : ℚ) * (↑(p / q) : ℚ) + (↑(p % q) : ℚ) = (p : ℚ) := by
      exact_mod_cast (Nat.div_add_mod p q)
    apply (eq_div_iff hn).mpr
    rw [add_mul, div_mul_cancel₀ _ hn, mul_comm _ (q : ℚ)]
    exact he
  · have hz : q = 0 := by omega
    simp [hz, euclid_zero, cfValue]
termination_by q
decreasing_by exact Nat.mod_lt p hq

/-- The canonical simple continued-fraction coefficients of a positive rational.
On the intended domain `x > 0`, `num.toNat` is exactly the reduced numerator. -/
def coeffs (x : ℚ) : List ℕ := euclid x.num.toNat x.den

def S (x : ℚ) : ℕ := (coeffs x).sum

def T (x : ℚ) : ℚ := x + 1 / (S x : ℚ)

private theorem reduced_repr (x : ℚ) (hx : 0 ≤ x) :
    (x.num.toNat : ℚ) / x.den = x := by
  have hn := Int.toNat_of_nonneg (Rat.num_nonneg.mpr hx)
  have hc : (x.num.toNat : ℚ) = (x.num : ℚ) := by exact_mod_cast hn
  rw [hc, Rat.num_div_den]

/-- The Euclidean output has the right value and the canonical shape:
a one-term integer, or a tail of positive terms ending in a term at least two. -/
theorem coeffs_canonical (x : ℚ) (hx : 0 < x) :
    cfValue (coeffs x) = x ∧
      ∃ a l, coeffs x = a :: l ∧ (l = [] ∨ CanonTail l) := by
  unfold coeffs
  exact ⟨(euclid_value _ _).trans (reduced_repr x (le_of_lt hx)),
    euclid_canonical _ _ x.den_pos⟩

/-- A positive denominator need not already be reduced to compute the same list. -/
theorem coeffs_div (p q : ℕ) (hq : 0 < q) :
    coeffs ((p : ℚ) / q) = euclid p q := by
  let x : ℚ := (p : ℚ) / q
  have hx : 0 ≤ x := by dsimp [x]; positivity
  have hd : (x.den : ℚ) ≠ 0 := by exact_mod_cast x.den_ne_zero
  have hq' : (q : ℚ) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt hq)
  have he : (p : ℚ) / q = (x.num.toNat : ℚ) / x.den := (reduced_repr x hx).symm
  have hc : p * x.den = x.num.toNat * q := by
    exact_mod_cast ((div_eq_div_iff hq' hd).mp he)
  change euclid x.num.toNat x.den = euclid p q
  calc
    _ = euclid (x.num.toNat * q) (x.den * q) := (euclid_scale _ _ _ hq).symm
    _ = euclid (p * x.den) (q * x.den) := by rw [← hc, Nat.mul_comm x.den q]
    _ = euclid p q := euclid_scale _ _ _ x.den_pos

theorem coeffs_integer (n : ℕ) : coeffs (n : ℚ) = [n] := by
  simpa using (coeffs_div n 1 (by decide)).trans (euclid_one n)

private theorem euclid_sum_pos (p q : ℕ) (hp : 0 < p) (hq : 0 < q) :
    0 < (euclid p q).sum := by
  rw [euclid_step p q hq, List.sum_cons]
  by_cases h : q ≤ p
  · have hd := Nat.div_pos h hq
    omega
  · have hr : 0 < p % q := by rwa [Nat.mod_eq_of_lt (Nat.lt_of_not_ge h)]
    have ht := euclid_sum_pos q (p % q) hq hr
    exact Nat.lt_of_lt_of_le ht (Nat.le_add_left _ _)
termination_by q
decreasing_by exact Nat.mod_lt p hq

theorem S_pos (x : ℚ) (hx : 0 < x) : 0 < S x := by
  have hr := reduced_repr x (le_of_lt hx)
  have hn : 0 < x.num.toNat := by
    by_cases h : x.num.toNat = 0
    · rw [h, Nat.cast_zero, zero_div] at hr
      exact (ne_of_gt hx hr.symm).elim
    · exact Nat.pos_of_ne_zero h
  exact euclid_sum_pos _ _ hn x.den_pos

theorem T_pos (x : ℚ) (hx : 0 < x) : 0 < T x := by
  have hs : (0 : ℚ) < S x := by exact_mod_cast (S_pos x hx)
  unfold T
  positivity

/-- The original question's fourteen specified seeds, in its order. -/
def seeds : List ℚ :=
  [1, 2, 1/2, 1/3, 2/3, 1/4, 3/4, 3/5, 4/5, 5/2, 1/6, 5/6, 5/7, 6/7]

theorem seeds_pos (x : ℚ) (hx : x ∈ seeds) : 0 < x := by
  simp only [seeds, List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with h | h | h | h | h | h | h | h | h | h | h | h | h | h <;>
    subst x <;> norm_num

theorem iterates_pos (x : ℚ) (hx : x ∈ seeds) (n : ℕ) : 0 < (T^[n]) x := by
  induction n with
  | zero => exact seeds_pos x hx
  | succ n ih =>
    rw [Function.iterate_succ_apply']
    exact T_pos _ ih

/-- Check every arc in the finite entry graph using the computed `S`. -/
theorem entry_arcs :
    ([(1, 2), (2, 5/2), (1/2, 1), (1/3, 2/3), (2/3, 1), (1/4, 1/2),
      (3/4, 1), (3/5, 17/20), (17/20, 173/180), (173/180, 179/180),
      (179/180, 1), (4/5, 1), (1/6, 1/3), (5/6, 1), (5/7, 32/35),
      (32/35, 69/70), (69/70, 1), (6/7, 1)] : List (ℚ × ℚ)).all
        (fun (x, y) => decide (T x = y)) = true := by decide +kernel

theorem fourteen_reach (x : ℚ) (hx : x ∈ seeds) :
    ∃ j ≤ 6, (T^[j]) x = 5/2 := by
  simp only [seeds, List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with h | h | h | h | h | h | h | h | h | h | h | h | h | h <;> subst x
  · exact ⟨2, by decide, by decide +kernel⟩
  · exact ⟨1, by decide, by decide +kernel⟩
  · exact ⟨3, by decide, by decide +kernel⟩
  · exact ⟨4, by decide, by decide +kernel⟩
  · exact ⟨3, by decide, by decide +kernel⟩
  · exact ⟨4, by decide, by decide +kernel⟩
  · exact ⟨3, by decide, by decide +kernel⟩
  · exact ⟨6, by decide, by decide +kernel⟩
  · exact ⟨3, by decide, by decide +kernel⟩
  · exact ⟨0, by decide, by decide +kernel⟩
  · exact ⟨5, by decide, by decide +kernel⟩
  · exact ⟨3, by decide, by decide +kernel⟩
  · exact ⟨5, by decide, by decide +kernel⟩
  · exact ⟨3, by decide, by decide +kernel⟩

private def gap (k : ℕ) : ℚ := 3 - 1 / ((2*k : ℕ) : ℚ)

private theorem S_gap (k : ℕ) (hk : 0 < k) : S (gap k) = 2*k + 2 := by
  let m := 2*k
  have hm : 2 ≤ m := by dsimp [m]; omega
  have hm0 : 0 < m := by omega
  have hn0 : 1 ≤ 3*m := by omega
  have hmQ : (m : ℚ) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt hm0)
  have he : gap k = (↑(3*m-1 : ℕ) : ℚ) / m := by
    change (3:ℚ) - 1 / (m : ℚ) = (↑(3*m-1 : ℕ) : ℚ) / m
    calc
      _ = ((3 : ℚ) * (m : ℚ) - 1) / (m : ℚ) := by
        apply (eq_div_iff hmQ).mpr
        rw [sub_mul, div_mul_cancel₀ _ hmQ]
      _ = _ := by rw [Nat.cast_sub hn0, Nat.cast_mul]; simp [m]
  rw [he, S, coeffs_div _ _ hm0]
  exact tail_sum_nat m hm

private theorem T_gap (k : ℕ) (hk : 0 < k) :
    T (gap k) = gap (k * (k+1)) := by
  rw [T, S_gap k hk]
  simp only [gap, Nat.cast_add, Nat.cast_mul, Nat.cast_ofNat, Nat.cast_one]
  have hkq : (0 : ℚ) < k := by exact_mod_cast hk
  have h1 : (k : ℚ) + 1 ≠ 0 := by positivity
  have h2 : (2:ℚ) * k + 2 ≠ 0 := by positivity
  field_simp [ne_of_gt hkq, h1, h2]; ring

private def kSeq : ℕ → ℕ
  | 0 => 1
  | n+1 => kSeq n * (kSeq n + 1)

private theorem kSeq_lower (n : ℕ) : n+1 ≤ kSeq n := by
  induction n with
  | zero => decide
  | succ n ih =>
    change n+1+1 ≤ kSeq n * (kSeq n+1)
    have hk : 1 ≤ kSeq n := by omega
    calc
      _ ≤ kSeq n + 1 := by omega
      _ ≤ _ := by simpa only [Nat.one_mul] using Nat.mul_le_mul_right (kSeq n+1) hk

private theorem iterate_start (n : ℕ) : (T^[n]) (5/2 : ℚ) = gap (kSeq n) := by
  induction n with
  | zero => norm_num [gap, kSeq]
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih, T_gap _ (by have := kSeq_lower n; omega)]
    rfl

private theorem dist_gap (k : ℕ) (hk : 0 < k) :
    dist (↑(gap k) : ℝ) 3 = 1 / ((2*k : ℕ) : ℝ) := by
  rw [Real.dist_eq]
  have hn : (0 : ℝ) ≤ 1 / ((2*k : ℕ) : ℝ) := by positivity
  have he : (3 : ℝ) - 1 / ((2*k : ℕ) : ℝ) - 3 =
      -(1 / ((2*k : ℕ) : ℝ)) := by ring
  simp only [gap, Rat.cast_sub, Rat.cast_ofNat, Rat.cast_div, Rat.cast_one, Rat.cast_natCast]
  rw [he, abs_neg, abs_of_nonneg hn]

/-- For each of the fourteen seeds, the real limit of the exact rational
iteration of `T` is three. This theorem does not assert a limit for other seeds. -/
theorem fourteen_converge (x : ℚ) (hx : x ∈ seeds) :
    Tendsto (fun n : ℕ => (↑((T^[n]) x) : ℝ)) atTop (𝓝 3) := by
  obtain ⟨j, _, hj⟩ := fourteen_reach x hx
  refine Metric.tendsto_atTop.mpr ?_
  intro ε hε
  obtain ⟨N, hN⟩ := exists_nat_gt (1 / ε)
  refine ⟨N+j, fun n hn => ?_⟩
  have he : (T^[n]) x = gap (kSeq (n-j)) := calc
    _ = (T^[n-j+j]) x := congrArg (fun z : ℕ => (T^[z]) x) (by omega)
    _ = (T^[n-j]) ((T^[j]) x) := Function.iterate_add_apply T (n-j) j x
    _ = _ := by rw [hj, iterate_start]
  have hkk := kSeq_lower (n-j)
  have hk : 0 < kSeq (n-j) := by omega
  have hN' : N ≤ 2 * kSeq (n-j) := by omega
  have hN'' : (N : ℝ) ≤ ((2 * kSeq (n-j) : ℕ) : ℝ) := by exact_mod_cast hN'
  rw [he, dist_gap _ hk]
  apply (one_div_lt (by positivity) hε).mpr
  exact lt_of_lt_of_le hN hN''

end Bacher14

#print axioms Bacher14.coeffs_canonical
#print axioms Bacher14.entry_arcs
#print axioms Bacher14.fourteen_reach
#print axioms Bacher14.fourteen_converge
