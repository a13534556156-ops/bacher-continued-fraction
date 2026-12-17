import Lean
namespace PositiveAll134

theorem factors (xi x : Int) : (xi+x)*(xi-x) = xi^2-x^2 := by grind

theorem normalized_cube_factor (s : Int) :
    (s-1)^3+1=s*(3-3*s+s^2) := by grind

theorem flag_derivative_numerator (q t : Int) :
    (-q^2)*(q^2+q*t)-(-q-q^2*t)*q=q^2-q^4 := by grind

theorem gram_parseval_form (a b c d : Int) :
    2*(a^2+b^2+c^2+d^2+a*c+b*d)
      = (a+c)^2+(b+d)^2+a^2+b^2+c^2+d^2 := by grind

def rhsTable : List Nat :=
  [3^2,15613^3,3^4,65^7,2^9,113^7,71^2,21063928^2,122^2,30042907^2]

def finiteSafe (M : Nat) : Bool :=
  (List.range 16).all (fun a => (List.range 53).all
    (fun n => if n < 13 then true else a^n != M))
theorem rhs_checked : rhsTable.all finiteSafe = true := by decide
theorem rhs_small : rhsTable.all (fun M => M < 2^52) = true := by decide

theorem no_high_power {M n z : Nat} (hM : M ∈ rhsTable)
    (hn : 13 ≤ n) (hz : 2 ≤ z) : z^n ≠ M := by
  intro heq
  have hsmall : M < 2^52 := of_decide_eq_true ((List.all_eq_true.mp rhs_small) M hM)
  have hzn : n < 53 := by
    apply Classical.byContradiction
    intro h
    have h1 : 52 ≤ n := by omega
    have h2 : 2^52 ≤ 2^n := Nat.pow_le_pow_right (by decide) h1
    have h3 : 2^n ≤ z^n := Nat.pow_le_pow_left hz n
    omega
  have hzb : z < 16 := by
    apply Classical.byContradiction
    intro h
    have hf : 16 ≤ z := by omega
    have h1 : 16^13 ≤ z^13 := Nat.pow_le_pow_left hf 13
    have h2 : z^13 ≤ z^n := Nat.pow_le_pow_right (by omega) hn
    have h3 : 16^13 = 2^52 := by decide
    omega
  have h0 := (List.all_eq_true.mp rhs_checked) M hM
  unfold finiteSafe at h0
  have h1 := (List.all_eq_true.mp h0) z (List.mem_range.mpr hzb)
  have h2 := (List.all_eq_true.mp h1) n (List.mem_range.mpr hzn)
  simp [show ¬n < 13 by omega, heq] at h2

theorem retained :
    (2213459:Nat)^2+1414^3=65^7 ∧
    (15312283:Nat)^2+9262^3=113^7 ∧
    (13:Nat)^2+7^3=2^9 ∧
    Nat.gcd 2213459 1414=1 ∧ Nat.gcd 15312283 9262=1 ∧ Nat.gcd 13 7=1 := by decide

#print axioms factors
#print axioms normalized_cube_factor
#print axioms flag_derivative_numerator
#print axioms gram_parseval_form
#print axioms rhs_checked
#print axioms rhs_small
#print axioms no_high_power
#print axioms retained
end PositiveAll134
