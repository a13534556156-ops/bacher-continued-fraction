# Lean verification

This formalizes the fourteen fixed initial values listed in [Roland Bacher's MathOverflow question](https://mathoverflow.net/questions/429432/curious-sequences-associated-to-continuous-fractions), not the question for all positive rationals. It is a supplement to the written proof.

- `Bacher14.coeffs_canonical`: the reduced rational numerator and positive denominator determine the Euclidean quotient list; it evaluates to the input and has the canonical terminal-term convention. `coeffs_integer` checks the one-term convention, and `S_pos` and `iterates_pos` keep the iteration in its intended domain.
- `Bacher14.entry_arcs` verifies all 18 exact transitions using those coefficients. `Bacher14.fourteen_reach` verifies that each of the fourteen seeds reaches `5/2` in at most six steps. The finite computations use kernel `decide`, not floating point or native evaluation.
- `Bacher14.fourteen_converge` proves the actual real limit. From `5/2` the iterates have the form `3 - 1/(2*k)`, with `k` updating to `k*(k+1)`. The formal proof gives an unbounded lower bound on `k` and checks convergence with the metric epsilon criterion.

## Reproduce

Install [elan](https://github.com/leanprover/elan) if you do not have it. From the directory containing `Bacher14.lean`, `lakefile.toml`, and `lean-toolchain`:

```sh
lean --version
# Run this only when starting without lake-manifest.json:
MATHLIB_NO_CACHE_ON_UPDATE=1 lake update
lake exe cache get Mathlib.Topology.Instances.Real.Lemmas Mathlib.Data.Rat.Cast.Order \
  Mathlib.Tactic.FieldSimp Mathlib.Tactic.NormNum Mathlib.Tactic.Positivity \
  Mathlib.Tactic.Linarith Mathlib.Tactic.Ring
lake build Bacher14
lake env lean Bacher14.lean
```

Toolchain: Lean 4.19.0 (`6caaee842e94`). Mathlib is pinned to `c44e0c8ee63ca166450922a373c7409c5d26b00b` (tag `v4.19.0`). The direct Lean command should print:

```text
'Bacher14.coeffs_canonical' depends on axioms: [propext, Classical.choice, Quot.sound]
'Bacher14.entry_arcs' depends on axioms: [propext]
'Bacher14.fourteen_reach' depends on axioms: [propext]
'Bacher14.fourteen_converge' depends on axioms: [propext, Classical.choice, Quot.sound]
```

These are standard Lean dependencies, not new assumptions for this result. The source contains no `sorry`, `admit`, user-declared axioms, or `native_decide`.
