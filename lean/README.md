# Lean 4 development

A Lean 4 development of the exact algebra behind Theorem 1 and Corollary 3 of the paper, and of a finite rational witness for the obstruction to the operator inequality. Lean v4.36.0 (see `lean-toolchain`), core library only, no Mathlib. No `sorry`, no `native_decide`, no new `axiom`. All quantities are rational numbers.

## Build and check

```
lake build
lake env leanchecker NullCone NullCone.Core NullCone.Positive NullCone.Counter NullCone.Axioms
```

`lake build` compiles everything in seconds on a build host; building `NullCone.Axioms` prints the axioms of every headline theorem: only `propext`, `Classical.choice` and `Quot.sound`. `leanchecker` replays the compiled proofs in an independent kernel.

## Files

- `NullCone/Core.lean`: finite lists of cells with positive weights; the exact Cauchy-Schwarz identity (`cs_identity`) and the weighted Cauchy-Schwarz inequality (`weighted_cs`).
- `NullCone/Positive.lean`: finite probability states; the tangent inequality in expectation (`tangent_expect`), the mean-square bound (`mean_sq_le`) and the clock expectation bound of Theorem 1 and Corollary 3 (`clock_expectation_bound`).
- `NullCone/Counter.lean`: 2 by 2 rational symmetric matrices; the branches G1(x) = 1 + x^2/16 and G2(x) = x^2/4 at the levels 0 and 4, the matrix T with rows (2, 7/5) and (7/5, 5), and the facts `T_ge_G1`, `T_ge_G2`, `T_not_ge_F` and `witness_value` (the form equals -4/5 on the vector (1, -1)); `psd_offdiag` is the 2 by 2 necessary condition.
- `NullCone/Axioms.lean`: `#print axioms` for every headline theorem.

## What is assumed

- `clock_expectation_bound` takes the operator form of Theorem 1 as named hypotheses: `hT` (the tangent and triangle steps have given T >= A + sum of w_k d_k^2), `hL0` and `hL` (0 <= L <= sum of d_k). The operator inequalities themselves are not re-proved.
- `tangent_expect` takes the tangent property of g as the named hypothesis `hg`.
- The witness in `Counter.lean` is a finite rational matrix showing that a matrix can dominate both branches without dominating their maximum; it is not the clock operator and does not reproduce the paper's counterexample.
- Proposition 2, Propositions 6 and 6a, Lemma F and the numerical results are not formalized.
