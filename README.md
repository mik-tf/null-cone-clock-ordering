# A one-mode quantization of the clock bound on a null cone, and its sensitivity to operator ordering

Author: Michaël Perreault

Version 1.3.0, 2026-12-13.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24575468.svg)](https://doi.org/10.5281/zenodo.24575468)

On a vacuum null cone the affine length of a generator is a clock, bounded below by a convex function of the conformal length. The paper asks whether this bound survives quantization in the null-cone scheme of Chandrasekaran. For a free system with N canonical pairs it proves an operator family bound, the expectation bound in every state, and the operator inequality on a spectral window of the length operator. Ordering matters at order hbar: the bound holds in the Weyl ordering and fails at the vacuum when the zero-point constant is removed from the shear, yet survives, at the vacuum and for small kappa, removal of any fraction below one of it. The full operator inequality tau >= F_eps(ell) is false at N=1, and for N>=2 we do not decide it. At N=1 the vacuum is a counterexample for a domain reason, and the Fock-truncated inequality, which holds at small cutoff, fails at large cutoff: we certify a negative vacuum entry at total occupation K=300 and K=400 (epsilon=0.1, kappa=1), and a sketch, not a proof, suggests that it tends to minus infinity as K goes to infinity. Theorem 1, the expectation bound and the window statement hold for every truncation. Version 1.1 withdraws Conjectures 1 and 2 of version 1.0; see the Version history. Version 1.3.0 adds a machine-checked Lean 4 development of the exact algebra behind Theorem 1 and Corollary 3 and of a finite rational witness for the obstruction to the operator inequality; see the Version history.

Companion: the classical bound is in [Affine length bounds the conformal excursion on a null cone: a sharp focusing inequality](https://doi.org/10.5281/zenodo.24572220).

Source: [paper.md](paper.md) and [a-one-mode-quantization-of-the-clock-bound-on-a-null-cone-and-its-sensitivity-to-operator-ordering.pdf](a-one-mode-quantization-of-the-clock-bound-on-a-null-cone-and-its-sensitivity-to-operator-ordering.pdf). Text: CC BY 4.0 ([LICENSE-paper.md](LICENSE-paper.md)). Code in `code/`: MIT ([LICENSE](LICENSE)).

Archive contents: `paper.md` and the PDF; `code/` (Python scripts and their outputs, with the commands in `code/out/README.md`); `lean/` (the Lean 4 development, see below).

## Re-run

Python 3 with numpy, scipy and mpmath. The commands and the output files are listed in [code/out/README.md](code/out/README.md); `code/run_table.sh PYTHON` reruns the numeric table.

## Machine-checked Lean 4 verification

The folder `lean/` holds a Lean 4 development (library `NullCone`, Lean v4.36.0, core library only, no Mathlib) over exact rational arithmetic. It checks the algebra of Theorem 1 and Corollary 3 in a finite spectral model (the weighted Cauchy-Schwarz identity, the tangent inequality in expectation, the variance step and the bound W (T - A) >= L^2), and an exact 2x2 rational witness for the mechanism of the obstruction section: two operator bounds T >= G_1(ell) and T >= G_2(ell) hold while T >= max(G_1, G_2)(ell) fails, with the necessary off-diagonal condition b^2 <= a c. It contains no `sorry`, no `native_decide` and no axiom of its own. It does not reproduce the analytic counterexample at N=1 and does not check the functional analysis: the operator form of Theorem 1, the triangle step L <= sum d_k and the tangent property of the exponential enter as named hypotheses, and the witness is a finite rational matrix, not the clock operator. Build and check with

```
cd lean && lake build
```

and `lake env leanchecker` on the five modules, as described in [lean/README.md](lean/README.md).

## Cite as

Perreault, M. A one-mode quantization of the clock bound on a null cone, and its sensitivity to operator ordering, version 1.3.0. https://doi.org/10.5281/zenodo.24575468 (concept DOI, all versions). The first release, v1.0, is https://doi.org/10.5281/zenodo.24575469. See [CITATION.cff](CITATION.cff).
