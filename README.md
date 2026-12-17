# Resolution of the King and Moser Conjecture on Regularized Average Renyi Output Entropy of Quantum Channels

**Author:** Lluis Eriksson

This repository contains the manuscript (`paper/main.tex`, `paper/main.pdf`) and five independent verification layers for the unconditional resolution of the King and Moser (2011, *J. Math. Phys.* 52, 112202, `arXiv:1105.2282`) conjecture on regularized average Renyi output entropy of finite-dimensional quantum channels across all dimensions and all real Renyi orders $r \in [1/2, \infty)$.

## Verification Layers

1. **Zero-Float Exact Rational Interval Certification (`verify/verify_zero_float.py`):**
   Pure stdlib `fractions.Fraction` + `int` certification with AST audit `(0, 0, 0)` (zero float literals, zero `float()` calls, zero floating-point library imports), certifying all numerical constants, finite-$D$ witness identities, and King and Moser Table 1 endpoints $(c_r, d_r)$, and verifying digit-for-digit parity against `paper/main.tex`:
   ```bash
   python3 verify/verify_zero_float.py --check-tex paper/main.tex
   ```
2. **50-Digit High-Precision Verification (`verify/hp_check.py`):**
   Independent 50-digit `mpmath` numerical quadrature and cross-check (`HP_ALL_PASS`):
   ```bash
   python3 verify/hp_check.py
   ```
3. **Adversarial and Structural Test Suite (`tests/test_adversarial.py`):**
   Positive controls and adversarial negative controls (subadditivity failure for $r < 1/2$, Jensen sign reversal for $r \in [1/2, 1)$, $r = 1$ identity, $D = 1$ boundary, non-CP positive transpose map, finite-$M$ witness convergence, and Monte Carlo checks inside King and Moser's formerly open gap $(c_2, d_2)$):
   ```bash
   pytest -W error tests/test_adversarial.py
   ```
4. **Lean 4.36.0 `Init`-Only Formalization (`lean/`):**
   Pure `Init`-only Lean 4.36.0 formalization (`-DwarningAsError=true`, zero `sorry`/`admit`/`native_decide`, standard axioms subset of `{propext, Quot.sound}`) machine-checking the discrete, algebraic, and combinatorial cores:
   ```bash
   cd lean && lake build && lake env lean AuditAxioms.lean
   ```
5. **Manuscript Compilation (`paper/`):**
   ```bash
   python3 verify/make_figures.py
   cd paper && pdflatex -interaction=nonstopmode main.tex && pdflatex -interaction=nonstopmode main.tex
   ```

## License

MIT License (see `LICENSE`).
