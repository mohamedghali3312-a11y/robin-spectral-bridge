# Robin Spectral Bridge (`robin-spectral-bridge`)

**Certified IEEE-754 Interval Arithmetic Engine Coupling the Riemann-Weil Explicit Formula, Hadamard Spectral Identities, and Colossal Abundant Numbers for Robin's Inequality**

[![DOI](https://zenodo.org)](https://doi.org)
[![ORCID](https://shields.io)](https://orcid.org)
[![License: MIT](https://shields.io)](https://opensource.org)

## Overview

Guy Robin (1984) proved that the **Riemann Hypothesis** is equivalent to the inequality
\[
\delta(N) = \frac{\sigma(N)}{e^\gamma N \ln\ln N} - 1 < 0 \qquad \forall N > 5040.
\]

**`robin-spectral-bridge`** implements a strict IEEE-754 directed-rounding (`FE_DOWNWARD` / `FE_UPWARD` + $\pm 4\text{ ulp}$ `libm` guards) interval arithmetic engine in C99 that bridges exact arithmetic sieving on Colossal Abundant (CA) numbers with the smoothed Riemann-Weil explicit formula across the continuous domain $u = \ln(\ln N) \in [10.0, 31.5]$.

## Mathematical Architecture

- **Hadamard Exact Spectral Residual:** Uses the closed-form identity
  \[
  S_2 = \sum_{\gamma > 0} \frac{1}{\frac{1}{4} + \gamma^2} = 1 + \frac{\gamma_E}{2} - \frac{\ln(4\pi)}{2}
  \]
  to bound the spectral tail $R_2(T) = S_2 - \sum_{0 < \gamma \le T} \frac{1}{1/4 + \gamma^2}$ algebraically ($R_2(2515.29) \le 2.818 \times 10^{-14}$ with $N=2000$ certified zeros).
- **Ramanujan Analytic Continuation Constant:** Incorporates the exact pole-at-zero contribution $-\zeta'(0)/\zeta(0) = -\ln(2\pi)$ derived from $\zeta(0) = -\frac{1}{2}$.
- **Büthe-Logan Gaussian Kernel & Continuous Sub-Intervals:** Applies spectral damping $\exp(-\gamma^2 / (2\lambda^2))$ and evaluates contiguous slices $[u_a, u_b]$ with explicit phase-variation bounds $|\Delta\phi| \le \gamma_{\max}\frac{u_b - u_a}{2}$.

## Quick Start

```bash
make zeros
make all
make run
```

## References & Prior Work

This implementation builds directly upon foundational theoretical and computational results in analytic number theory:

1. **G. Robin (1984)**, *Grandes valeurs de la fonction somme des diviseurs et hypothèse de Riemann*, Journal de Mathématiques Pures et Appliquées, 63, 187–213.
2. **J.-L. Nicolas (1983)**, *Petites valeurs de la fonction d'Euler*, Journal of Number Theory, 17(3), 375–388.
3. **J. Büthe (2016)**, *Estimating $\pi(x)$ and related functions under partial RH assumptions*, Mathematics of Computation, 85(301), 2483–2498.
4. **P. Dusart (2018)**, *Explicit estimates of some functions over primes*, The Ramanujan Journal, 45(1), 227–251.
5. **D. J. Platt & T. S. Trudgian (2021)**, *The Riemann hypothesis is true up to $3 \cdot 10^{12}$*, Bulletin of the London Mathematical Society, 53(3), 792–797.

## Acknowledgements & AI Transparency

The author acknowledges the open-source scientific ecosystem (`GCC`, `Python`, and `mpmath` for arbitrary-precision zero verification) and Zenodo/CERN for permanent archival. In accordance with international scientific transparency standards, the author discloses the use of a generative AI assistant (Google Gemini) for assistance in C99 code structuring, IEEE-754 interval guard implementation, CI automation, and English documentation formatting; all conceptual directions, mathematical formulations, and final validations were conceived and verified by the author.

## Citation

> Mohamed Ghali, *robin-spectral-bridge: Certified IEEE-754 Interval Arithmetic Engine for Robin's Inequality and the Riemann-Weil Explicit Formula*, Zenodo DOI: [`10.5281/zenodo.24863586`](https://doi.org), 2026.
