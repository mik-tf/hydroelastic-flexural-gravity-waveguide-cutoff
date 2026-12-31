# Universal even trapping, nonlocal-to-local symbol sandwich, two-term odd-mode cutoff law, and certified shallow-lead bracket for a smoothly thinned floating Kirchhoff-Love ice sheet over deep water

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-31.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25822973.svg)](https://doi.org/10.5281/zenodo.25822973)

(DOI: [10.5281/zenodo.25822973](https://doi.org/10.5281/zenodo.25822973))

Spectral analysis and formal rational certification of trapped flexural-gravity waveguide modes in an infinite floating Kirchhoff-Love elastic ice sheet with smoothly thinned lead $h(x) = 1 - \alpha \mathrm{sech}^2 x$ ($\alpha \in (0, 1)$), flexural rigidity $D(x) = h(x)^3$, Poisson parameter $p = 1 - \nu \in [0, 2]$ ($-1 < \nu < 1/2$ physical isotropic range, $p = 0$ scalar limit), effective gravity $G \ge 0$, and longitudinal wavenumber $k > 0$ ($z = k^2$), coupled to the Fourier-reduced two-dimensional cross-sectional deep-water problem via the nonlocal Neumann-to-Dirichlet inertia $\mathcal{K}_z^{-1} = (-\partial_x^2 + z)^{-1/2}$ with essential spectrum edge $\omega_{\mathrm{ess}}^2 = (z^2 + G)\sqrt{z}$.

## Main results

- **Essential spectrum invariance, universal even trapping, and ray monotonicity (Theorem 1.1):** Conjugating by $\mathcal{K}_z^{1/2}$ proves essential spectrum invariance $\sigma_{\mathrm{ess}}(H_{\alpha, p, G, z}) = [\omega_{\mathrm{ess}}^2, \infty)$ separately on the even and odd sectors; a wide $\mathrm{sech}(\epsilon x)$ trial establishes at least one even trapped mode for every $\alpha \in (0, 1)$, $k > 0$, $G \ge 0$, and $p \in [0, 2]$; and the inequality $f(t) - t f'(t) \le 3t^2/8$ yields strict ray monotonicity whenever $D_{\min} = (1 - \alpha)^3 \ge 3/8$.
- **Nonlocal-to-local symbol sandwich and two-term odd-mode cutoff law (Theorem 1.2):** Sandwiching $(1 + t)^{-1/2}$ between local polynomials and applying half-line factorization with $g(x) = \tanh x\,(1 + \frac{28 - 18p}{25}\alpha\,\mathrm{sech}^2 x)$ proves uniformly for $p \in [0, 2]$ and bounded $G \ge 0$:
  $k_1^2(\alpha, p, G) = \frac{5}{3\alpha} - \frac{11 + 24p}{15} + O(\alpha)$ as $\alpha \downarrow 0$.
- **Certified scalar rational bracket at $\alpha = 1/100, p = 0, G = 0$ (Theorem 1.3):** Degree-5 Bernstein positivity ($b_{\min} = 839795191/1953125000 > 0$ on $[0, 1]$) at $z = 829/5 = 165.8$ and exact rational moment evaluation ($-2733026518184861/22819427490234375 < 0$) at $z = 166$ certify $165.8 < k_1^2(1/100, 0, 0) < 166$ (under $0.061\%$ relative width in $k$).

## Contents

- `hydroelastic-flexural-gravity-waveguide-cutoff.pdf` and `paper.md`: the research paper.
- `intro/`: companion introduction (`intro.md`, `intro.pdf`) and figure (`intro/figures/make_intro_figures.py`, `intro/figures/fig1_hydroelastic_intro.pdf`).
- `lean/`: standalone Lean 4 formalization (`HydroelasticWaveguide.lean`, statement-audit boundary `Challenge.lean`, `AxiomsCheck.lean`, `lakefile.toml`, `lean-toolchain`).
- `code/`: zero-`libm` C99 directed-rounding interval and exact-rational certifier (`hydroelastic_cert.c`), pure-Python SymPy/`mpmath`/NumPy verifier (`verify_hydroelastic.py`), and reproduction script (`replay.sh`).
- `figures/`: publication figure generator (`make_figures.py`) and PDF figures (`fig1_even_dispersion_and_cutoff.pdf`, `fig2_certified_bracket.pdf`).
- `results/`: archived C99, Python, Lean, and boundary-scan outputs and `SHA256SUMS`.
- `PROVENANCE.md`: timeline, authorship, unformalized-prose inventory, and priority audit record.

## Verification

On x86-64 Linux with `gcc` (verified on GCC 13.3), `objdump`, `nm`, Python 3 (`sympy`, `mpmath`, `numpy`, `matplotlib`), and Lean 4.36.0 (`lake`):

```bash
bash code/replay.sh all
python3 figures/make_figures.py
python3 intro/figures/make_intro_figures.py
cd lean && lake build HydroelasticWaveguide && lake env lean AxiomsCheck.lean && lake env leanchecker HydroelasticWaveguide
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code and Lean 4 formalization are under the MIT license (`LICENSE`).
