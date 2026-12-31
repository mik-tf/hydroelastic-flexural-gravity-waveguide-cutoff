---
title: "How a Smoothly Thinned Lead in a Floating Elastic Ice Sheet over Deep Water Traps Symmetric and Shallow-Lead Antisymmetric Waves"
author: "Michaël Perreault"
description: "A plain-language companion to universal even trapping, the nonlocal-to-local symbol sandwich, the two-term odd-mode cutoff law, and the certified shallow-lead rational bracket for a 2D floating elastic ice sheet."
date: "2026-12-31"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Thin leads in floating ice sheets"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** When a floating sea-ice sheet is slightly thinner along a smooth (everywhere closed, non-cracked) lead, bending waves traveling down the lead feel both reduced plate stiffness and the inertia of the deep water underneath. At least one symmetric flexural-gravity wave stays trapped along the lead at every wavelength, whereas antisymmetric waves in shallow leads only trap once the longitudinal wavenumber exceeds a sharp cutoff that depends on the lead depth and Poisson ratio. This companion introduction explains the nonlocal Neumann-to-Dirichlet water-inertia sandwich, the two-term cutoff formula $5/(3\alpha) - (11 + 24p)/15$, and the certified scalar ($p = 0, G = 0$) rational bracket $165.8 < k_1^2(1/100, 0, 0) < 166$. It accompanies the research paper *Universal even trapping, nonlocal-to-local symbol sandwich, two-term odd-mode cutoff law, and certified shallow-lead bracket for a smoothly thinned floating Kirchhoff-Love ice sheet over deep water*.

**Keywords.** hydroelastic waveguide, flexural-gravity waves, floating ice sheet, odd-mode cutoff, Lean 4.

**MSC 2020.** 35P15, 35P20, 74F10, 74K20, 76B15.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822973](https://doi.org/10.5281/zenodo.25822973). Preprint. CC BY 4.0.*

# Even versus odd waves in a floating ice lead {#sec.intro}

Imagine an infinite sheet of floating sea ice resting on deep ocean water, with a smooth narrow channel where the ice thins gently according to $h(x) = 1 - \alpha \mathrm{sech}^2 x$ ($0 < \alpha < 1$). Because the flexural rigidity $D(x) = h(x)^3$ drops faster than the thickness itself, waves traveling along the channel slow down over the thinned lead and can stay confined instead of radiating outward across the sheet [Por18, PP04, PC07]. Unlike a dry plate in vacuum, however, the water beneath the ice moves whenever the sheet bends, adding a nonlocal Neumann-to-Dirichlet fluid inertia $\mathcal{K}_z^{-1} = (-\partial_x^2 + z)^{-1/2}$ ($z = k^2$) that couples points across the entire lead.

Reflection symmetry across $x = 0$ splits all waves cleanly into even modes (symmetric) and odd modes (antisymmetric, vanishing along the lead centerline). A broad flat profile samples the thinned zone with almost zero bending cost, so at least one even trapped mode exists below the essential spectrum threshold $\omega_{\mathrm{ess}}^2$ (meaning the frequency ratio $\omega_0^2/\omega_{\mathrm{ess}}^2$ stays strictly below $1$) for every lead depth $\alpha \in (0, 1)$, every wavenumber $k > 0$, every nonnegative gravity $G$, and every Poisson parameter $p = 1 - \nu \in [0, 2]$. Moreover, for shallow leads ($D_{\min} \ge 3/8$), for every fixed nonzero admissible wave profile $w$, the edge-subtracted energy $Q_{\alpha, p, G, z}[w]$ (the plate-plus-gravity energy minus $\omega_{\mathrm{ess}}^2 \langle w, \mathcal{K}_z^{-1} w \rangle$) divided by $z$ decreases strictly as $z$ increases. Consequently, in either symmetry class, the trapping set is either empty or consists of all wavenumbers above a single threshold.

![Floating ice-lead geometry and Poisson-shifted odd-mode cutoff. Panel (a) shows the cross section of the floating elastic sheet $h(x) = 1 - \alpha \mathrm{sech}^2 x$ at $\alpha = 0.35$ (translucent teal) resting on 2D deep water (translucent light blue) with reduced water equation $(\partial_x^2 + \partial_\zeta^2 - k^2)\phi = 0$ and nonlocal inertia $\mathcal{K}_z^{-1} = (-\partial_x^2 + z)^{-1/2}$. Panel (b) plots the subleading odd-mode cutoff shift $k_1^2(\alpha, p, 0) - 5/(3\alpha)$ versus $\alpha \in (0, 0.10\rbrack$ for $p = 0.0$ (blue circles), $p = 0.7$ (teal squares), and $p = 1.3$ (red triangles), approaching the exact intercepts $-(11 + 24p)/15$ (stars), together with the certified scalar bracket $\lbrack 165.8, 166\rbrack$ at $\alpha = 0.01$ (amber bar).](figures/fig1_hydroelastic_intro.pdf)

<!-- audio-description
Two-panel figure. Panel (a) shows a cross section of a floating elastic ice sheet shaded translucent teal between -0.5 and +0.5 that thins smoothly to +/-0.325 at x = 0 above a translucent light-blue 2D deep-water region labeled with the reduced equation (d_x^2 + d_zeta^2 - k^2) phi = 0 and nonlocal operator K_z^{-1} = (-d_x^2 + z)^{-1/2}. Panel (b) plots k_1^2 - 5/(3 alpha) versus alpha from 0 to 0.10 for three values of p: p = 0.0 (blue, near star -0.733), p = 0.7 (teal, near star -1.853), and p = 1.3 (red, near star -2.813), with a vertical amber bar at alpha = 0.01 spanning [165.8 - 500/3, 166 - 500/3] on the p = 0.0 curve.
-->

Figure 1 illustrates the floating lead cross section and how increasing $p = 1 - \nu$ shifts the odd-mode cutoff downward.

# Sandwiched water inertia and the certified bracket {#sec.bracket}

To locate the odd-mode cutoff rigorously despite the nonlocal square-root Neumann-to-Dirichlet operator $\mathcal{K}_z^{-1}$ (which acts in Fourier cross-lead wavenumber $\xi$ as $(\xi^2 + z)^{-1/2}$), we sandwich $(1 + t)^{-1/2}$ ($t = \xi^2/z \ge 0$) between two local polynomials: $1 - t/2 + 3t^2/8 - 5t^3/16 \le (1 + t)^{-1/2} \le 1 - t/2 + 3t^2/8$. Completion-of-squares factorization of the fourth-order lower operator around $g(x) = \tanh x\,(1 + \frac{28 - 18p}{25}\alpha \mathrm{sech}^2 x)$ rules out subedge odd modes below threshold, while evaluating $g$ in the sixth-order local upper bound with smooth cutoffs pushes the form strictly negative above threshold, yielding the exact two-term shallow-lead law $k_1^2(\alpha, p, G) = \frac{5}{3\alpha} - \frac{11 + 24p}{15} + O(\alpha)$ uniformly for $p \in [0, 2]$ and bounded gravity $G$.

At $\alpha = 1/100$ in the scalar mathematical limit ($p = 0, G = 0$), the two-term formula predicts $k_1^2 \approx 500/3 - 11/15 \approx 165.933$. Exact degree-5 Bernstein positivity ($b_{\min} = 839795191/1953125000 > 0$) at $z = 165.8$ and exact polynomial moment integration ($-2733026518184861/22819427490234375 < 0$) at $z = 166$ certify $165.8 < k_1^2(1/100, 0, 0) < 166$, with the rational algebraic core formalized in Lean 4 and cross-checked in zero-`libm` C99 interval arithmetic.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to R. Porter, D. Porter, J. Postnova, and R. V. Craster, whose formulations of flexural-gravity wave trapping and variable-thickness plate waveguides in *Trapping of waves by thin floating ice floes* [Por18], *Approximations to wave scattering by an ice sheet of variable thickness over undulating bed topography* [PP04], and *Trapped modes in topographically varying elastic waveguides* [PC07] led us to the odd-mode cutoff law on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full proofs, Lean 4 formalization, zero-`libm` C99 interval certifier, and pure-Python spectral verification are presented in the accompanying research paper *Universal even trapping, nonlocal-to-local symbol sandwich, two-term odd-mode cutoff law, and certified shallow-lead bracket for a smoothly thinned floating Kirchhoff-Love ice sheet over deep water*.

# References {#sec.refs .unnumbered}

**[PC07]** J. Postnova and R. V. Craster, *Trapped modes in topographically varying elastic waveguides*, Wave Motion **44** (2007), 205-221, doi:10.1016/j.wavemoti.2006.10.002.

**[Por18]** R. Porter, *Trapping of waves by thin floating ice floes*, Q. J. Mech. Appl. Math. **71** (2018), 495-520, doi:10.1093/qjmam/hby014.

**[PP04]** D. Porter and R. Porter, *Approximations to wave scattering by an ice sheet of variable thickness over undulating bed topography*, J. Fluid Mech. **509** (2004), 145-179, doi:10.1017/S0022112004009267.
