---
title: "Universal even trapping, nonlocal-to-local symbol sandwich, two-term odd-mode cutoff law, and certified shallow-lead bracket for a smoothly thinned floating Kirchhoff-Love ice sheet over deep water"
author: "Michaël Perreault"
description: "Universal even flexural-gravity trapping, shallow-groove ray monotonicity, nonlocal-to-local symbol sandwich, two-term odd-mode cutoff law 5/(3 alpha) - (11 + 24p)/15 + O(alpha), and certified rational bracket 165.8 below k_1^2(1/100, 0, 0) below 166 for a 2D floating Kirchhoff-Love elastic ice sheet over deep water."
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
header_title: "Hydroelastic flexural-gravity waveguide"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We establish the trapped-mode spectrum of an infinite floating Kirchhoff-Love elastic ice sheet with smoothly thinned lead $h(x) = 1 - \alpha \mathrm{sech}^2 x$ ($\alpha \in (0, 1)$), flexural rigidity $D(x) = h(x)^3$, Poisson parameter $p = 1 - \nu \in [0, 2]$ (physical isotropic range $1/2 < p < 2$, scalar mathematical limit $p = 0$), gravity $G = g_{\mathrm{eff}} \ge 0$, and longitudinal wavenumber $k > 0$ ($z := k^2$), coupled to the Fourier-reduced two-dimensional cross-sectional deep-water problem via the nonlocal Neumann-to-Dirichlet inertia $\mathcal{K}_z^{-1} = (-\partial_x^2 + z)^{-1/2}$ with essential spectrum edge $\omega_{\mathrm{ess}}^2 = (z^2 + G)\sqrt{z}$. First, conjugating by $\mathcal{K}_z^{1/2}$ proves essential spectrum invariance in both parities, a wide trial proves universal even trapping for every $\alpha \in (0, 1)$, $k > 0$, $G \ge 0$, and $p \in [0, 2]$, and the derivative bound $f(t) - t f'(t) \le 3t^2/8$ yields strict ray monotonicity of trapping thresholds whenever $D_{\min} \ge 3/8$. Second, sandwiching $(1 + t)^{-1/2}$ between local polynomials and applying a half-line completion of squares with $g(x) = \tanh x\,(1 + \frac{28 - 18p}{25}\alpha\,\mathrm{sech}^2 x)$ proves uniformly for $p \in [0, 2]$ and bounded $G \ge 0$ the two-term odd-mode cutoff law $k_1^2(\alpha, p, G) = \frac{5}{3\alpha} - \frac{11 + 24p}{15} + O(\alpha)$ as $\alpha \downarrow 0$. Third, for $\alpha = 1/100, p = 0, G = 0$, degree-5 Bernstein positivity ($b_{\min} = 839795191/1953125000$) at $z = 829/5$ and exact moment evaluation ($-2733026518184861/22819427490234375$) at $z = 166$ certify $165.8 < k_1^2(1/100, 0, 0) < 166$, with its rational algebraic core formalized in Lean 4 and verified in zero-`libm` C99 interval arithmetic.

**Keywords.** hydroelastic waveguide, flexural-gravity waves, floating ice sheet, Dirichlet-to-Neumann operator, odd-mode cutoff, Bernstein polynomial, interval arithmetic, Lean 4.

**MSC 2020.** 35P15, 35P20, 74F10, 74K20, 76B15.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822973](https://doi.org/10.5281/zenodo.25822973). Preprint. CC BY 4.0.*

# Introduction {#sec.intro}

Flexural-gravity waves propagating along a thin elastic ice sheet floating on deep water can exhibit localized waveguide modes when a channel-like variation in thickness or geometry lowers the local bending stiffness relative to the uniform plate [Squ07, KPV11]. In marine and polar hydrodynamics, smooth leads and thinned channels guide wave energy longitudinally along the lead axis while decaying exponentially in the cross-lead direction. Classical studies treat the flexural response of floes and sheets of variable thickness [MS94, PP04], scattering by narrow cracks [EP03, PE06], and trapped flexural-gravity waves around finite strips and floating floes [Por18], alongside dry variable-thickness plane-strain waveguides [PC07].

A targeted literature search conducted on 30 December 2026 across arXiv, Crossref, Zenodo, GitHub, Hexagon, and the live and static Lean Zulip archive (partial coverage: OpenAlex and automated Zenodo index queries were incomplete; Google Scholar, MathSciNet, and zbMATH were not separately searched) found no prior proof of the exact two-term odd-mode cutoff law $k_1^2(\alpha, p, G) = \frac{5}{3\alpha} - \frac{11 + 24p}{15} + O(\alpha)$ or a certified rational enclosure for a smoothly thinned floating elastic lead.

Consider an infinite floating Kirchhoff-Love ice sheet of dimensionless thickness $h(x) = 1 - \alpha \mathrm{sech}^2 x$ ($\alpha \in (0, 1)$), flexural rigidity $D(x) = h(x)^3$, Poisson parameter $p := 1 - \nu$ (physical isotropic range $-1 < \nu < 1/2$, i.e. $1/2 < p < 2$; we prove Theorems 1.1 and 1.2 uniformly for $p \in [0, 2]$ so as to include the scalar mathematical limit $p = 0$), and effective gravity parameter $G = g_{\mathrm{eff}} \ge 0$, coupled to an inviscid incompressible 3D fluid half-space $\{(x, y, \zeta) : x, y \in \mathbb{R}, \zeta < 0\}$ of infinite depth. Neglecting sheet inertia (plate mass per unit area), ice draft, and finite water depth, Fourier separation of harmonic waves proportional to $e^{i k y - i\omega t}$ with frequency $\omega > 0$ and longitudinal wavenumber $k > 0$ ($z := k^2 > 0$) along the lead axis $y$ yields the reduced two-dimensional cross-sectional Laplace problem $\partial_x^2 \phi + \partial_\zeta^2 \phi - k^2 \phi = 0$ in $\zeta < 0$ with decay $\phi \to 0$ as $\zeta \to -\infty$, kinematic condition $\partial_\zeta \phi|_{\zeta = 0} = -i\omega w$, and dynamic plate balance on $\zeta = 0$. Using the unitary Fourier transform $\hat{w}(\xi) = (2\pi)^{-1/2} \int_{\mathbb{R}} e^{-i\xi x} w(x)\,dx$, the fluid velocity potential at the interface acts via the nonlocal Neumann-to-Dirichlet inertia operator $\mathcal{K}_z^{-1} := (-\partial_x^2 + z)^{-1/2}$, whose Fourier multiplier is $(\xi^2 + z)^{-1/2}$.

The resulting self-adjoint generalized eigenvalue problem is $\mathcal{B}_{\alpha, p, z} w + G w = \omega^2 \mathcal{K}_z^{-1} w$, where the full operator $\mathcal{B}_{\alpha, p, z} + G I$ is associated with the symmetric quadratic form on $H^2(\mathbb{R})$:
$$q_{\alpha, p, G, z}[w] = \int_{\mathbb{R}} D\big(|w''|^2 + 2z(1 - \nu)|w'|^2 + z^2 |w|^2 - 2\nu z\,\mathrm{Re}(w'' \overline{w})\big)\,dx + G \int_{\mathbb{R}} |w|^2\,dx.$$
Integrating $-2\nu z \int_{\mathbb{R}} D\,\mathrm{Re}(w''\overline{w})\,dx$ by parts once gives $2\nu z \int_{\mathbb{R}} D|w'|^2\,dx - \nu z \int_{\mathbb{R}} D''|w|^2\,dx$, so with $p = 1 - \nu$ (hence $-\nu = p - 1$),
$$q_{\alpha, p, G, z}[w] = \int_{\mathbb{R}} \Big(D |w''|^2 + 2z D |w'|^2 + \big(D z^2 + (p - 1)z D'' + G\big)|w|^2\Big)\,dx.$$
For the uniform flat sheet ($\alpha = 0, D \equiv 1$), the dispersion curve $\omega_{\mathrm{flat}}^2(\xi) = ((\xi^2 + z)^2 + G)\sqrt{\xi^2 + z}$ attains its minimum at $\xi = 0$, giving the essential spectrum threshold
$$\omega_{\mathrm{ess}}^2(z, G) := (z^2 + G)\sqrt{z}.$$
Writing $S(x) := \mathrm{sech}^2 x$, $T(x) := \tanh x$, $t := \xi^2/z \ge 0$, and $f(t) := 1 - (1 + t)^{-1/2}$, subtracting $\omega_{\mathrm{ess}}^2 \langle w, \mathcal{K}_z^{-1} w \rangle = (z^2 + G)\int_{\mathbb{R}} (1 + \xi^2/z)^{-1/2}|\hat{w}(\xi)|^2\,d\xi$ yields the exact edge-subtracted energy functional on $H^2(\mathbb{R})$:
$$Q_{\alpha, p, G, z}[w] := q_{\alpha, p, G, z}[w] - \omega_{\mathrm{ess}}^2 \langle w, \mathcal{K}_z^{-1} w \rangle = \int_{\mathbb{R}} \Big(D|w''|^2 + 2z D|w'|^2 + \big((p - 1)z D'' + (D - 1)z^2\big)|w|^2\Big)\,dx + (z^2 + G)\int_{\mathbb{R}} f(\xi^2/z)|\hat{w}(\xi)|^2\,d\xi.$$

Our three main results analyze this nonlocal spectral problem cleanly.

```{=latex}
\begin{theorem}[Essential spectrum invariance, universal even trapping, and shallow-groove ray monotonicity]\label{thm.even}
Fix $\alpha \in (0, 1)$, $p \in [0, 2]$, $G \ge 0$, and $z = k^2 > 0$.
\begin{enumerate}[label=(\arabic*)]
\item Conjugating by $\mathcal{K}_z^{1/2}$ via $u = \mathcal{K}_z^{-1/2} w$ defines a self-adjoint operator $H_{\alpha, p, G, z} = \mathcal{K}_z^{1/2}(\mathcal{B}_{\alpha, p, z} + G)\mathcal{K}_z^{1/2}$ on $L^2(\mathbb{R})$ with form domain $H^{5/2}(\mathbb{R})$ whose essential spectrum satisfies $\sigma_{\mathrm{ess}}(H_{\alpha, p, G, z}) = [\omega_{\mathrm{ess}}^2(z, G), \infty)$, and the same equality holds separately on the even and odd closed parity subspaces $L^2_{\mathrm{even}}(\mathbb{R})$ and $L^2_{\mathrm{odd}}(\mathbb{R})$.
\item For every $\alpha \in (0, 1)$, $k > 0$, $G \ge 0$, and $p \in [0, 2]$, testing $w_\epsilon(x) = \mathrm{sech}(\epsilon x)$ yields $Q_{\alpha, p, G, z}[w_\epsilon] = -z^2 \int_{\mathbb{R}} (1 - D)\,dx + O(\epsilon) < 0$ as $\epsilon \downarrow 0$, establishing at least one even trapped flexural-gravity mode below $\omega_{\mathrm{ess}}^2(z, G)$.
\item Whenever the groove is shallow in the sense that $D_{\min} = (1 - \alpha)^3 \ge 3/8$ (equivalently $\alpha \le 1 - (3/8)^{1/3} \approx 0.2789$), the scaled functional $Q_{\alpha, p, G, z}[w]/z$ is strictly decreasing in $z \in (0, \infty)$ for every nonzero $w \in H^2(\mathbb{R})$. Consequently, in either parity sector, the trapping set $\{z > 0 : \inf \sigma(H_{\alpha, p, G, z}) < \omega_{\mathrm{ess}}^2(z, G)\}$ is either empty or an open ray $(z_*, \infty)$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-even
label: PROVED
certificate: results/python_verify.txt
-->

While even trapped modes exist for all wavenumbers $k > 0$, odd trapped modes ($w(0) = 0$) face a Dirichlet barrier at the lead centerline. Define the odd trapping threshold $z_1(\alpha, p, G) := \inf\{z > 0 : \inf \sigma(H_{\alpha, p, G, z}|_{\mathrm{odd}}) < \omega_{\mathrm{ess}}^2(z, G)\}$ and $k_1(\alpha, p, G) := \sqrt{z_1(\alpha, p, G)}$. When $D_{\min} \ge 3/8$, Theorem 1.1(3) guarantees that the odd trapping set is a single open ray $(z_1, \infty)$ (or empty); in the shallow-lead regime $\alpha \downarrow 0$, sandwiching the nonlocal symbol $f(t)$ between local polynomial symbols of degrees $2$ and $3$ proves $z_1(\alpha, p, G) > 0$ along with the exact two-term asymptotic law.

```{=latex}
\begin{theorem}[Nonlocal-to-local symbol sandwich and two-term odd-mode cutoff law]\label{thm.odd}
For all $t \ge 0$, the fluid inertia symbol satisfies
$$1 - \frac{t}{2} + \frac{3t^2}{8} - \frac{5t^3}{16} \le (1 + t)^{-1/2} \le 1 - \frac{t}{2} + \frac{3t^2}{8}.$$
Consequently, defining $A(x) := D(x) - 3/8$, $B(x) := z(2D(x) + 1/2)$, $C(x) := (D(x) - 1)z^2 + (p - 1)z D''(x)$, and the local fourth-order half-line quadratic form
$$Q_{\mathrm{lo}}[w] := \int_0^\infty \Big(A |w''|^2 + B |w'|^2 + C |w|^2\Big)\,dx,$$
every odd function satisfies $\frac{1}{2} Q_{\alpha, p, G, z}[w] \ge Q_{\mathrm{lo}}[w]$ for $w \in H^2_{\mathrm{odd}}(\mathbb{R})$, and $\frac{1}{2} Q_{\alpha, p, G, z}[w] \le Q_{\mathrm{lo}}[w] + \frac{5}{16z}\|w'''\|_{L^2(0,\infty)}^2 + \frac{G}{2z}\|w'\|_{L^2(0,\infty)}^2$ for $w \in H^3_{\mathrm{odd}}(\mathbb{R})$. Applying the half-line completion-of-squares factorization with $g(x) = T(x)\big(1 + \frac{28 - 18p}{25}\alpha S(x)\big)$ and smooth cutoffs on $g$ for the upper bound yields, uniformly for $p \in [0, 2]$ and bounded $G \in [0, G_{\max}]$,
$$k_1^2(\alpha, p, G) = \frac{5}{3\alpha} - \frac{11 + 24p}{15} + O(\alpha) \qquad (\alpha \downarrow 0).$$
\end{theorem}
```

<!-- statement
id: thm-odd
label: PROVED
certificate: results/python_verify.txt
-->

Notice that compared to the uncoupled dry Kirchhoff-Love limit obtained by dropping the fluid inertia correction $f(t) \equiv 0$ (which leaves $A = D$ and $B = 2zD$, while [PC07] treats dry plane-strain waveguides of variable thickness), the nonlocal Neumann-to-Dirichlet fluid inertia shifts $A$ to $D - 3/8$ and $B$ to $z(2D + 1/2)$ via the $t/2$ and $3t^2/8$ terms of $(1+t)^{-1/2}$, yielding the shallow-lead odd-mode cutoff slope $5/(3\alpha)$ with $O(1)$ intercept $-(11 + 24p)/15$.

Finally, at $\alpha = 1/100$, $p = 0$, and $G = 0$, the local sandwich and exact rational arithmetic lock down the odd-mode cutoff inside an explicit interval of relative width $0.06\%$ in $k$ ($0.12\%$ in $z = k^2$), using the factorization operators $H$ and $L g = y S\, P$, cleared residual $P_{\mathrm{spec}}(S) = P(1/100, 0, 829/5, S)$, and sixth-order upper energy $Q_{\mathrm{up}, 3}[g]$ defined in Section 3.

```{=latex}
\begin{theorem}[Certified shallow-lead rational bracket]\label{thm.bracket}
At $\alpha = 1/100$, $p = 0$, and $G = 0$:
\begin{enumerate}[label=(\arabic*)]
\item At $z_{\mathrm{lo}} = 829/5 = 165.8$, the cleared fifth-degree residual polynomial $P_{\mathrm{spec}}(S)$ of $L g / (T S)$ expands in the degree-5 Bernstein basis on $S \in [0, 1]$ with coefficients
$$\Big[\frac{1873}{2500},\; \frac{21287531}{31250000},\; \frac{3948029319}{6250000000},\; \frac{11404677651}{19531250000},\; \frac{40767904461}{78125000000},\; \frac{839795191}{1953125000}\Big],$$
attaining its minimum $b_5 = 839795191/1953125000 > 0$, while $A(S) \ge 595299/1000000 > 0$ and $H(S) \ge B(S) > 404 > 0$ on $[0, 1]$. Hence $Q_{\alpha, 0, 0, z_{\mathrm{lo}}}[w] > 0$ for every nonzero $w \in H^2_{\mathrm{odd}}(\mathbb{R})$.
\item At $z_{\mathrm{hi}} = 166$, the sixth-order local-plus-remainder energy functional evaluated on $g(x) = \tanh x\,(1 + \frac{28}{2500}\mathrm{sech}^2 x)$ integrates via $y = \tanh x \in [0, 1]$ to the exact negative rational value
$$Q_{\mathrm{up}, 3}[g](166) = -\frac{2733026518184861}{22819427490234375} < 0,$$
and smooth cutoff truncation $w_R = g \chi_R$ yields $Q_{\alpha, 0, 0, z_{\mathrm{hi}}}[w_R] < 0$ for large $R$.
\end{enumerate}
Together with Theorem~\ref{thm.even}(3), these bounds certify $\frac{829}{5} = 165.8 < k_1^2(1/100, 0, 0) < 166$.
\end{theorem}
```

<!-- statement
id: thm-bracket
label: PROVED
certificate: results/c99_cert_output.txt, results/python_verify.txt
-->

Figure 1 summarizes the numerical verification of Theorems 1.1 and 1.2 across groove depths $\alpha$, Poisson parameters $p \in \{0.0, 0.7, 1.3\}$, and squared longitudinal wavenumbers $z = k^2$.

![Universal even trapping and two-term odd-mode cutoff convergence. Panel (a) plots the normalized ground even frequency $\omega_0^2 / \omega_{\mathrm{ess}}^2$ versus $z = k^2$ at $p = 0.7, G = 1$ for four groove depths $\alpha \in \{0.10, 0.25, 0.50, 0.75\}$, remaining strictly below the essential spectrum threshold $1$ everywhere. Panel (b) plots the subleading odd-mode shift $k_1^2(\alpha, p, 0) - 5/(3\alpha)$ versus $\alpha \in (0, 0.10\rbrack$ for $p = 0.0$ (blue circles), $p = 0.7$ (teal squares), and $p = 1.3$ (red triangles), converging linearly to the exact intercepts $-(11 + 24p)/15$ (stars), together with the certified scalar bracket $\lbrack 165.8, 166\rbrack$ at $\alpha = 0.01$ (amber bar).](figures/fig1_even_dispersion_and_cutoff.pdf)

<!-- audio-description
Two-panel figure. Panel (a) shows four monotone decreasing curves of omega_0^2/omega_ess^2 versus z from 1 to 32 at p = 0.7, G = 1 for alpha = 0.10 (blue circles, descending from 0.99 to 0.83), alpha = 0.25 (teal squares, 0.94 to 0.54), alpha = 0.50 (red triangles, 0.85 to 0.21), and alpha = 0.75 (purple diamonds, 0.76 to 0.05), all strictly below the dashed horizontal threshold at 1.0. Panel (b) shows k_1^2 - 5/(3 alpha) versus alpha from 0 to 0.10 for three values of p: p = 0.0 (blue, approaching star at -0.733), p = 0.7 (teal, approaching star at -1.853), and p = 1.3 (red, approaching star at -2.813), with an amber vertical bracket at alpha = 0.01 on the blue p = 0.0 curve spanning [165.8 - 500/3, 166 - 500/3].
-->

In Figure 1(a), deeper grooves systematically depress the normalized ground frequency across all squared longitudinal wavenumbers, whereas Figure 1(b) demonstrates that increasing $p = 1 - \nu$ shifts the subleading intercept downward monotonically at slope $-24/15$.

# Spectral formulation, essential spectrum invariance, and universal even trapping {#sec.even}

In this section we establish the self-adjoint formulation on $H^{5/2}(\mathbb{R})$ and prove all three parts of Theorem 1.1.

```{=latex}
\begin{lemma}[Self-adjointness and $\mathcal{K}_z^{1/2}$-conjugated resolvent compactness]\label{lem.ess}
Fix $\alpha \in (0, 1)$, $p \in [0, 2]$, $G \ge 0$, and $z > 0$. On $H^{5/2}(\mathbb{R})$, the quadratic form $\tilde{q}_{\alpha, p, G, z}[u] := q_{\alpha, p, G, z}[\mathcal{K}_z^{1/2} u]$ is closed, symmetric, and bounded below, defining a self-adjoint operator $H_{\alpha, p, G, z}$ on $L^2(\mathbb{R})$. For sufficiently large $\mu > 0$, $(H_{\alpha, p, G, z} + \mu)^{-1} - (H_{0, p, G, z} + \mu)^{-1}$ is compact on $L^2(\mathbb{R})$ and on both $L^2_{\mathrm{even}}(\mathbb{R})$ and $L^2_{\mathrm{odd}}(\mathbb{R})$.
\end{lemma}
```

<!-- statement
id: lem-ess
label: PROVED
-->

```{=latex}
\begin{proof}[Proof of Lemma~\ref{lem.ess}]
Since $\mathcal{K}_z^{1/2} = (-\partial_x^2 + z)^{1/4}$ is a bounded invertible isomorphism $H^{s + 1/2}(\mathbb{R}) \to H^s(\mathbb{R})$ for every $s \in \mathbb{R}$ and fixed $z > 0$ (unitary between the $z$-weighted inner products $\langle \mathcal{K}_z^{s+1/2} \cdot, \mathcal{K}_z^{s+1/2} \cdot \rangle$ and $\langle \mathcal{K}_z^s \cdot, \mathcal{K}_z^s \cdot \rangle$), $w = \mathcal{K}_z^{1/2} u$ ranges over $H^2(\mathbb{R})$ with $\|w\|_{H^2} \asymp \|u\|_{H^{5/2}}$ as $u$ ranges over $H^{5/2}(\mathbb{R})$. Because $D(x) \ge D_{\min} = (1 - \alpha)^3 > 0$, Cauchy-Schwarz on $2z|w''||w| \le |w''|^2 + z^2|w|^2$ shows that the un-integrated bending density without $D$ is nonnegative pointwise for every $p \in [0, 2]$ ($|\nu| \le 1$). In the integrated form, since $\|w''\|_2^2 + 2z\|w'\|_2^2 + z^2\|w\|_2^2 = \int_{\mathbb{R}} (\xi^2 + z)^2 |\hat{w}(\xi)|^2\,d\xi = \int_{\mathbb{R}} (\xi^2 + z)^{5/2} |\hat{u}(\xi)|^2\,d\xi$ and $\|w\|_{L^2}^2 = \int_{\mathbb{R}} (\xi^2 + z)^{1/2}|\hat{u}(\xi)|^2\,d\xi$, Young's inequality $(\xi^2 + z)^{1/2} \le \varepsilon(\xi^2 + z)^{5/2} + C_\varepsilon$ with $\varepsilon = D_{\min}/(2|p-1|z\|D''\|_\infty + 1)$ yields a constant $\mu > 0$ such that
\[\tilde{q}_{\alpha, p, G, z}[u] + \mu \|u\|_{L^2}^2 \ge \frac{1}{2} D_{\min}\int_{\mathbb{R}} (\xi^2 + z)^{5/2} |\hat{u}(\xi)|^2\,d\xi,\]
establishing Gårding coercivity, closedness, and semiboundedness of $\tilde{q}_{\alpha, p, G, z}$ on $H^{5/2}(\mathbb{R})$ for all $p \in [0, 2]$.

For the essential spectrum, write $H_\alpha := H_{\alpha, p, G, z}$ and $H_0 := H_{0, p, G, z}$, and choose $\mu > 0$ so that $H_\alpha + \mu \ge I$ and $H_0 + \mu \ge I$ in the sense of forms on $H^{5/2}(\mathbb{R})$. For any $v, \psi \in L^2(\mathbb{R})$, set $u_1 := (H_\alpha + \mu)^{-1} v \in H^{5/2}(\mathbb{R})$ and $u_2 := (H_0 + \mu)^{-1} \psi \in H^{5/2}(\mathbb{R})$. Since $H_0$ is the constant-coefficient elliptic pseudodifferential operator with symbol $((\xi^2 + z)^2 + G)(\xi^2 + z)^{1/2} \asymp (1 + |\xi|)^5$, the resolvent $(H_0 + \mu)^{-1}$ maps $L^2(\mathbb{R})$ boundedly into $H^5(\mathbb{R})$, so $w_2 := \mathcal{K}_z^{1/2} u_2 \in H^{9/2}(\mathbb{R})$ with $\|w_2\|_{H^{9/2}} \le C \|\psi\|_{L^2}$, whereas $w_1 := \mathcal{K}_z^{1/2} u_1 \in H^2(\mathbb{R})$ satisfies $\|w_1\|_{H^2} \le C \|v\|_{L^2}$. By the resolvent identity in form sense,
\[\begin{aligned}
\big\langle v,\; \big((H_\alpha + \mu)^{-1} - (H_0 + \mu)^{-1}\big)\psi \big\rangle &= -\int_{\mathbb{R}} \Big((D - 1) w_1'' \overline{w_2''} + 2z(D - 1) w_1' \overline{w_2'} \\
&\qquad\qquad + \big((D - 1)z^2 + (p - 1)z D''\big) w_1 \overline{w_2}\Big)\,dx.
\end{aligned}\]
Since $(D - 1)$ and $D''$ belong to the Schwartz space $\mathcal{S}(\mathbb{R})$, multiplication by $D - 1$ or $D''$ maps $H^{5/2}(\mathbb{R}) \to L^2(\mathbb{R})$ compactly: on $[-R, R]$ the embedding $H^{5/2}(-R, R) \hookrightarrow L^2(-R, R)$ is compact by the Rellich-Kondrachov theorem, and the tail norm on $\{|x| \ge R\}$ decays as $\sup_{|x| \ge R}(|D(x) - 1| + |D''(x)|) = O(e^{-2R}) \to 0$. Since $w_2'', w_2', w_2 \in H^{5/2}(\mathbb{R})$ depend boundedly on $\psi \in L^2(\mathbb{R})$ while $v \mapsto (w_1'', w_1', w_1) \in L^2(\mathbb{R})^3$ is bounded, $(H_\alpha + \mu)^{-1} - (H_0 + \mu)^{-1}$ is a finite sum of compositions of bounded and compact operators, hence compact on $L^2(\mathbb{R})$. Reflection $x \mapsto -x$ commutes with $\mathcal{K}_z^{1/2}$, $D$, and $D''$, so the difference restricts compactly to $L^2_{\mathrm{even}}(\mathbb{R})$ and $L^2_{\mathrm{odd}}(\mathbb{R})$.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.even}]
\textbf{(1)} By Lemma~\ref{lem.ess} and Weyl's essential spectrum theorem, $\sigma_{\mathrm{ess}}(H_{\alpha, p, G, z}) = \sigma_{\mathrm{ess}}(H_{0, p, G, z}) = [\omega_{\mathrm{ess}}^2(z, G), \infty)$, because the Fourier multiplier $\omega_{\mathrm{flat}}^2(\xi) = ((\xi^2 + z)^2 + G)(\xi^2 + z)^{1/2}$ maps $\mathbb{R}$ onto $[(z^2 + G)\sqrt{z}, \infty)$ and parity reflection maps $\xi \mapsto -\xi$ leaving $\omega_{\mathrm{flat}}^2(\xi)$ invariant.

\textbf{(2)} Fix $\alpha \in (0, 1)$, $p \in [0, 2]$, $G \ge 0$, and $z > 0$, and test $w_\epsilon(x) = \mathrm{sech}(\epsilon x) \in H^2_{\mathrm{even}}(\mathbb{R})$ as $\epsilon \downarrow 0$. Scaling $u = \epsilon x$ gives $\|w_\epsilon'\|_{L^2}^2 = \epsilon \int_{\mathbb{R}} \mathrm{sech}^2 u \tanh^2 u\,du = O(\epsilon)$ and $\|w_\epsilon''\|_{L^2}^2 = O(\epsilon^3)$. For the curvature term, $D'(x) \to 0$ rapidly at $\pm\infty$ implies $\int_{\mathbb{R}} D''(x)\,dx = 0$, and since $0 \le 1 - \mathrm{sech}^2(\epsilon x) \le \epsilon^2 x^2$,
\[\left|\int_{\mathbb{R}} D''(x) |w_\epsilon(x)|^2\,dx\right| = \left|\int_{\mathbb{R}} D''(x)\big(\mathrm{sech}^2(\epsilon x) - 1\big)\,dx\right| \le \epsilon^2 \int_{\mathbb{R}} x^2 |D''(x)|\,dx = O(\epsilon^2).\]
For the nonlocal fluid term, note that $f(t) = 1 - (1 + t)^{-1/2} \le t/2$ for all $t \ge 0$ (verified directly because $(1 + t)(1 - t/2)^2 = 1 - \frac{t^2}{4}(3 - t) \le 1$ for $0 \le t \le 2$ and $1 - t/2 \le 0 < (1 + t)^{-1/2}$ for $t \ge 2$). By Plancherel's identity,
\[(z^2 + G)\int_{\mathbb{R}} f(\xi^2/z)|\hat{w}_\epsilon(\xi)|^2\,d\xi \le \frac{z^2 + G}{2z} \|w_\epsilon'\|_{L^2}^2 = O(\epsilon).\]
Finally, since $h(x) = 1 - \alpha S(x) \in (0, 1)$, we have $1 - D(x) = (1 - h)(1 + h + h^2) > 0$ everywhere (formalized in Lean 4 as summarized in Section 6), and dominated convergence gives
\[\int_{\mathbb{R}} (D(x) - 1) z^2 \mathrm{sech}^2(\epsilon x)\,dx \longrightarrow -z^2 \int_{\mathbb{R}} (1 - D(x))\,dx < 0 \qquad (\epsilon \downarrow 0).\]
Hence $Q_{\alpha, p, G, z}[w_\epsilon] < 0$ for sufficiently small $\epsilon > 0$, so $\inf \sigma(H_{\alpha, p, G, z}|_{\mathrm{even}}) < \omega_{\mathrm{ess}}^2(z, G)$, guaranteeing at least one even discrete trapped eigenvalue below the essential spectrum.

\textbf{(3)} Fix any nonzero $w \in H^2(\mathbb{R})$ and consider $Q_{\alpha, p, G, z}[w]/z$:
\[\begin{aligned}
\frac{Q_{\alpha, p, G, z}[w]}{z} &= \frac{1}{z}\int_{\mathbb{R}} D|w''|^2\,dx + 2\int_{\mathbb{R}} D|w'|^2\,dx + (p-1)\int_{\mathbb{R}} D''|w|^2\,dx \\
&\quad - z\int_{\mathbb{R}} (1 - D)|w|^2\,dx + \int_{\mathbb{R}} \Big(z + \frac{G}{z}\Big) f(\xi^2/z)|\hat{w}(\xi)|^2\,d\xi.
\end{aligned}\]
Since $0 \le f(t) \le \min(1, t/2)$ and $0 \le t f'(t) = \frac{t}{2(1 + t)^{3/2}} \le \min(1/2, t/2)$, differentiation under the integral sign is justified for all $z > 0$ and gives
\[\frac{d}{dz}\left[\Big(z + \frac{G}{z}\Big)f\Big(\frac{\xi^2}{z}\Big)\right] = \big(f(t) - t f'(t)\big) - \frac{G}{z^2}\big(f(t) + t f'(t)\big), \qquad t = \frac{\xi^2}{z} \ge 0.\]
Here $G(f(t) + t f'(t))/z^2 \ge 0$, while substituting $x = \sqrt{1 + t} - 1 \ge 0$ (so $t = x(x + 2)$ and $(1 + t)^{-1/2} = (1 + x)^{-1}$) gives the exact cleared algebraic margin
\[(1 + x)^3 \Big(\frac{3t^2}{8} - \big(f(t) - t f'(t)\big)\Big) = \frac{x^3}{8}(3x^4 + 21x^3 + 57x^2 + 75x + 40) \ge 0,\]
verified formally in Lean 4. Hence $f(t) - t f'(t) \le \frac{3}{8} t^2 = \frac{3\xi^4}{8 z^2}$, and Plancherel's identity $\int_{\mathbb{R}} \xi^4 |\hat{w}(\xi)|^2\,d\xi = \|w''\|_{L^2}^2$ gives
\[\frac{d}{dz}\left(\frac{Q_{\alpha, p, G, z}[w]}{z}\right) \le -\frac{1}{z^2}\int_{\mathbb{R}} \Big(D(x) - \frac{3}{8}\Big)|w''|^2\,dx - \int_{\mathbb{R}} (1 - D(x))|w|^2\,dx < 0\]
whenever $D_{\min} = (1 - \alpha)^3 \ge 3/8$ and $w \neq 0$. Thus $Q_{\alpha, p, G, z_0}[w] < 0$ implies $Q_{\alpha, p, G, z}[w] < 0$ for all $z > z_0$, proving that the set of $z > 0$ admitting a subedge trapped mode in either parity sector is an open ray $(z_*, \infty)$ (or empty).
\end{proof}
```

# Symbol sandwich, half-line factorization, and odd-mode cutoff law {#sec.odd}

We now prove Theorem 1.2 via the local polynomial sandwich, ground-state completion of squares on $(0, \infty)$, and smooth cutoff evaluation.

```{=latex}
\begin{lemma}[Local polynomial symbol sandwich]\label{lem.sandwich}
For all $t \ge 0$,
$$1 - \frac{t}{2} + \frac{3t^2}{8} - \frac{5t^3}{16} \le (1 + t)^{-1/2} \le 1 - \frac{t}{2} + \frac{3t^2}{8}.$$
Consequently, on the odd subspace $H^2_{\mathrm{odd}}(\mathbb{R})$ (where $\frac{1}{2} Q_{\alpha, p, G, z}[w]$ equals the half-line integral over $(0, \infty)$), setting $A = D - 3/8$, $B = z(2D + 1/2)$, $C = (D - 1)z^2 + (p - 1)z D''$, and $Q_{\mathrm{lo}}[w] = \int_0^\infty (A|w''|^2 + B|w'|^2 + C|w|^2)\,dx$:
\begin{enumerate}[label=(\arabic*)]
\item For all $w \in H^2_{\mathrm{odd}}(\mathbb{R})$, $\frac{1}{2} Q_{\alpha, p, G, z}[w] \ge Q_{\mathrm{lo}}[w]$.
\item For all $w \in H^3_{\mathrm{odd}}(\mathbb{R})$, $\frac{1}{2} Q_{\alpha, p, G, z}[w] \le Q_{\mathrm{lo}}[w] + \frac{5}{16z}\|w'''\|_{L^2(0,\infty)}^2 + \frac{G}{2z}\|w'\|_{L^2(0,\infty)}^2$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-sandwich
label: PROVED
certificate: results/python_verify.txt
-->

```{=latex}
\begin{proof}[Proof of Lemma~\ref{lem.sandwich}]
With $x = \sqrt{1 + t} - 1 \ge 0$ ($t = x(x+2)$), direct polynomial expansion gives
\[(1 + x)\Big(1 - \frac{t}{2} + \frac{3t^2}{8}\Big) - 1 = \frac{x^3}{8}(3x^2 + 15x + 20) \ge 0,\]
\[1 - (1 + x)\Big(1 - \frac{t}{2} + \frac{3t^2}{8} - \frac{5t^3}{16}\Big) = \frac{x^4}{16}(5x^3 + 35x^2 + 84x + 70) \ge 0,\]
formalized in Lean 4. Equivalently, for $f(t) = 1 - (1 + t)^{-1/2}$,
\[\frac{t}{2} - \frac{3t^2}{8} \le f(t) \le \frac{t}{2} - \frac{3t^2}{8} + \frac{5t^3}{16} \qquad (\forall t \ge 0).\]
Substituting $t = \xi^2/z$ into the nonlocal term $(z^2 + G)\int_{\mathbb{R}} f(\xi^2/z)|\hat{w}(\xi)|^2\,d\xi$ and separating $z^2 f$ from $G f$ establishes both bounds. For the lower bound, dropping $G f \ge 0$ and applying $z^2 f(\xi^2/z) \ge \frac{z}{2}\xi^2 - \frac{3}{8}\xi^4$ yields on $(0, \infty)$ (by Plancherel and odd symmetry) $\frac{z}{2}\|w'\|_{L^2(0,\infty)}^2 - \frac{3}{8}\|w''\|_{L^2(0,\infty)}^2$, shifting $D \mapsto A = D - 3/8$ and $2zD \mapsto B = z(2D + 1/2)$ inside $Q_{\mathrm{lo}}[w]$. For the upper bound on $w \in H^3_{\mathrm{odd}}(\mathbb{R})$, applying $z^2 f(\xi^2/z) \le \frac{z}{2}\xi^2 - \frac{3}{8}\xi^4 + \frac{5}{16z}\xi^6$ and $G f(\xi^2/z) \le \frac{G}{2z}\xi^2$ produces the additional terms $\frac{5}{16z}\|w'''\|_{L^2(0,\infty)}^2 + \frac{G}{2z}\|w'\|_{L^2(0,\infty)}^2$ on $(0, \infty)$.
\end{proof}
```

Next we state the half-line completion-of-squares identity that converts $Q_{\mathrm{lo}}[w]$ into a sum of squares plus a Sturm-Liouville-type zero-order potential $L g / g$.

```{=latex}
\begin{lemma}[Half-line completion-of-squares factorization]\label{lem.factor}
Let $g \in C^\infty([0, \infty))$ satisfy $g(0) = 0$, $g''(0) = 0$, $g'(0) > 0$, $g(x) > 0$ on $(0, \infty)$, and $g'(x) = O(e^{-2x})$, $g''(x) = O(e^{-2x})$ as $x \to \infty$. Define $r := g''/g$, $H := B - 2Ar$, and $L g := (A g'')'' - (B g')' + C g$. Then for every $w \in C_c^\infty([0, \infty))$ with $w(0) = 0$, writing $u := w/g \in C_c^\infty([0, \infty))$,
$$Q_{\mathrm{lo}}[w] = \int_0^\infty \Big(A |w'' - r w|^2 + H g^2 |u'|^2 + \frac{L g}{g}|w|^2\Big)\,dx.$$
\end{lemma}
```

<!-- statement
id: lem-factor
label: PROVED
-->

```{=latex}
\begin{proof}[Proof of Lemma~\ref{lem.factor}]
Expanding $A|w'' - r w|^2 = A|w''|^2 - 2Ar\,\mathrm{Re}(w'' \overline{w}) + Ar^2 |w|^2$ and integrating the mixed term by parts twice on $[0, \infty)$,
\[\begin{aligned}
\int_0^\infty A|w'' - r w|^2\,dx &= \Big[-2Ar\,\mathrm{Re}(w'\overline{w}) + (Ar)'|w|^2\Big]_0^\infty \\
&\quad + \int_0^\infty \Big(A|w''|^2 + 2Ar|w'|^2 + \big(Ar^2 - (Ar)''\big)|w|^2\Big)\,dx.
\end{aligned}\]
Because $g(0) = g''(0) = 0$ and $g'(0) > 0$, Taylor expansion gives $g(x) = g'(0)x + O(x^3)$ and $g''(x) = g'''(0)x + O(x^2)$ as $x \downarrow 0$, so $r = g''/g$ extends smoothly to $[0, \infty)$ with finite value $r(0) = g'''(0)/g'(0)$ (for instance, $r(0) = -2$ when $g(x) = \tanh x$). Since $w(0) = 0$ and $w$ is compactly supported on $[0, \infty)$, the integrated boundary terms $[-2Ar\,\mathrm{Re}(w'\overline{w}) + (Ar)'|w|^2]_0^\infty$ vanish identically, leaving
\[\int_0^\infty A|w'' - r w|^2\,dx = \int_0^\infty \Big(A|w''|^2 + 2Ar|w'|^2 + \big(Ar^2 - (Ar)''\big)|w|^2\Big)\,dx.\]
Writing $B|w'|^2 = H|w'|^2 + 2Ar|w'|^2$ and substituting $w = g u$ into $H|w'|^2$:
\[H|w'|^2 = H g^2 |u'|^2 + \Big(H \frac{g'}{g}|w|^2\Big)' - \frac{(H g')'}{g}|w|^2.\]
Because $w \in C_c^\infty([0, \infty))$ with $w(0) = 0$, we have $|w(x)|^2 = O(x^2)$ while $g'(x)/g(x) = O(1/x)$ as $x \downarrow 0$, so the boundary term $[H (g'/g)|w|^2]_0^\infty$ vanishes identically. Combining the $|w|^2$ coefficients via $r g = g''$ gives
\[C + (Ar)'' - Ar^2 - \frac{(H g')'}{g} = C + \frac{(Ar g)'' - (B g')'}{g} = \frac{L g}{g},\]
yielding the asserted identity.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.odd}]
Choose $g(x) = T(x)(1 + d\alpha S(x))$ with $d = (28 - 18p)/25$. Under the change of variable $y = T(x) \in (0, 1)$, $S = 1 - y^2$, $d/dx = (1 - y^2)d/dy$, every even polynomial in $y$ becomes a polynomial in $S$, and $g(x) = y(1 + d\alpha S)$ gives
\[\begin{aligned}
g'(x) &= S\big(1 + d\alpha(3S - 2)\big), \qquad g''(x) = y S\big(-2 + d\alpha(4 - 12S)\big), \\
r(x) &= \frac{g''}{g} = \frac{S\big(-2 + d\alpha(4 - 12S)\big)}{1 + d\alpha S}.
\end{aligned}\]
Similarly $L g = y S\, P(\alpha, p, z, S)$, where $P(\alpha, p, z, S)$ is a polynomial of degree at most $5$ in $S$ (the $S^5$ term $\frac{28512p - 44352}{25}\alpha^4$ vanishes at $p = 14/9$), degree $4$ in $\alpha$, and degree $2$ in $z$ (verified in Lean 4). Substituting the ansatz
\[z = \frac{5}{3\alpha} + b + h_s \alpha, \qquad b := -\frac{11 + 24p}{15},\]
the cleared polynomial $\alpha^2 P(\alpha, p, z, S)$ vanishes identically at orders $\alpha^0, \alpha^1, \alpha^2$ and satisfies
\[\alpha^2 P(\alpha, p, z, S) = \alpha^3 \big(F(p, S) - 5 h_s + \alpha R(\alpha, p, S, h_s)\big),\]
where $F(p, S) = -\frac{108}{5}S^2 p^2 - \frac{416}{5}S^2 p + \frac{151}{45}S^2 + \frac{216}{25}S p^2 + \frac{2658}{25}S p - \frac{824}{25}S - 12p + 9$ and $R(\alpha, p, S, h_s)$ is an explicit polynomial witness verified in Lean 4 whose coefficients are uniformly bounded on any compact $(p, S, \alpha, h_s)$ rectangle. Writing $p = 2u$ ($u \in [0, 1]$) in the degree-2 Bernstein basis $(1 - u)^2 F_0(S) + 2u(1 - u) F_1(S) + u^2 F_2(S)$ gives $F_0(S) = 9 - \frac{824}{25}S + \frac{151}{45}S^2$, $F_1(S) = -3 + \frac{1834}{25}S - \frac{3593}{45}S^2$, and $F_2(S) = -15 + \frac{5356}{25}S - \frac{2245}{9}S^2$; exact endpoint and vertex evaluation on $S \in [0, 1]$ certifies the exact maximum $\max_{p \in [0,2], S \in [0,1]} |F(p, S)| = \frac{11296}{225} < 50.21$ (attained in magnitude at $p = 2, S = 1$, where $F(2, 1) = -11296/225$). Because all polynomial identities proved over $\mathbb{Q}$ in Lean 4 hold identically as polynomial ring elements in $\mathbb{Q}[\alpha, p, z, S, h_s]$ and hence over $\mathbb{R}$ by ring homomorphism $\mathbb{Q} \hookrightarrow \mathbb{R}$, the factorization $L g = y S\, P$ and remainder expansion hold for all real $(p, S) \in [0, 2] \times [0, 1]$ and $\alpha > 0$.

\medskip\noindent\textbf{Lower bound.} Take $h_s = -M$ with $M > \frac{1}{5}(\sup_{p \in [0,2], S \in [0,1]} |F(p, S)| + 1)$ (for example $M = 11$). For all sufficiently small $\alpha > 0$ uniformly in $p \in [0, 2]$ and $G \ge 0$, we have: (i) $A(S) = (1 - \alpha S)^3 - 3/8 \ge 1/2 > 0$; (ii) $1 + d\alpha S \ge 1/2 > 0$ and $-2 + d\alpha(4 - 12S) \le -1 < 0$, so $r \le 0$ and $H = B - 2Ar \ge B > 0$; and (iii) $P(\alpha, p, z, S) = \alpha(F(p, S) + 5M + O_M(\alpha)) \ge \alpha/2 > 0$ on $S \in [0, 1]$, so $Lg/g \ge 0$. By Lemma~\ref{lem.factor} and density of $\{w \in C_c^\infty([0, \infty)) : w(0) = 0\}$ in $H^2_{\mathrm{odd}}(\mathbb{R})$ (via smooth odd mollification and cutoff), Lemma~\ref{lem.sandwich}(1) gives $\frac{1}{2}Q_{\alpha, p, G, z}[w] \ge Q_{\mathrm{lo}}[w] \ge 0$ for all $w \in H^2_{\mathrm{odd}}(\mathbb{R})$. Hence no odd trapped mode exists at $z = \frac{5}{3\alpha} + b - M\alpha$, and Theorem~\ref{thm.even}(3) implies $k_1^2(\alpha, p, G) \ge \frac{5}{3\alpha} - \frac{11 + 24p}{15} - M\alpha$.

\medskip\noindent\textbf{Upper bound.} Fix $G_{\max} \ge 0$ and take $h_s = +M$ with $M > 0$ to be chosen. Because $g(x) \to 1$ as $x \to \infty$ ($g \notin L^2(0, \infty)$), choose a smooth cutoff $\chi \in C_c^\infty([0, \infty))$ with $\chi \equiv 1$ on $[0, 1]$ and $\chi \equiv 0$ on $[2, \infty)$, and define $w_R \in H^3_{\mathrm{odd}}(\mathbb{R})$ by setting $w_R(x) := g(x)\chi(x/R)$ on $[0, \infty)$ and extending oddly to $\mathbb{R}$ via $w_R(-x) = -w_R(x)$. On $[R, 2R]$, $g(x) = O(1)$ while $g', g'', g''' = O(e^{-2x})$ and $\frac{d^j}{dx^j}[\chi(x/R)] = O(R^{-j})$ ($j \ge 1$), so $\|w_R'\|_{L^2(R,\infty)}^2 = O(R^{-1})$, $\|w_R''\|_{L^2(R,\infty)}^2 = O(R^{-3})$, $\|w_R'''\|_{L^2(R,\infty)}^2 = O(R^{-5})$, and $\int_R^\infty |C(x)| |w_R|^2\,dx = O(z^2 e^{-2R})$. Thus as $R \to \infty$ at fixed $\alpha, p, G, z$,
\[\begin{aligned}
Q_{\mathrm{lo}}[w_R] + \frac{5}{16z}\|w_R'''\|_{L^2}^2 + \frac{G}{2z}\|w_R'\|_{L^2}^2
&\longrightarrow Q_{\mathrm{lo}}[g] + \frac{5}{16z}\|g'''\|_{L^2(0,\infty)}^2 + \frac{G}{2z}\|g'\|_{L^2(0,\infty)}^2 \\
&\quad =: Q_{\mathrm{up}, 3}[g](z).
\end{aligned}\]
Integrating $\int_0^R (A(g'')^2 + B(g')^2 + C g^2)\,dx$ by parts using $g(0) = g''(0) = 0$ and exponential decay of $g', g'', (Ag'')'$ as $R \to \infty$ gives $Q_{\mathrm{lo}}[g] = \int_0^\infty g\,Lg\,dx = \int_0^1 y^2 (1 + d\alpha S) P(\alpha, p, z, S)\,dy$. Substituting $z = \frac{5}{3\alpha} + b + M\alpha$,
\[Q_{\mathrm{lo}}[g] = \alpha\Big(\int_0^1 y^2 F(p, S)\,dy - \frac{5}{3} M\Big) + O_M(\alpha^2),\]
while $\frac{5}{16z}\|g'''\|_{L^2}^2 = O(\alpha)$ and $\frac{G}{2z}\|g'\|_{L^2}^2 = O(G_{\max}\alpha)$ uniformly for $p \in [0, 2]$ and $G \in [0, G_{\max}]$ because $z \asymp \frac{5}{3\alpha}$ and $\|g'\|_{L^2}, \|g'''\|_{L^2}$ remain uniformly bounded. Choosing $M$ sufficiently large (depending only on $G_{\max}$) makes the $\alpha^1$ coefficient of $Q_{\mathrm{up}, 3}[g]$ strictly negative uniformly on $[0, 2] \times [0, G_{\max}]$. Then for every sufficiently small $\alpha > 0$, choosing $R$ large enough ensures $\frac{1}{2}Q_{\alpha, p, G, z}[w_R] \le Q_{\mathrm{up}, 3}[w_R] < 0$, which by Lemma~\ref{lem.sandwich}(2) and Theorem~\ref{thm.even}(3) yields $k_1^2(\alpha, p, G) \le \frac{5}{3\alpha} - \frac{11 + 24p}{15} + M\alpha$.
\end{proof}
```

Table 1 reports pure-NumPy odd-mode cutoffs confirming the $O(\alpha)$ convergence to $-\frac{11 + 24p}{15}$ across $p \in \{0.0, 0.7, 1.3\}$ and bounded gravity perturbations $G \in \{0, 1, 5\}$.

| $p$ | $\alpha$ | $G$ | $k_1^2(\alpha, p, G)$ | $k_1^2 - 5/(3\alpha)$ | $-(11 + 24p)/15$ | Residual |
|---:|---:|---:|---:|---:|---:|---:|
| $0.0$ | $0.10$ | $0.0$ | $15.884046$ | $-0.782621$ | $-0.733333$ | $-0.049287$ |
| $0.0$ | $0.05$ | $0.0$ | $32.574980$ | $-0.758354$ | $-0.733333$ | $-0.025020$ |
| $0.0$ | $0.02$ | $0.0$ | $82.589864$ | $-0.743469$ | $-0.733333$ | $-0.010136$ |
| $0.0$ | $0.01$ | $0.0$ | $165.928241$ | $-0.738426$ | $-0.733333$ | $-0.005093$ |
| $0.7$ | $0.10$ | $0.0$ | $14.909116$ | $-1.757550$ | $-1.853333$ | $+0.095783$ |
| $0.7$ | $0.05$ | $0.0$ | $31.527871$ | $-1.805462$ | $-1.853333$ | $+0.047871$ |
| $0.7$ | $0.02$ | $0.0$ | $81.499119$ | $-1.834215$ | $-1.853333$ | $+0.019119$ |
| $0.7$ | $0.01$ | $0.0$ | $164.822885$ | $-1.843781$ | $-1.853333$ | $+0.009552$ |
| $1.3$ | $0.10$ | $0.0$ | $14.050985$ | $-2.615682$ | $-2.813333$ | $+0.197652$ |
| $1.3$ | $0.05$ | $0.0$ | $30.618955$ | $-2.714379$ | $-2.813333$ | $+0.098955$ |
| $1.3$ | $0.02$ | $0.0$ | $80.559598$ | $-2.773736$ | $-2.813333$ | $+0.039598$ |
| $1.3$ | $0.01$ | $0.0$ | $163.873134$ | $-2.793533$ | $-2.813333$ | $+0.019801$ |
| $0.0$ | $0.01$ | $1.0$ | $165.929450$ | $-0.737216$ | $-0.733333$ | $-0.003883$ |
| $0.0$ | $0.01$ | $5.0$ | $165.934289$ | $-0.732378$ | $-0.733333$ | $+0.000955$ |

: Odd-mode cutoff $k_1^2(\alpha, p, G)$ from pure-NumPy Galerkin discretization ($L = 100$, $M = 360$, 36 bisection steps; grid-domain refinement to $(L, M) = (120, 440)$ changes $k_1^2$ by less than $5 \times 10^{-9}$ across the endpoint parameters), confirming $O(\alpha)$ convergence to $-(11 + 24p)/15$ and $O(\alpha)$ gravity shift.

Across every value of $p \in \{0.0, 0.7, 1.3\}$, halving $\alpha$ approximately halves the residual, while increasing $G$ from $0$ to $5$ at $\alpha = 0.01, p = 0$ induces only an $O(\alpha)$ upward shift of $+0.006048$ in $k_1^2$.

# Certified shallow-lead rational bracket at $\alpha = 1/100$ {#sec.bracket}

We now prove Theorem 1.3 and cross-check every rational bound in Lean 4, zero-`libm` C99 interval arithmetic, and 50-digit `mpmath`.

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.bracket}]
Set $\alpha = 1/100$, $p = 0$, and $G = 0$, so $d = 28/25$, $d\alpha = 7/625$, and $D_{\min} = (99/100)^3 = 970299/1000000 \ge 3/8$.

\textbf{(1) Certified lower bound ($z_{\mathrm{lo}} = 829/5 = 165.8$).} On $S \in [0, 1]$, we have $A(S) \ge (99/100)^3 - 3/8 = 595299/1000000 > 0$, $B(S) \ge \frac{829}{5}\big(2(99/100)^3 + \frac{1}{2}\big) = \frac{1011627871}{2500000} > 404$, and $r(S) = S\big(-2 + \frac{7}{625}(4 - 12S)\big)/(1 + \frac{7}{625}S) \le 0$ (verified in Lean 4), so $H = B - 2Ar \ge B > 404$. Expanding the degree-5 polynomial $P_{\mathrm{spec}}(S) := P(1/100, 0, 829/5, S)$ in the Bernstein basis $\binom{5}{k} S^k (1 - S)^{5 - k}$ ($0 \le k \le 5$) gives
\[P_{\mathrm{spec}}(S) = \sum_{k=0}^5 \binom{5}{k} b_k S^k (1 - S)^{5 - k},\]
with exact rational Bernstein coefficients
\[\begin{aligned} b_0 &= \frac{1873}{2500}, & b_1 &= \frac{21287531}{31250000}, & b_2 &= \frac{3948029319}{6250000000}, \\ b_3 &= \frac{11404677651}{19531250000}, & b_4 &= \frac{40767904461}{78125000000}, & b_5 &= \frac{839795191}{1953125000}. \end{aligned}\]
Since $\sum_{k=0}^5 \binom{5}{k} S^k (1 - S)^{5-k} = 1$ and every basis polynomial is nonnegative on $[0, 1]$, we obtain $P_{\mathrm{spec}}(S) \ge b_5 = \frac{839795191}{1953125000} > 0$ for all $S \in [0, 1]$ (verified in Lean 4). By Lemma~\ref{lem.sandwich}(1) and Lemma~\ref{lem.factor}, $Q_{\alpha, 0, 0, z_{\mathrm{lo}}}[w] \ge 2 Q_{\mathrm{lo}}[w] > 0$ for all nonzero $w \in H^2_{\mathrm{odd}}(\mathbb{R})$, ruling out any odd trapped mode at $z_{\mathrm{lo}} = 829/5$ (and, by continuity of $P$ with respect to $z$ on $[0, 1]$, on a small open neighborhood above $z_{\mathrm{lo}}$). Thus $k_1^2(1/100, 0, 0) > 829/5$.

\textbf{(2) Certified upper bound ($z_{\mathrm{hi}} = 166$).} Substituting $y = \tanh x \in [0, 1]$ ($S = 1 - y^2$, $dx = dy/(1 - y^2)$) into the upper energy integrand of $g(x) = y(1 + \frac{7}{625}S)$ at $z_{\mathrm{hi}} = 166$ yields an exact even polynomial quotient of degree $14$ in $y$:
\[q_{\mathrm{up}, 3}(y) := \frac{A(g'')^2 + \frac{5}{16 z_{\mathrm{hi}}}(g''')^2 + B(g')^2 + C g^2}{1 - y^2} = \sum_{j=0}^7 c_{2j} y^{2j},\]
with exact rational coefficients verified in Lean 4. Integrating $y^{2j}$ on $[0, 1]$ via $\int_0^1 y^{2j}\,dy = 1/(2j + 1)$ gives
\[Q_{\mathrm{up}, 3}[g](166) = \sum_{j=0}^7 \frac{c_{2j}}{2j + 1} = -\frac{2733026518184861}{22819427490234375} < 0.\]
As in the proof of Theorem~\ref{thm.odd}, truncating $g$ by a smooth cutoff $\chi_R(x) = \chi(x/R)$ gives $w_R \in H^3_{\mathrm{odd}}(\mathbb{R})$ with $\frac{1}{2}Q_{\alpha, 0, 0, 166}[w_R] \le Q_{\mathrm{up}, 3}[w_R] < 0$ for large $R$, so an odd trapped mode exists at $z = 166$. By Theorem~\ref{thm.even}(3), $k_1^2(1/100, 0, 0) < 166$.
\end{proof}
```

Figure 2 visualizes both certified bounds: the positive degree-5 Bernstein envelope at $z = 165.8$ and the negative cumulative energy integral at $z = 166$, together with the resulting $0.06\%$ bracket in $k$ ($0.12\%$ in $z = k^2$) around $k_1^2(1/100, 0, 0) \approx 165.928241$.

![Certified rational bracket at $\alpha = 1/100, p = 0, G = 0$. Panel (a) plots the degree-5 cleared residual $P_{\mathrm{spec}}(S)$ (solid blue) at $z = 829/5 = 165.8$ together with its six Bernstein weights $b_0, \dots, b_5$ (teal diamonds) bounded below by $b_5 = 839795191/1953125000 \approx 0.429975 > 0$ (dashed amber). Panel (b) plots the cumulative integral $\int_0^y q_{\mathrm{up}, 3}(t)\,dt$ ($y = \tanh x$) at $z = 166$, terminating at $Q_{\mathrm{up}, 3}[g](166) = -2733026518184861/22819427490234375 \approx -0.119768 < 0$, with the inset displaying the certified bracket $(165.8, 166)$ enclosing the numerical cutoff $k_1^2 \approx 165.928$.](figures/fig2_certified_bracket.pdf)

<!-- audio-description
Two-panel figure. Panel (a) shows a decreasing smooth blue curve P_spec(S) from 0.7492 at S = 0 to 0.4300 at S = 1, closely following the teal dashed control polygon of six Bernstein weights b_0 through b_5, all at or above the horizontal orange dashed line at 0.429975. Panel (b) shows a smooth red curve of the cumulative upper integral starting at (0, 0), rising to a peak near 157 around y = 0.58, and descending to -0.1198 at y = 1 (marked with a red dot and arrow); an inset under the arch highlights the shaded yellow interval [165.8, 166.0] containing the teal numerical cutoff dot at k_1^2 = 165.928 beneath the label centered at 165.90.
-->

These two explicit rational bounds in Figure 2 complete the proof of Theorem 1.3 and confirm the certified scalar bracket $(165.8, 166)$ around the numerical cutoff $k_1^2 \approx 165.928241$.

# Concluding remarks {#sec.concluding}

We have established essential spectrum invariance, universal even flexural-gravity trapping across all $\alpha \in (0, 1)$, $k > 0$, $G \ge 0$, and $p \in [0, 2]$, strict shallow-groove ray monotonicity for $D_{\min} \ge 3/8$, the nonlocal-to-local symbol sandwich leading to the uniform two-term odd-mode cutoff law $k_1^2(\alpha, p, G) = \frac{5}{3\alpha} - \frac{11 + 24p}{15} + O(\alpha)$, and the certified scalar rational bracket $165.8 < k_1^2(1/100, 0, 0) < 166$. Relative to the uncoupled dry Kirchhoff-Love limit ($f(t) \equiv 0$, alongside dry variable-thickness plane-strain waveguides [PC07]) and cracked or variable-thickness floating sheets [EP03, PE06, PP04, Por18], deep-water Neumann-to-Dirichlet inertia changes the effective coefficients from $(D, 2zD)$ to $(D - 3/8, z(2D + 1/2))$ via the $t/2$ and $3t^2/8$ terms of $(1 + t)^{-1/2}$.

Two scope boundaries govern these results. First, the fluid-plate model neglects sheet inertia (plate mass), finite ice draft, and finite water depth, and Theorems 1.1(3), 1.2, and 1.3 apply to smooth $\mathrm{sech}^2 x$ leads in the shallow-groove regime ($D_{\min} \ge 3/8$ for ray monotonicity, $\alpha \downarrow 0$ for the two-term law). Second, the certified rational bracket $165.8 < k_1^2(1/100, 0, 0) < 166$ is proved strictly for the scalar mathematical limit $p = 0, G = 0$ at $\alpha = 1/100$; physical Poisson parameters $p \in (1/2, 2)$ shift the $O(1)$ intercept by $-24p/15$ and positive gravity shifts $k_1^2$ at order $O(\alpha)$.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/hydroelastic-flexural-gravity-waveguide-cutoff (DOI: 10.5281/zenodo.25822973).

Verification rests on three independent layers supporting the analytic proofs in Sections 2 and 3: a standalone Lean 4.36.0 formalization of the rational algebraic identities and polynomial/moment inequalities (`lean/`), a deterministic zero-`libm` C99 directed-rounding interval and 128-bit exact-rational certifier (`code/hydroelastic_cert.c`), and a pure-Python verification suite (`code/verify_hydroelastic.py`, using SymPy, `fractions.Fraction`, `mpmath`, and NumPy without SciPy).

In `lean/`, `HydroelasticWaveguide.lean` proves all seven core algebraic, symbol-margin, rational-positivity, and moment theorems (`wet_symbol_identities`, `wet_symbol_bounds`, `wet_residual_identity` with explicit remainder witness `R_poly`, `wet_lower`, `wet_lower_ellipticity`, `wet_upper_moment`, `h_sub_D_pos`) in pure Lean 4 (`Init` prelude only) with zero `sorry`, zero `native_decide`, and only the standard axioms `[propext, Classical.choice, Quot.sound]`, while the compact 201-line statement-audit interface `Challenge.lean` (containing intentional `sorry` statement placeholders outside the proof file) is verified against `HydroelasticWaveguide.lean` via `AxiomsCheck.lean`, `leanchecker`, and `lean-challenge-check`. Over $\mathbb{R}$, polynomial identities proved over $\mathbb{Q}$ transfer identically via $\mathbb{Q} \hookrightarrow \mathbb{R}$, and uniform polynomial positivity on $[0, 1]$ transfers by Bernstein convexity. Analytic operator-domain, Fourier-Plancherel, boundary-trace, and Sobolev-density arguments in Sections 2 and 3 remain prose proofs in the manuscript.

The C99 certifier `code/hydroelastic_cert.c` compiles with zero `libm` linkage under strict IEEE-754 flags (`-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -mno-80387 -fno-builtin`).
Disassembly (`objdump -d`) and symbol inspection (`nm -u`) confirm zero FMA instructions, zero hardware square-root instructions, zero x87 operations, and zero external math functions; all binary64 interval bounds are printed in exact `%a` hexadecimal notation under MXCSR upward rounding. Output is byte-identical across `-O0`, `-O2`, and `-O1 -fsanitize=undefined` on both GCC 13.3 and standard GCC hosts (`SHA-256` archived in `results/c99_audit.txt`), and a paired self-test passes the valid control while rejecting all five single-mutation sabotage mutants.

All numerical, symbolic, and Lean artifacts are archived with cryptographic hashes in `results/SHA256SUMS`, alongside the adversarial parameter-edge boundary scan in `results/boundary_scan.txt` and `results/lean_challenge_check.json`. The reproduction commands are:
```bash
bash code/replay.sh all
python3 figures/make_figures.py
python3 intro/figures/make_intro_figures.py
cd lean
lake build HydroelasticWaveguide
lake env lean AxiomsCheck.lean
lake env leanchecker HydroelasticWaveguide
```

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to R. Porter, D. V. Evans, D. Porter, M. H. Meylan, V. A. Squire, A. A. Korobkin, E. I. Părău, J.-M. Vanden-Broeck, J. Postnova, and R. V. Craster, whose formulations of flexural-gravity wave trapping and variable-thickness plate waveguides in *Trapping of waves by thin floating ice floes* [Por18], *Approximations to wave scattering by an ice sheet of variable thickness over undulating bed topography* [PP04], and *Trapped modes in topographically varying elastic waveguides* [PC07], together with related floating-sheet and crack analyses [EP03, KPV11, MS94, PE06, Squ07], led us to the nonlocal-to-local odd-mode cutoff law here.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, Lean formalization, checks, figures, literature search and drafting.

# References {#sec.refs .unnumbered}

**[EP03]** D. V. Evans and R. Porter, *Wave scattering by narrow cracks in ice sheets floating on water of finite depth*, J. Fluid Mech. **484** (2003), 143-165, doi:10.1017/s002211200300435x.

**[KPV11]** A. Korobkin, E. I. Părău, and J.-M. Vanden-Broeck, *The mathematical challenges and modelling of hydroelasticity*, Philos. Trans. R. Soc. A **369** (2011), 2803-2812, doi:10.1098/rsta.2011.0116.

**[MS94]** M. Meylan and V. A. Squire, *The response of ice floes to ocean waves*, J. Geophys. Res. **99** (1994), 891-900, doi:10.1029/93JC02695.

**[PC07]** J. Postnova and R. V. Craster, *Trapped modes in topographically varying elastic waveguides*, Wave Motion **44** (2007), 205-221, doi:10.1016/j.wavemoti.2006.10.002.

**[PE06]** R. Porter and D. V. Evans, *Scattering of flexural waves by multiple narrow cracks in ice sheets floating on water*, Wave Motion **43** (2006), 425-443, doi:10.1016/j.wavemoti.2006.02.004.

**[Por18]** R. Porter, *Trapping of waves by thin floating ice floes*, Q. J. Mech. Appl. Math. **71** (2018), 495-520, doi:10.1093/qjmam/hby014.

**[PP04]** D. Porter and R. Porter, *Approximations to wave scattering by an ice sheet of variable thickness over undulating bed topography*, J. Fluid Mech. **509** (2004), 145-179, doi:10.1017/S0022112004009267.

**[Squ07]** V. A. Squire, *Of ocean waves and sea-ice revisited*, Cold Reg. Sci. Technol. **49** (2007), 110-133, doi:10.1016/j.coldregions.2007.04.007.
