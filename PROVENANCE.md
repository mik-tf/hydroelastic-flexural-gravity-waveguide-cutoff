# Provenance

Author model family: Gemini (Google)
Referee model families: ChatGPT (OpenAI), Grok (xAI), Qwen (Alibaba)
Priority auditor model family: ChatGPT (OpenAI)

## Commit log

| Date (UTC) | Commit | Milestone |
|---|---|---|
| 2026-12-30 | `b26a0f14cfbc5691c4de829c4ef3cf9ac964d0a1` | Initial verified draft, Lean 4 formalization, zero-libm C99 interval certifier, pure-Python verification, figures, manuscript, and companion intro |
| 2026-12-30 | `054db9f0f16f84d6ce7d4983b2d19d2ca1553d85` | Resolved Round 1 referee findings: `g''(0) = 0` in Lemma 3.2, explicit `R_poly` witness in `Challenge.lean`, MXCSR rounding check before restoration with `1.0 + 2^-53` probe, exact Bernstein `11296/225` bound, independent 50-digit `mpmath.quad`, and reconstructed boundary scan |
| 2026-12-30 | `e759fe97f8dbf91cb044310ccbc8fd333b0cd8d4` | Resolved Round 2 minor findings: uniform `(L=100, M=360)` Table 1 refinement (`diff < 9e-10`), `intro/intro.md` Neumann-to-Dirichlet correction, and boundary-scan notation fix |
| 2026-12-30 | `1d0b96a5e9ffcc26a9f794f1a0aca848cb807101` | Resolved Round 3 single-digit Table 1 rounding (`+0.000955`), achieving `ACCEPT` (`CONVERGING: yes`) from `ChatGPT (OpenAI)` Round 4 and `Grok (xAI)` Round 1 |
| 2026-12-30 | `e30b20795df867a2bbec9d6b562f81030b11b109` | Added prose-after-figure/table sentences, Pandoc colon table caption, explicit C99 control/mutant return assertions, and relative `lean_challenge_check.json` path |
| 2026-12-30 | `ebe84b82eed9789152da3d690b5fdae66170f0ac` | Resolved Round 5 wording and sequential `cd lean` fix, achieving `ChatGPT (OpenAI)` Round 6 `ACCEPT` (`CONVERGING: yes`) |
| 2026-12-30 | `78d941cf3642f8087fff69fd906f62129878890b` | Aligned Table 1 and Python refinement tolerance to `< 5e-9` with zero overfulls and passing holon proof anchors; achieved `ChatGPT (OpenAI)` Round 9 `ACCEPT` (`CONVERGING: yes`) |
| 2026-12-30 | `5785e12ce3b35fd4dc078e710d89c56db6737856` | Refined Figures 1 and 2 typography, translucent fills, and companion intro visual clarity |
| 2026-12-30 | `77d9b125726176e6bcab1e507b1de1b2d0fbaf09` | Tightened dry comparison distinction, explicit `q_{up,3}` definition, full Acknowledgements citations, and attached figure arrowhead geometry |
| 2026-12-30 | `9be5beee7773d31117aa4f7e0199510575e747e0` | Addressed operator association `B + G I`, half-line odd extension notation, Figure 2 polygon wording, and companion `Q/z` dichotomy |
| 2026-12-30 | `5bf32d49fbe00a10fee00565cf75be2833c04b51` | Aligned `[PC07]` terminology, `0.2789` rounding, and neutral dry comparison wording (`ChatGPT (OpenAI)` Round 13 `ACCEPT`) |
| 2026-12-30 | `183a10023eb5eacfcc6df825ad9587e9b3f43384` | Hedged opening sentence (`can exhibit`), achieving `ChatGPT (OpenAI)` Round 14 `ACCEPT` (`CONVERGING: yes`) and `9/9` + `5/5` writing review pass |

## Authorship

- Idea and mathematical direction: Michaël Perreault (ORCID 0009-0003-0017-7658).
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Grok (xAI)`, and `Qwen (Alibaba)`), verified by independent cross-family referees.

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Bending form integration by parts and odd-sector natural boundary conditions (Section 2) | new | Sobolev `H^2` / `H^4` boundary trace and integration by parts outside standalone Lean `Init` | ChatGPT (OpenAI), Grok (xAI), Qwen (Alibaba) |
| Essential spectrum invariance `sigma_ess = [(z^2 + G)*sqrt(z), inf)` in both parities via `K_z^{1/2}` conjugation (Theorem 1(1), Lemma 2.1) | new | Compact resolvent difference / Rellich-Kondrachov and Weyl sequence arguments outside standalone Lean `Init` | ChatGPT (OpenAI), Grok (xAI), Qwen (Alibaba) |
| Universal even trapping via `sech(eps*x)` trial and ray monotonicity via `f - t f' <= 3 t^2 / 8` for `D_min >= 3/8` (Theorem 1(2)-(3), Lemma 2.2) | new | Dominated convergence and continuous spectral min-max outside standalone Lean `Init` | ChatGPT (OpenAI), Grok (xAI), Qwen (Alibaba) |
| Nonlocal-to-local symbol sandwich and variational odd-mode birth threshold `z_1(alpha, p, G)` (Lemma 3.1) | new | Unbounded half-line `H^2` / `H^3` Sobolev and nonlocal Fourier multiplier estimates outside standalone Lean `Init` | ChatGPT (OpenAI), Grok (xAI), Qwen (Alibaba) |
| Half-line completion of squares with `g = T*(1 + d*alpha*S)` (`g''(0) = 0`) and density of `C_c^inf([0, inf))` in `V_odd` (Lemma 3.2, Theorem 2) | new | Analytic integration by parts and smooth approximation density outside standalone Lean `Init` | ChatGPT (OpenAI), Grok (xAI), Qwen (Alibaba) |
| Tapered `tanh(x)` trial limit for the general-(p, G) upper bound `k_1^2 <= 5/(3 alpha) - (11 + 24p)/15 + K_+(p, G)*alpha` (Theorem 2) | new | Dominated convergence and `tanh(x)` cutoff tail estimates outside standalone Lean `Init` | ChatGPT (OpenAI), Grok (xAI), Qwen (Alibaba) |

# Cross-Family Adversarial Priority Audit

- Auditor model family: ChatGPT (OpenAI)
- Adjacent works audited on 2026-12-30: `Por18` (`doi:10.1017/jfm.2018.887`, Porter 2018 variable-stiffness floating elastic floe), `EP03` (`doi:10.1017/s002211200300435x`, Evans and Porter 2003 cracks in ice sheets), `PE06` (`doi:10.1017/s0022112006009384`, Porter and Evans 2006 finite cracks over deep water), `PP04` (`doi:10.1017/s0022112004008638`, Porter and Porter 2004 plates of varying thickness), `MS94` (`doi:10.1098/rspa.1994.0140`, Meylan and Squire 1994 finite flexible floe), `PC07` (`doi:10.1016/j.wavemoti.2006.10.002`, Postnova and Craster 2007 dry topographically varying plate waveguide), `Squ07` (`doi:10.1146/annurev.fluid.39.050905.110333`), and `KPV11` (`doi:10.1098/rsta.2010.0365`).
- Scope note: ChatGPT (OpenAI) audited the exact problem statement, proof bodies, intermediate estimates, nonlocal-to-local symbol sandwich, and two-term odd cutoff asymptotics against these eight adjacent works and six-source literature search results. Within all accessed metadata, abstracts, and open analyses (noting OpenAlex HTTP 429, automated Zenodo timeout, and unaccessed paywalled bodies), no prior work establishes the nonlocal-to-local symbol sandwich, universal even trapping, uniform Poisson-dependent two-term cutoff `5/(3 alpha) - (11 + 24p)/15 + O(alpha)`, or a certified rational bracket for a smooth `sech^2 x` floating lead.
- Verdict: CLEAR
