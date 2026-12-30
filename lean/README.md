# Lean 4 Formalization (`HydroelasticWaveguide`)

Standalone Lean 4.36.0 development (`Init` prelude only; zero `Mathlib` dependency, zero `sorry`, zero `native_decide`, standard axioms `[propext, Classical.choice, Quot.sound]` only) verifying the algebraic and rational core of the 2D hydroelastic flexural-gravity waveguide cutoff theorems:

- `wet_symbol_identities` & `wet_symbol_bounds`: Nonlocal-to-local symbol sandwich
  $1 - t/2 + 3t^2/8 - 5t^3/16 \le (1 + t)^{-1/2} \le 1 - t/2 + 3t^2/8$ and derivative monotonicity margin
  $f(t) - t f'(t) \le 3t^2/8$ for $t = x(x + 2)$ ($x \ge 0$).
- `wet_residual_identity`: Exact fourth-order half-line factorization `clearedResidual a p z S = S * P_poly a p z S`
  and cancellation of orders $\alpha^{-1}, \alpha^0$ at $z = \frac{5}{3\alpha} - \frac{11 + 24p}{15} + h_s \alpha$
  with exact slope $-5$ in $h_s$.
- `wet_lower` & `wet_lower_ellipticity`: Degree-5 Bernstein positivity $P_{\mathrm{spec}}(S) \ge 839795191/1953125000 > 0$
  on $S \in [0, 1]$, together with $A \ge 595299/1000000 > 0$, $B > 404$, and $r_{\mathrm{num}} \le 0$ at $\alpha = 1/100, p = 0, z = 829/5$.
- `wet_upper_moment`: Exact even degree-14 polynomial factorization and monomial moment evaluation
  `upperMoment14 = -2733026518184861 / 22819427490234375 < 0` at $\alpha = 1/100, p = 0, z = 166$.
- `h_sub_D_pos`: Strictly positive thickness defect $h - h^3 > 0$ for all $\alpha \in (0, 1)$ and $S \in (0, 1]$.

## Reproduction

```bash
cd lean
lake build HydroelasticWaveguide
lake env lean AxiomsCheck.lean
lake env leanchecker HydroelasticWaveguide
```

Statement-audit boundary: `Challenge.lean` (verified via `lean-challenge-check`).
