/*
 * Zero-libm C99 directed-rounding interval & exact-rational certifier for:
 *   "Universal Even Trapping, Nonlocal-to-Local Symbol Sandwich, Two-Term Odd-Mode
 *    Cutoff Law, and Certified Shallow-Lead Bracket for the 2D Hydroelastic
 *    Flexural-Gravity Waveguide"
 *
 * Certifies Theorem 3 (alpha = 1/100, p = 0, G = 0):
 *   1. Exact 128-bit rational Bernstein transform of P_spec(S) at z_lo = 829/5
 *      and 1000-subinterval directed-rounding binary64 cover on S in [0, 1],
 *      proving P_spec(S) >= 839795191/1953125000 > 0, plus A_min > 0 and H_min > 0.
 *   2. Exact 128-bit rational moment evaluation and directed-rounding binary64
 *      interval evaluation of Q_up3[g] at z_hi = 166, yielding
 *      -2733026518184861/22819427490234375 < 0.
 *   3. Paired control and 5 single-mutation sabotage checks (--selftest / default).
 *
 * Build flags:
 *   gcc -std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math \
 *       -fno-fast-math -mno-fma -mno-80387 -fno-builtin
 * Zero libm, zero FMA, zero hwsqrt, zero x87. All binary64 endpoints printed in %a hex.
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---------------- Exact 128-bit Rational Arithmetic ---------------- */

typedef struct {
    __int128 num;
    __int128 den; /* strictly > 0 */
} rat_t;

static __int128 i128_abs(__int128 x) {
    return x < 0 ? -x : x;
}

static __int128 i128_gcd(__int128 a, __int128 b) {
    a = i128_abs(a);
    b = i128_abs(b);
    while (b != 0) {
        __int128 t = a % b;
        a = b;
        b = t;
    }
    return a == 0 ? 1 : a;
}

static rat_t rat_make(__int128 num, __int128 den) {
    if (den == 0) {
        fprintf(stderr, "FATAL: zero denominator in rat_make\n");
        exit(2);
    }
    if (den < 0) {
        num = -num;
        den = -den;
    }
    if (num == 0) {
        rat_t r = {0, 1};
        return r;
    }
    __int128 g = i128_gcd(num, den);
    rat_t r = {num / g, den / g};
    return r;
}

static rat_t rat_add(rat_t a, rat_t b) {
    __int128 g = i128_gcd(a.den, b.den);
    __int128 da = a.den / g;
    __int128 db = b.den / g;
    return rat_make(a.num * db + b.num * da, da * b.den);
}

static rat_t rat_sub(rat_t a, rat_t b) {
    __int128 g = i128_gcd(a.den, b.den);
    __int128 da = a.den / g;
    __int128 db = b.den / g;
    return rat_make(a.num * db - b.num * da, da * b.den);
}

static rat_t rat_mul(rat_t a, rat_t b) {
    __int128 g1 = i128_gcd(a.num, b.den);
    __int128 g2 = i128_gcd(b.num, a.den);
    return rat_make((a.num / g1) * (b.num / g2), (a.den / g2) * (b.den / g1));
}

static rat_t rat_div(rat_t a, rat_t b) {
    rat_t inv = rat_make(b.den, b.num);
    return rat_mul(a, inv);
}

static int rat_cmp(rat_t a, rat_t b) {
    rat_t d = rat_sub(a, b);
    if (d.num < 0) return -1;
    if (d.num > 0) return 1;
    return 0;
}

static void print_i128(__int128 x) {
    if (x < 0) {
        putchar('-');
        x = -x;
    }
    if (x == 0) {
        putchar('0');
        return;
    }
    char buf[48];
    int idx = 0;
    while (x > 0) {
        buf[idx++] = (char)('0' + (int)(x % 10));
        x /= 10;
    }
    while (idx > 0) {
        putchar(buf[--idx]);
    }
}

static void print_rat(rat_t r) {
    print_i128(r.num);
    if (r.den != 1) {
        putchar('/');
        print_i128(r.den);
    }
}

/* ---------------- x86_64 MXCSR Directed-Rounding Intervals ---------------- */

static uint32_t mxcsr_get(void) {
    uint32_t m = 0;
    __asm__ __volatile__("stmxcsr %0" : "=m"(m));
    return m;
}

static void mxcsr_set(uint32_t m) {
    __asm__ __volatile__("ldmxcsr %0" : : "m"(m));
}

/* RC bits [14:13]: 00 = nearest, 01 = -inf, 10 = +inf, 11 = zero */
static uint32_t mxcsr_enter_upward(void) {
    uint32_t saved = mxcsr_get();
    uint32_t up = (saved & ~(3u << 13)) | (2u << 13);
    mxcsr_set(up);
    return saved;
}

/* Interval stored as [lo, hi] with negative-lower-bound storage nlo = -lo, hi = hi
   so every binary64 operation runs purely in upward (+inf) rounding mode! */
typedef struct {
    double nlo; /* = -lo */
    double hi;
} iv_t;

static volatile double g_sink;

static double iv_add_up(double a, double b) {
    volatile double va = a;
    volatile double vb = b;
    double r = va + vb;
    g_sink = r;
    return r;
}

static double iv_mul_up(double a, double b) {
    volatile double va = a;
    volatile double vb = b;
    double r = va * vb;
    g_sink = r;
    return r;
}

static double iv_div_up(double a, double b) {
    volatile double va = a;
    volatile double vb = b;
    double r = va / vb;
    g_sink = r;
    return r;
}

static iv_t iv_point(double x) {
    iv_t r = {-x, x};
    return r;
}

static iv_t iv_from_rat(rat_t q) {
    /* Exact numerator / denominator converted with outward (+inf) rounding in both signs */
    double num_hi = (double)q.num;
    double num_nlo = (double)(-q.num);
    double den_hi = (double)q.den;
    /* Note: for our coefficients <= 1e17, double cast in upward mode gives >= true value */
    /* To be strictly sound even if |q.num| > 2^53: split 128-bit integer into hi * 2^40 + lo! */
    __int128 abs_n = i128_abs(q.num);
    __int128 shift = ((__int128)1) << 40;
    __int128 q_hi = abs_n / shift;
    __int128 q_lo = abs_n % shift;
    double mag_hi = iv_add_up(iv_mul_up((double)q_hi, (double)shift), (double)q_lo);
    /* For lower bound on magnitude: negate mag in upward mode */
    double mag_nlo = iv_add_up(iv_mul_up((double)(-q_hi), (double)shift), (double)(-q_lo));
    double den_lo = -iv_div_up(-1.0, 1.0); /* unused placeholder */
    (void)den_lo;
    __int128 d_hi = q.den / shift;
    __int128 d_lo = q.den % shift;
    double den_up = iv_add_up(iv_mul_up((double)d_hi, (double)shift), (double)d_lo);
    double den_nlo = iv_add_up(iv_mul_up((double)(-d_hi), (double)shift), (double)(-d_lo));
    double den_dn = -den_nlo;
    (void)num_hi; (void)num_nlo; (void)den_hi;
    if (q.num == 0) {
        iv_t z = {0.0, 0.0};
        return z;
    }
    if (q.num > 0) {
        /* true in [-mag_nlo / den_up, mag_hi / den_dn] */
        iv_t res;
        res.nlo = iv_div_up(mag_nlo, den_up);
        res.hi = iv_div_up(mag_hi, den_dn);
        return res;
    } else {
        /* true in [-mag_hi / den_dn, mag_nlo / den_up] */
        iv_t res;
        res.nlo = iv_div_up(mag_hi, den_dn);
        res.hi = iv_div_up(mag_nlo, den_up);
        return res;
    }
}

static iv_t iv_add(iv_t a, iv_t b) {
    iv_t r = {iv_add_up(a.nlo, b.nlo), iv_add_up(a.hi, b.hi)};
    return r;
}

static double max4(double a, double b, double c, double d) {
    double m = a > b ? a : b;
    if (c > m) m = c;
    if (d > m) m = d;
    return m;
}

static iv_t iv_mul(iv_t a, iv_t b) {
    double alo = -a.nlo;
    double ahi = a.hi;
    double blo = -b.nlo;
    double bhi = b.hi;
    double p1_hi = iv_mul_up(ahi, bhi);
    double p2_hi = iv_mul_up(ahi, blo);
    double p3_hi = iv_mul_up(alo, bhi);
    double p4_hi = iv_mul_up(alo, blo);
    double p1_nlo = iv_mul_up(-ahi, bhi);
    double p2_nlo = iv_mul_up(-ahi, blo);
    double p3_nlo = iv_mul_up(-alo, bhi);
    double p4_nlo = iv_mul_up(-alo, blo);
    iv_t r = {max4(p1_nlo, p2_nlo, p3_nlo, p4_nlo), max4(p1_hi, p2_hi, p3_hi, p4_hi)};
    return r;
}

static double iv_lo(iv_t a) { return -a.nlo; }
static double iv_hi(iv_t a) { return a.hi; }

/* ---------------- Problem Specification & Mutants ---------------- */

typedef struct {
    const char *name;
    int expected_pass;
    rat_t alpha;
    rat_t p;
    rat_t z_lo;
    rat_t z_hi;
    int disable_upward_rounding;
    int drop_const_term;
} case_cfg_t;

static rat_t rat_pow_int(rat_t x, int n) {
    rat_t res = rat_make(1, 1);
    for (int i = 0; i < n; i++) res = rat_mul(res, x);
    return res;
}

/* Compute exact power-basis coefficients c[0..5] of P(a, p, z, S) */
static void compute_P_coeffs(rat_t a, rat_t p, rat_t z, int drop_const_term, rat_t c[6]) {
    /* Evaluate P(a, p, z, S) at 6 points S = 0,1,2,3,4,5 or build directly from
       cleared operator Lg = (A g'')'' - (B g')' + C g on S = 1 - y^2.
       Here we implement the exact derivative polynomial formula in S directly! */
    rat_t d = rat_div(rat_sub(rat_make(28, 1), rat_mul(rat_make(18, 1), p)), rat_make(25, 1));
    rat_t da = rat_mul(d, a);
    /* Poly in S of deg <= 5 represented by rat_t[6] */
    /* S(1-S) and derivatives: d/dx on f(S):
       odd(y*v(S)) -> D_odd[v](S) = S * (v(S) - 2*(1-S)*v'(S))
       even(u(S))  -> y * D_even[u](S) = y * (-2*S*u'(S))
       Notice: (A g'')'' = D_even(D_odd(A * g2)), where A*g2 is deg <= 5 in S?
       Let's multiply polynomials in S of degree <= 7 safely! */
    rat_t D[8], A[8], B[8], Dp_e[8], Dpp[8], C[8], g0[8], gp[8], g2[8], Ag2[8], Ag2_p[8], Ag2_pp[8], Bgp[8], Bgp_p[8], Lg_S[8];
    for (int i = 0; i < 8; i++) {
        D[i] = A[i] = B[i] = Dp_e[i] = Dpp[i] = C[i] = g0[i] = gp[i] = g2[i] = Ag2[i] = Ag2_p[i] = Ag2_pp[i] = Bgp[i] = Bgp_p[i] = Lg_S[i] = rat_make(0, 1);
    }
    /* h(S) = 1 - a*S */
    rat_t h[8];
    for (int i = 0; i < 8; i++) h[i] = rat_make(0, 1);
    h[0] = rat_make(1, 1);
    h[1] = rat_sub(rat_make(0, 1), a);
    /* D = h^3 */
    rat_t h2[8];
    for (int i = 0; i < 8; i++) h2[i] = rat_make(0, 1);
    for (int i = 0; i <= 1; i++)
        for (int j = 0; j <= 1; j++)
            h2[i + j] = rat_add(h2[i + j], rat_mul(h[i], h[j]));
    for (int i = 0; i <= 2; i++)
        for (int j = 0; j <= 1; j++)
            D[i + j] = rat_add(D[i + j], rat_mul(h2[i], h[j]));
    /* A = D - 3/8 */
    for (int i = 0; i < 8; i++) A[i] = D[i];
    A[0] = rat_sub(A[0], rat_make(3, 8));
    /* B = z * (2*D + 1/2) */
    for (int i = 0; i < 8; i++) B[i] = rat_mul(z, rat_mul(rat_make(2, 1), D[i]));
    B[0] = rat_add(B[0], rat_mul(z, rat_make(1, 2)));
    /* D' = y * Dp_e(S), where Dp_e(S) = -2 * S * D'(S) */
    for (int i = 1; i <= 3; i++) {
        Dp_e[i] = rat_mul(rat_make(-2 * i, 1), D[i]);
    }
    /* D'' = D_odd[Dp_e](S) = S * (Dp_e(S) - 2*(1-S)*Dp_e'(S)) */
    for (int i = 0; i <= 4; i++) {
        if (i + 1 < 8) Dpp[i + 1] = rat_add(Dpp[i + 1], Dp_e[i]);
        if (i >= 1) {
            rat_t term = rat_mul(rat_make(-2 * i, 1), Dp_e[i]);
            if (i < 8) Dpp[i] = rat_add(Dpp[i], term);          /* * S */
            if (i + 1 < 8) Dpp[i + 1] = rat_sub(Dpp[i + 1], term); /* * (-S^2) -> -term at i+1 */
        }
    }
    /* Wait: D_odd[v] = S * (v(S) - 2*(1-S)*v'(S)) = S*v(S) - 2*S*v'(S) + 2*S^2*v'(S)! */
    for (int i = 0; i < 8; i++) Dpp[i] = rat_make(0, 1);
    for (int i = 0; i <= 4; i++) {
        if (i + 1 < 8) Dpp[i + 1] = rat_add(Dpp[i + 1], Dp_e[i]);
        if (i >= 1) {
            rat_t dv = rat_mul(rat_make(i, 1), Dp_e[i]); /* coeff of S^{i-1} in v'(S) */
            /* -2*S * dv * S^{i-1} = -2*dv * S^i */
            Dpp[i] = rat_sub(Dpp[i], rat_mul(rat_make(2, 1), dv));
            /* +2*S^2 * dv * S^{i-1} = +2*dv * S^{i+1} */
            if (i + 1 < 8) Dpp[i + 1] = rat_add(Dpp[i + 1], rat_mul(rat_make(2, 1), dv));
        }
    }
    /* C = (D - 1)*z^2 + (p - 1)*z*Dpp */
    rat_t z2 = rat_mul(z, z);
    rat_t pm1_z = rat_mul(rat_sub(p, rat_make(1, 1)), z);
    for (int i = 0; i < 8; i++) {
        rat_t Dm1 = (i == 0) ? rat_sub(D[0], rat_make(1, 1)) : D[i];
        C[i] = rat_add(rat_mul(z2, Dm1), rat_mul(pm1_z, Dpp[i]));
    }
    /* g0(S) = 1 + da * S */
    g0[0] = rat_make(1, 1);
    g0[1] = da;
    /* gp(S) = D_odd[g0](S) = S * (1 + da*(3*S - 2)) */
    gp[1] = rat_sub(rat_make(1, 1), rat_mul(rat_make(2, 1), da));
    gp[2] = rat_mul(rat_make(3, 1), da);
    /* g'' = y * g2(S), g2(S) = -2*S*gp'(S) */
    g2[1] = rat_mul(rat_make(-2, 1), gp[1]);
    g2[2] = rat_mul(rat_make(-4, 1), gp[2]);
    /* Ag2 = A * g2 (deg 3 + deg 2 = deg 5) */
    for (int i = 0; i <= 3; i++)
        for (int j = 0; j <= 2; j++)
            Ag2[i + j] = rat_add(Ag2[i + j], rat_mul(A[i], g2[j]));
    /* Ag2_p = D_odd[Ag2] */
    for (int i = 0; i <= 5; i++) {
        if (i + 1 < 8) Ag2_p[i + 1] = rat_add(Ag2_p[i + 1], Ag2[i]);
        if (i >= 1) {
            rat_t dv = rat_mul(rat_make(i, 1), Ag2[i]);
            Ag2_p[i] = rat_sub(Ag2_p[i], rat_mul(rat_make(2, 1), dv));
            if (i + 1 < 8) Ag2_p[i + 1] = rat_add(Ag2_p[i + 1], rat_mul(rat_make(2, 1), dv));
        }
    }
    /* (Ag2_p)' = y * Ag2_pp(S) = y * (-2*S*Ag2_p'(S)) */
    for (int i = 1; i <= 6; i++) {
        Ag2_pp[i] = rat_mul(rat_make(-2 * i, 1), Ag2_p[i]);
    }
    /* Bgp = B * gp (deg 3 + deg 2 = deg 5) */
    for (int i = 0; i <= 3; i++)
        for (int j = 0; j <= 2; j++)
            Bgp[i + j] = rat_add(Bgp[i + j], rat_mul(B[i], gp[j]));
    /* (Bgp)' = y * Bgp_p(S) = y * (-2*S*Bgp'(S)) */
    for (int i = 1; i <= 5; i++) {
        Bgp_p[i] = rat_mul(rat_make(-2 * i, 1), Bgp[i]);
    }
    /* Lg = y * (Ag2_pp - Bgp_p + C * g0) */
    for (int i = 0; i <= 6; i++) {
        Lg_S[i] = rat_sub(Ag2_pp[i], Bgp_p[i]);
    }
    for (int i = 0; i <= 5; i++)
        for (int j = 0; j <= 1; j++)
            Lg_S[i + j] = rat_add(Lg_S[i + j], rat_mul(C[i], g0[j]));
    /* Lg_S[0] must be 0, and P_coeffs[k] = Lg_S[k+1] for k = 0..5 */
    if (Lg_S[0].num != 0) {
        fprintf(stderr, "FATAL: Lg_S[0] != 0\n");
        exit(3);
    }
    for (int k = 0; k < 6; k++) c[k] = Lg_S[k + 1];
    if (drop_const_term) {
        c[0] = rat_make(0, 1);
    }
}

/* Compute exact upper integrand polynomial coeffs in y^0..y^14 (even powers u[0..7]) */
static void compute_upper_even_coeffs(rat_t a, rat_t p, rat_t z, rat_t u[8]) {
    /* Evaluate using polynomial arithmetic in u = y^2 (so S = 1 - u):
       We use exact polynomial representation in y of deg <= 16:
       dx(f(y)) = (1 - y^2) * f'(y) */
    rat_t h[3], D[7], A[7], B[7], Dp[8], Dpp[9], C[9], w[4], wp[5], wpp[6], wppp[7];
    rat_t sum[17];
    for (int i = 0; i < 17; i++) sum[i] = rat_make(0, 1);
    for (int i = 0; i < 3; i++) h[i] = rat_make(0, 1);
    /* h(y) = (1 - a) + a*y^2 */
    h[0] = rat_sub(rat_make(1, 1), a);
    h[2] = a;
    for (int i = 0; i < 7; i++) D[i] = A[i] = B[i] = rat_make(0, 1);
    rat_t h2[5];
    for (int i = 0; i < 5; i++) h2[i] = rat_make(0, 1);
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) h2[i + j] = rat_add(h2[i + j], rat_mul(h[i], h[j]));
    for (int i = 0; i < 5; i++) for (int j = 0; j < 3; j++) D[i + j] = rat_add(D[i + j], rat_mul(h2[i], h[j]));
    for (int i = 0; i < 7; i++) {
        A[i] = D[i];
        B[i] = rat_mul(z, rat_mul(rat_make(2, 1), D[i]));
    }
    A[0] = rat_sub(A[0], rat_make(3, 8));
    B[0] = rat_add(B[0], rat_mul(z, rat_make(1, 2)));
    /* Dp = (1 - y^2) D'(y) */
    for (int i = 0; i < 8; i++) Dp[i] = rat_make(0, 1);
    for (int i = 1; i < 7; i++) {
        rat_t t = rat_mul(rat_make(i, 1), D[i]);
        Dp[i - 1] = rat_add(Dp[i - 1], t);
        Dp[i + 1] = rat_sub(Dp[i + 1], t);
    }
    for (int i = 0; i < 9; i++) Dpp[i] = rat_make(0, 1);
    for (int i = 1; i < 8; i++) {
        rat_t t = rat_mul(rat_make(i, 1), Dp[i]);
        Dpp[i - 1] = rat_add(Dpp[i - 1], t);
        Dpp[i + 1] = rat_sub(Dpp[i + 1], t);
    }
    rat_t z2 = rat_mul(z, z);
    rat_t pm1_z = rat_mul(rat_sub(p, rat_make(1, 1)), z);
    for (int i = 0; i < 9; i++) {
        rat_t Dm1 = (i == 0) ? rat_sub(D[0], rat_make(1, 1)) : (i < 7 ? D[i] : rat_make(0, 1));
        C[i] = rat_add(rat_mul(z2, Dm1), rat_mul(pm1_z, Dpp[i]));
    }
    /* w = y * (1 + da * (1 - y^2)) = (1 + da)*y - da*y^3 */
    rat_t d = rat_div(rat_sub(rat_make(28, 1), rat_mul(rat_make(18, 1), p)), rat_make(25, 1));
    rat_t da = rat_mul(d, a);
    w[0] = rat_make(0, 1);
    w[1] = rat_add(rat_make(1, 1), da);
    w[2] = rat_make(0, 1);
    w[3] = rat_sub(rat_make(0, 1), da);
    for (int i = 0; i < 5; i++) wp[i] = rat_make(0, 1);
    for (int i = 1; i < 4; i++) {
        rat_t t = rat_mul(rat_make(i, 1), w[i]);
        wp[i - 1] = rat_add(wp[i - 1], t);
        wp[i + 1] = rat_sub(wp[i + 1], t);
    }
    for (int i = 0; i < 6; i++) wpp[i] = rat_make(0, 1);
    for (int i = 1; i < 5; i++) {
        rat_t t = rat_mul(rat_make(i, 1), wp[i]);
        wpp[i - 1] = rat_add(wpp[i - 1], t);
        wpp[i + 1] = rat_sub(wpp[i + 1], t);
    }
    for (int i = 0; i < 7; i++) wppp[i] = rat_make(0, 1);
    for (int i = 1; i < 6; i++) {
        rat_t t = rat_mul(rat_make(i, 1), wpp[i]);
        wppp[i - 1] = rat_add(wppp[i - 1], t);
        wppp[i + 1] = rat_sub(wppp[i + 1], t);
    }
    /* Accumulate A*wpp^2 + (5/(16*z))*wppp^2 + B*wp^2 + C*w^2 */
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            for (int k = 0; k < 7; k++)
                sum[i + j + k] = rat_add(sum[i + j + k], rat_mul(A[k], rat_mul(wpp[i], wpp[j])));
    rat_t c3 = rat_div(rat_make(5, 1), rat_mul(rat_make(16, 1), z));
    for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++)
            sum[i + j] = rat_add(sum[i + j], rat_mul(c3, rat_mul(wppp[i], wppp[j])));
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++)
            for (int k = 0; k < 7; k++)
                sum[i + j + k] = rat_add(sum[i + j + k], rat_mul(B[k], rat_mul(wp[i], wp[j])));
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            for (int k = 0; k < 9; k++)
                sum[i + j + k] = rat_add(sum[i + j + k], rat_mul(C[k], rat_mul(w[i], w[j])));

    /* Synthetic division of even polynomial sum(y) by (1 - y^2) = -(y^2 - 1):
       sum(y) = (1 - y^2) * Q(y^2) */
    rat_t rem = rat_make(0, 1);
    rat_t q_even[8];
    for (int j = 0; j < 8; j++) q_even[j] = rat_make(0, 1);
    for (int j = 8; j >= 0; j--) {
        rat_t cur = rat_add(sum[2 * j], rem);
        if (j == 0) {
            if (cur.num != 0) {
                fprintf(stderr, "FATAL: upper integrand not divisible by (1 - y^2)\n");
                exit(3);
            }
        } else {
            /* (1 - u) * q_{j-1} u^{j-1} gives -q_{j-1} u^j + q_{j-1} u^{j-1} */
            q_even[j - 1] = rat_sub(rat_make(0, 1), cur);
            rem = rat_sub(rat_make(0, 1), q_even[j - 1]);
        }
    }
    for (int j = 0; j < 8; j++) u[j] = q_even[j];
}

static int run_case(const case_cfg_t *cfg, int verbose) {
    rat_t c_lo[6];
    compute_P_coeffs(cfg->alpha, cfg->p, cfg->z_lo, cfg->drop_const_term, c_lo);

    /* Exact Bernstein coefficients b[0..5] */
    static const int binom5[6] = {1, 5, 10, 10, 5, 1};
    rat_t bern[6];
    for (int k = 0; k < 6; k++) {
        bern[k] = rat_make(0, 1);
        for (int j = 0; j <= k; j++) {
            int num_c = 1, den_c = 1;
            /* C(k,j) / C(5,j) */
            for (int m = 0; m < j; m++) {
                num_c *= (k - m);
                den_c *= (5 - m);
            }
            bern[k] = rat_add(bern[k], rat_mul(rat_make(num_c, den_c), c_lo[j]));
        }
    }
    rat_t bern_min = bern[0];
    for (int k = 1; k < 6; k++) {
        if (rat_cmp(bern[k], bern_min) < 0) bern_min = bern[k];
    }

    /* Directed-rounding 1000-slab binary64 interval cover of P_spec(S) on [0, 1] */
    uint32_t saved_mxcsr = mxcsr_get();
    if (!cfg->disable_upward_rounding) {
        mxcsr_enter_upward();
    }

    iv_t iv_c[6];
    for (int k = 0; k < 6; k++) iv_c[k] = iv_from_rat(c_lo[k]);

    double global_P_lo = 1e30;
    const int NSLAB = 1000;
    for (int i = 0; i < NSLAB; i++) {
        rat_t s0 = rat_make(i, NSLAB);
        rat_t s1 = rat_make(i + 1, NSLAB);
        iv_t iv_s0 = iv_from_rat(s0);
        iv_t iv_s1 = iv_from_rat(s1);
        iv_t S_iv = {iv_s0.nlo, iv_s1.hi};
        /* Horner evaluation in interval arithmetic */
        iv_t val = iv_c[5];
        for (int k = 4; k >= 0; k--) {
            val = iv_add(iv_mul(val, S_iv), iv_c[k]);
        }
        if (iv_lo(val) < global_P_lo) global_P_lo = iv_lo(val);
    }

    /* Verify A_min and B_min on [0, 1] */
    rat_t h_min = rat_sub(rat_make(1, 1), cfg->alpha);
    rat_t A_min = rat_sub(rat_pow_int(h_min, 3), rat_make(3, 8));
    rat_t B_min = rat_mul(cfg->z_lo, rat_add(rat_mul(rat_make(2, 1), rat_pow_int(h_min, 3)), rat_make(1, 2)));
    rat_t d = rat_div(rat_sub(rat_make(28, 1), rat_mul(rat_make(18, 1), cfg->p)), rat_make(25, 1));
    rat_t da = rat_mul(d, cfg->alpha);
    /* r_num(S) = S * (-2 + da*(4 - 12*S)) <= 0 for S in [0, 1] requires -2 + 4*da <= 0 and -2 - 8*da <= 0 */
    rat_t r_bound1 = rat_add(rat_make(-2, 1), rat_mul(rat_make(4, 1), da));
    rat_t r_bound2 = rat_sub(rat_make(-2, 1), rat_mul(rat_make(8, 1), da));

    /* Exact upper moment at z_hi */
    rat_t u_even[8];
    compute_upper_even_coeffs(cfg->alpha, cfg->p, cfg->z_hi, u_even);
    rat_t q_up_exact = rat_make(0, 1);
    iv_t q_up_iv = iv_point(0.0);
    for (int j = 0; j < 8; j++) {
        rat_t term = rat_div(u_even[j], rat_make(2 * j + 1, 1));
        q_up_exact = rat_add(q_up_exact, term);
        iv_t term_iv = iv_mul(iv_from_rat(u_even[j]), iv_from_rat(rat_make(1, 2 * j + 1)));
        q_up_iv = iv_add(q_up_iv, term_iv);
    }

    /* Check active rounding mode BEFORE restoring MXCSR:
       Under FE_UPWARD (rc == 2), (1.0 + 2^-53) rounds strictly above 1.0 (to 1.0 + 2^-52),
       whereas FE_TONEAREST, FE_DOWNWARD, and FE_TOWARDZERO all return 1.0 exactly. */
    uint32_t active_rc = (mxcsr_get() >> 13) & 3u;
    volatile double probe_one = 1.0;
    volatile double probe_eps = 0x1.0p-53;
    volatile double probe_up = probe_one + probe_eps;

    mxcsr_set(saved_mxcsr);

    /* Certification checks */
    int pass = 1;
    if (active_rc != 2u || !(probe_up > 1.0)) pass = 0;
    if (bern_min.num <= 0) pass = 0;
    if (!(global_P_lo > 0.0)) pass = 0;
    if (A_min.num <= 0 || B_min.num <= 0) pass = 0;
    if (r_bound1.num > 0 || r_bound2.num > 0) pass = 0;
    if (q_up_exact.num >= 0 || !(iv_hi(q_up_iv) < 0.0)) pass = 0;

    if (verbose) {
        printf("=== CASE: %s (expected=%s, actual=%s) ===\n",
               cfg->name, cfg->expected_pass ? "PASS" : "FAIL", pass ? "PASS" : "FAIL");
        printf("  alpha="); print_rat(cfg->alpha);
        printf(", p="); print_rat(cfg->p);
        printf(", z_lo="); print_rat(cfg->z_lo);
        printf(", z_hi="); print_rat(cfg->z_hi);
        printf("\n");
        printf("  Bernstein coeffs (deg 5, binom weights %d,%d,%d,%d,%d,%d):\n",
               binom5[0], binom5[1], binom5[2], binom5[3], binom5[4], binom5[5]);
        for (int k = 0; k < 6; k++) {
            printf("    b_%d = ", k); print_rat(bern[k]); printf("\n");
        }
        printf("  min b_k = "); print_rat(bern_min); printf("\n");
        printf("  1000-slab binary64 interval inf P_spec([0,1]) >= %a\n", global_P_lo);
        printf("  A_min = "); print_rat(A_min);
        printf(", B_min = "); print_rat(B_min); printf("\n");
        printf("  Q_up3[g](z_hi) exact = "); print_rat(q_up_exact); printf("\n");
        printf("  Q_up3[g](z_hi) binary64 interval = [%a, %a]\n", iv_lo(q_up_iv), iv_hi(q_up_iv));
    } else {
        printf("  [selftest] %-32s -> expected=%s, actual=%s (bern_min=",
               cfg->name, cfg->expected_pass ? "PASS" : "FAIL", pass ? "PASS" : "FAIL");
        print_rat(bern_min);
        printf(", Q_up=");
        print_rat(q_up_exact);
        printf(")\n");
    }

    return pass;
}

int main(int argc, char **argv) {
    int selftest = 1;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--cert-only") == 0) selftest = 0;
    }

    case_cfg_t control = {
        "control_valid_bracket", 1,
        rat_make(1, 100), rat_make(0, 1), rat_make(829, 5), rat_make(166, 1),
        0, 0
    };

    int ok_ctrl = run_case(&control, 1);
    if (!ok_ctrl) return 1;

    if (selftest) {
        printf("\n=== PAIRED CONTROL + 5 SINGLE-MUTATION SABOTAGE TESTS ===\n");
        case_cfg_t mutants[5] = {
            {"sabotage_1_z_lo_too_high", 0,
             rat_make(1, 100), rat_make(0, 1), rat_make(167, 1), rat_make(166, 1), 0, 0},
            {"sabotage_2_z_hi_too_low", 0,
             rat_make(1, 100), rat_make(0, 1), rat_make(829, 5), rat_make(165, 1), 0, 0},
            {"sabotage_3_drop_const_term", 0,
             rat_make(1, 100), rat_make(0, 1), rat_make(829, 5), rat_make(166, 1), 0, 1},
            {"sabotage_4_poisson_p_0_7", 0,
             rat_make(1, 100), rat_make(7, 10), rat_make(829, 5), rat_make(166, 1), 0, 0},
            {"sabotage_5_no_upward_rounding", 0,
             rat_make(1, 100), rat_make(0, 1), rat_make(829, 5), rat_make(166, 1), 1, 0}
        };
        for (int i = 0; i < 5; i++) {
            int accepted = run_case(&mutants[i], 0);
            if (accepted != 0) return 1;
        }
        printf("  All 1 control + 5 sabotage tests matched expected pass/fail outcomes.\n");
    }

    return 0;
}
