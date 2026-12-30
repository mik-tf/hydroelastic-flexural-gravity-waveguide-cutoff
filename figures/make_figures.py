#!/usr/bin/env python3
"""Generate publication-quality figures for the 2D hydroelastic flexural-gravity waveguide paper."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PAPER_DIR = HERE.parent
DATA_PATH = PAPER_DIR / "results" / "verified_data.json"

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.5,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def even_ratio(alpha, z_val, p_val=0.7, G_val=1.0, L=100.0, M=180):
    ns = np.arange(M) + 0.5
    xis = ns * np.pi / L
    Nq = 3 * M
    xs = np.linspace(0.0, L, Nq, endpoint=False) + 0.5 * L / Nq
    dx = L / Nq
    Phi = np.cos(np.outer(xis, xs)) * np.sqrt(1.0 / L)
    S_num = 1.0 / np.cosh(xs) ** 2
    D_num = (1.0 - alpha * S_num) ** 3
    factor = -(xis**2 + z_val)
    L_phi = factor[:, None] * Phi
    A_mat = 2.0 * dx * (L_phi * D_num[None, :]) @ L_phi.T + G_val * np.eye(M)
    if p_val != 0.0:
        T2 = 1.0 - S_num
        Spp = 4.0 * S_num - 6.0 * S_num**2
        Dpp_num = 6.0 * alpha**2 * (1.0 - alpha * S_num) * (4.0 * S_num**2 * T2) - 3.0 * alpha * (1.0 - alpha * S_num) ** 2 * Spp
        A_mat += p_val * z_val * (2.0 * dx * (Phi * Dpp_num[None, :]) @ Phi.T)
    om2_ess = (z_val**2 + G_val) * np.sqrt(z_val)
    inv_sqrt_B = np.power(xis**2 + z_val, 0.25)
    M_scaled = (inv_sqrt_B[:, None] * A_mat) * inv_sqrt_B[None, :]
    lam0 = float(np.linalg.eigvalsh(M_scaled)[0])
    return lam0 / om2_ess


def make_fig1(data):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))

    # Panel (a): Universal even trapping dispersion curves
    zs = np.array([1.0, 2.0, 4.0, 8.0, 14.0, 22.0, 32.0])
    styles = [
        (0.10, "#1f4e79", "-", "o", r"$\alpha = 0.10$"),
        (0.25, "#008080", "--", "s", r"$\alpha = 0.25$"),
        (0.50, "#c0504d", "-.", "^", r"$\alpha = 0.50$"),
        (0.75, "#7f3c8d", ":", "D", r"$\alpha = 0.75$"),
    ]
    for a_v, col, ls, mk, lbl in styles:
        vals = [even_ratio(a_v, zv, 0.7, 1.0) for zv in zs]
        ax1.plot(zs, vals, color=col, linestyle=ls, marker=mk, markersize=4.5, linewidth=1.6, label=lbl)
    ax1.axhline(1.0, color="#555555", linestyle="--", linewidth=1.0, label=r"Edge $\omega_0^2 / \omega_{\mathrm{ess}}^2 = 1$")
    ax1.set_xlabel(r"Longitudinal wavenumber squared $z = k^2$")
    ax1.set_ylabel(r"Normalized ground frequency $\omega_0^2 / \omega_{\mathrm{ess}}^2$")
    ax1.set_title(r"(a) Universal even trapping ($p = 0.7, G = 1$)")
    ax1.set_ylim(0.0, 1.18)
    ax1.set_xlim(0.0, 33.5)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, ncol=3, fontsize=7.8)
    ax1.grid(True, alpha=0.25, linestyle=":")

    # Panel (b): Two-term odd-mode cutoff law convergence
    rows = data["cutoff_table"]
    p_styles = [
        (0.0, "#1f4e79", "o", r"$p = 0.0$ (scalar limit)"),
        (0.7, "#008080", "s", r"$p = 0.7$ ($\nu = 0.3$)"),
        (1.3, "#c0504d", "^", r"$p = 1.3$ ($\nu = -0.3$)"),
    ]
    for p_v, col, mk, lbl in p_styles:
        sub = sorted([r for r in rows if abs(r["p"] - p_v) < 1e-9], key=lambda r: r["alpha"])
        alphas = [r["alpha"] for r in sub]
        shifts = [r["z1_minus_5_over_3a"] for r in sub]
        intercept = -(11.0 + 24.0 * p_v) / 15.0
        ax2.plot([0.0] + alphas, [intercept] + shifts, color=col, linewidth=1.5, linestyle="-")
        ax2.plot(alphas, shifts, color=col, marker=mk, markersize=5.5, linestyle="None", label=lbl)
        ax2.plot([0.0], [intercept], color=col, marker="*", markersize=9.5, linestyle="None")

    # Highlight certified bracket at alpha=0.01, p=0
    b_lo = 165.8 - 500.0 / 3.0
    b_hi = 166.0 - 500.0 / 3.0
    ax2.plot([0.01, 0.01], [b_lo, b_hi], color="#d97706", linewidth=3.5, solid_capstyle="butt", zorder=5,
             label=r"Certified $[165.8, 166]$ ($\alpha=0.01, p=0$)")
    ax2.set_xlabel(r"Lead thinning depth $\alpha$")
    ax2.set_ylabel(r"Subleading shift $k_1^2(\alpha, p, 0) - 5/(3\alpha)$")
    ax2.set_title(r"(b) Two-term odd-mode cutoff intercept $-(11 + 24p)/15$")
    ax2.set_xlim(-0.006, 0.108)
    ax2.set_ylim(-3.85, -0.45)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=8.0)
    ax2.grid(True, alpha=0.25, linestyle=":")

    fig.tight_layout(w_pad=2.5)
    fig.savefig(HERE / "fig1_even_dispersion_and_cutoff.pdf")
    plt.close(fig)


def make_fig2(data):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))

    # Panel (a): Degree-5 polynomial P_spec(S) and Bernstein weights at z=829/5
    # P_spec(S) = -693*S^5/39062500 + 5120097*S^4/1562500000 - 2614312717*S^3/15625000000
    #             + 115516919*S^2/625000000 - 2124969*S/6250000 + 1873/2500
    s_grid = np.linspace(0.0, 1.0, 400)
    p_vals = (
        (-693.0 / 39062500.0) * s_grid**5
        + (5120097.0 / 1562500000.0) * s_grid**4
        + (-2614312717.0 / 15625000000.0) * s_grid**3
        + (115516919.0 / 625000000.0) * s_grid**2
        + (-2124969.0 / 6250000.0) * s_grid
        + (1873.0 / 2500.0)
    )
    bern_nums = [eval(s) for s in data["bernstein_coeffs"]]
    bern_s = np.linspace(0.0, 1.0, 6)
    b_min = min(bern_nums)

    ax1.plot(s_grid, p_vals, color="#1f4e79", linewidth=2.0, label=r"$P_{\mathrm{spec}}(S)$ at $z = 829/5$")
    ax1.plot(bern_s, bern_nums, color="#008080", linestyle="--", marker="D", markersize=5.5, linewidth=1.2,
             label=r"Bernstein weights $b_0, \dots, b_5$")
    ax1.axhline(b_min, color="#d97706", linestyle="--", linewidth=1.5,
                label=rf"$\min_k b_k = b_5 \approx {b_min:.6f} > 0$")
    ax1.axhline(0.0, color="#666666", linewidth=0.8)
    ax1.set_xlabel(r"$S = \mathrm{sech}^2 x \in [0, 1]$")
    ax1.set_ylabel(r"Cleared residual $P_{\mathrm{spec}}(S)$")
    ax1.set_title(r"(a) Lower bound: degree-5 Bernstein positivity ($z = 165.8$)")
    ax1.set_xlim(-0.03, 1.03)
    ax1.set_ylim(-0.04, 0.84)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.2)
    ax1.grid(True, alpha=0.25, linestyle=":")

    # Panel (b): Upper-bound cumulative integral at z=166 and bracket inset
    coeffs_even = [
        1678940163137557 / 4052734375000,
        -10343659123957933 / 8105468750000,
        88321557932433 / 1621093750000,
        2482270507789 / 4052734375000,
        49399973683 / 8105468750000,
        -10866837691 / 8105468750000,
        -52311 / 12207031250,
        -441 / 24414062500,
    ]
    ys = np.linspace(0.0, 1.0, 400)
    cum_int = np.zeros_like(ys)
    for j, c in enumerate(coeffs_even):
        cum_int += (c / (2 * j + 1)) * ys ** (2 * j + 1)

    ax2.plot(ys, cum_int, color="#c0504d", linewidth=2.0,
             label=r"$\int_0^y q_{\mathrm{up},3}(t)\,dt$ ($z = 166$)")
    ax2.axhline(0.0, color="#666666", linewidth=0.9)
    q_end = cum_int[-1]
    y_max = float(np.max(cum_int))
    ax2.plot([1.0], [q_end], color="#c0504d", marker="o", markersize=6.5)
    ax2.annotate(rf"$Q_{{\mathrm{{up}},3}}[g](166) \approx {q_end:.4f} < 0$",
                 xy=(1.0, q_end), xytext=(0.30, -0.18 * y_max),
                 arrowprops=dict(arrowstyle="->", color="#c0504d", lw=1.1, shrinkB=0),
                 fontsize=8.5, color="#8b2522", fontweight="bold")
    ax2.set_xlabel(r"Transformed coordinate $y = \tanh x \in [0, 1]$")
    ax2.set_ylabel(r"Cumulative upper energy functional")
    ax2.set_title(r"(b) Upper bound: exact moment integration ($z = 166$)")
    ax2.set_xlim(-0.02, 1.05)
    ax2.set_ylim(-0.28 * y_max, 1.15 * y_max)
    ax2.grid(True, alpha=0.25, linestyle=":")

    # Small inset showing the certified bracket [165.8, 166.0] and numerical k_1^2
    ax_in = ax2.inset_axes([0.24, 0.21, 0.38, 0.32])
    ax_in.axvspan(165.8, 166.0, color="#fef3c7", alpha=0.35)
    ax_in.axvline(165.8, color="#1f4e79", linewidth=1.6)
    ax_in.axvline(166.0, color="#c0504d", linewidth=1.6)
    z_g0 = next(r["z1"] for r in data["g_table"] if abs(r["G"]) < 1e-9)
    ax_in.plot([z_g0], [0.42], color="#008080", marker="o", markersize=6)
    ax_in.text(165.90, 0.70, rf"$k_1^2 \approx {z_g0:.3f}$", ha="center", fontsize=7.6, color="#006666")
    ax_in.set_xlim(165.72, 166.08)
    ax_in.set_ylim(0.0, 1.0)
    ax_in.set_yticks([])
    ax_in.set_xticks([165.8, 165.9, 166.0])
    ax_in.tick_params(labelsize=7.5)
    ax_in.set_title(r"Bracket $(165.8, 166)$", fontsize=8.0)

    fig.tight_layout(w_pad=2.5)
    fig.savefig(HERE / "fig2_certified_bracket.pdf")
    plt.close(fig)


def main():
    data = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    make_fig1(data)
    make_fig2(data)
    print("Generated fig1_even_dispersion_and_cutoff.pdf and fig2_certified_bracket.pdf")


if __name__ == "__main__":
    main()
