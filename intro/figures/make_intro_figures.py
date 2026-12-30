#!/usr/bin/env python3
"""Generate companion introduction figure for the 2D hydroelastic flexural-gravity waveguide."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PAPER_DIR = HERE.parent.parent
DATA_PATH = PAPER_DIR / "results" / "verified_data.json"

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.3,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def main():
    data = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0))

    # Panel (a): Floating thinned ice lead over 2D deep water
    xs = np.linspace(-4.0, 4.0, 400)
    alpha = 0.35
    h = 1.0 - alpha / np.cosh(xs) ** 2
    y_top = 0.5 * h
    y_bot = -0.5 * h

    # Deep water shading below sheet (translucent fills <= 0.35)
    ax1.axhspan(-1.35, 0.0, color="#dbeafe", alpha=0.32, zorder=0)
    ax1.fill_between(xs, y_bot, y_top, color="#0d9488", alpha=0.28, edgecolor="#0f766e", linewidth=1.4, label=r"Ice sheet $h(x) = 1 - \alpha\,\mathrm{sech}^2 x$")
    ax1.plot(xs, 0.5 * np.ones_like(xs), color="#64748b", linestyle="--", linewidth=1.0, label=r"Uniform thickness $h = 1$")
    ax1.plot(xs, -0.5 * np.ones_like(xs), color="#64748b", linestyle="--", linewidth=1.0)
    ax1.annotate(r"Thinned lead ($D = h^3$)", xy=(0.0, 0.325), xytext=(1.1, 0.72),
                 arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.1, shrinkB=0), fontsize=8.8, color="#0f766e")
    ax1.text(0.0, -1.02, r"2D Deep Water ($(\partial_x^2 + \partial_\zeta^2 - k^2)\phi = 0$, $\mathcal{K}_z^{-1} = (-\partial_x^2 + z)^{-1/2}$)",
             ha="center", fontsize=8.0, color="#1e3a8a")
    ax1.set_xlabel(r"Cross-lead coordinate $x$")
    ax1.set_ylabel(r"Vertical coordinate")
    ax1.set_title(r"(a) Floating elastic ice lead ($\alpha = 0.35$)")
    ax1.set_xlim(-4.0, 4.0)
    ax1.set_ylim(-1.30, 0.98)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=8.0)

    # Panel (b): Two-term odd-mode cutoff intercept & scalar rational bracket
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
        ax2.plot([0.0] + alphas, [intercept] + shifts, color=col, linewidth=1.5)
        ax2.plot(alphas, shifts, color=col, marker=mk, markersize=5.2, linestyle="None", label=lbl)
        ax2.plot([0.0], [intercept], color=col, marker="*", markersize=9.0, linestyle="None")

    b_lo = 165.8 - 500.0 / 3.0
    b_hi = 166.0 - 500.0 / 3.0
    ax2.plot([0.01, 0.01], [b_lo, b_hi], color="#d97706", linewidth=3.4, solid_capstyle="butt", zorder=5,
             label=r"Certified $[165.8, 166]$ ($\alpha = 0.01, p = 0$)")
    ax2.set_xlabel(r"Lead thinning depth $\alpha$")
    ax2.set_ylabel(r"$k_1^2(\alpha, p, 0) - 5/(3\alpha)$")
    ax2.set_title(r"(b) Odd cutoff shift and scalar bracket")
    ax2.set_xlim(-0.006, 0.108)
    ax2.set_ylim(-3.85, -0.45)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=8.0)
    ax2.grid(True, alpha=0.25, linestyle=":")

    fig.tight_layout(w_pad=2.5)
    fig.savefig(HERE / "fig1_hydroelastic_intro.pdf")
    plt.close(fig)
    print("Generated intro/figures/fig1_hydroelastic_intro.pdf")


if __name__ == "__main__":
    main()
