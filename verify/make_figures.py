#!/usr/bin/env python3
"""
Generate 2 publication-grade 300-DPI figures for paper/main.tex:
  1. paper/fig_bounds.pdf
  2. paper/fig_depolarizing.pdf
"""

import pathlib
import numpy as np
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PAPER_DIR = pathlib.Path(__file__).resolve().parents[1] / "paper"
PAPER_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.8,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.linewidth": 0.9,
})


def C_LO(r):
    r = mp.mpf(float(r))
    return float(
        (mp.loggamma(r + mp.mpf("0.5")) - mp.mpf("0.5") * mp.log(mp.pi) + r * (mp.euler + 2 * mp.log(2)))
        / abs(r - 1)
    )


def L_low(r):
    r = mp.mpf(float(r))
    return float((mp.loggamma(r + 1) + r * mp.euler) / (r - 1))


def make_fig_bounds():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.9), dpi=300)

    rs = np.geomspace(1.12, 100.0, 260)
    c_vals = [C_LO(r) for r in rs]
    l_vals = [L_low(r) for r in rs]

    ax1.plot(rs, c_vals, color="#1b4f72", lw=2.1, label=r"Universal upper bound $C_{\mathrm{LO}}(r)$")
    ax1.plot(rs, l_vals, color="#b03a2e", lw=2.0, ls="--", label=r"Explicit witness $L(r)$ ($\mathcal{E}_{D,M}$)")
    ax1.fill_between(rs, l_vals, c_vals, color="#aed6f1", alpha=0.28, label=r"Gap $\to 2\ln 2$ as $r\to\infty$")
    ax1.set_xscale("log")
    ax1.set_xlim(1.12, 100.0)
    ax1.set_ylim(0, 14.5)
    ax1.set_xlabel(r"R\'enyi order $r$ (log scale)")
    ax1.set_ylabel(r"Non-asymptotic gap bound (nats)")
    ax1.set_title(r"(a) Universal Bound $C_{\mathrm{LO}}(r)$ vs. Witness $L(r)$")
    ax1.grid(True, which="both", ls=":", lw=0.6, alpha=0.6)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92)

    rs2 = np.geomspace(1.01, 1000.0, 300)
    ratios = [C_LO(r) / L_low(r) for r in rs2]
    res_ratio = float((mp.euler + mp.log(2)) / mp.euler)

    ax2.plot(rs2, ratios, color="#196f3d", lw=2.1, label=r"Ratio $C_{\mathrm{LO}}(r) / L(r)$")
    ax2.axhline(1.0, color="#424949", lw=1.1, ls=":", label=r"Asymptotic optimum $1$ ($r\to\infty$)")
    ax2.axhline(res_ratio, color="#7d3c98", lw=1.1, ls="-.",
                label=r"Pole residue ratio $(\gamma+\ln 2)/\gamma \approx 2.201$")
    ax2.set_xscale("log")
    ax2.set_xlim(1.01, 1000.0)
    ax2.set_ylim(0.9, 2.38)
    ax2.set_xlabel(r"R\'enyi order $r$ (log scale)")
    ax2.set_ylabel(r"Tightness ratio $C_{\mathrm{LO}}(r)/L(r)$")
    ax2.set_title(r"(b) Sharpness Across All $r \in (1, \infty)$")
    ax2.grid(True, which="both", ls=":", lw=0.6, alpha=0.6)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    out = PAPER_DIR / "fig_bounds.pdf"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def make_fig_depolarizing():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.9), dpi=300)

    lams = np.linspace(0.0, 1.0, 500)
    specs = [
        (2, "#1b4f72", "-", r"$r = 2$ ($\lambda_2 = 1/\sqrt{3}$)"),
        (3, "#196f3d", "--", r"$r = 3$ ($\lambda_3 = 1/2$)"),
        (4, "#b9770e", "-.", r"$r = 4$ ($\lambda_4 \approx 0.458$)"),
        (10, "#7d3c98", ":", r"$r = 10$ ($\lambda_{10} \approx 0.381$)"),
    ]
    for r, col, ls, lab in specs:
        vals = np.minimum(
            1.0,
            (2.0 * r - np.log2((1.0 + 3.0 * lams) ** r + 3.0 * (1.0 - lams) ** r)) / (r - 1.0),
        )
        ax1.plot(lams, vals, color=col, ls=ls, lw=2.0, label=lab)
    vals_inf = np.where(lams <= 1.0 / 3.0, 1.0, 2.0 - np.log2(1.0 + 3.0 * lams))
    ax1.plot(lams, vals_inf, color="#b03a2e", lw=1.8, alpha=0.9, label=r"$r \to \infty$ ($\lambda_\infty = 1/3$)")

    ax1.axvline(1.0 / 3.0, color="#616a6b", lw=0.9, ls=":")
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(-0.02, 1.06)
    ax1.set_xlabel(r"Depolarizing parameter $\lambda$")
    ax1.set_ylabel(r"$\overline{S}_r^{\mathrm{reg}}(\Delta_\lambda) = \beta_r^{\mathrm{reg}}(\Delta_\lambda)$ (bits)")
    ax1.set_title(r"(a) Exact Regularized Entropy Across All $\lambda \in [0, 1]$")
    ax1.grid(True, ls=":", lw=0.6, alpha=0.6)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=8.4)

    r_list = [2, 3, 4, 10, 100]
    c_vals, d_vals = [], []
    for r in r_list:
        f_c = lambda l: ((1 + 3 * l) / 2) ** r + 3 * ((1 - l) / 2) ** r - 2
        c_r = float(mp.findroot(f_c, (mp.mpf("0.33"), mp.mpf("0.7")), solver="bisect"))
        f_d = lambda l: (((1 + 3 * l) / 2) ** r + 3 * ((1 - l) / 2) ** r) / (2**r) - (l + (1 - l) / mp.sqrt(2)) / mp.sqrt(2)
        d_r = float(mp.findroot(f_d, (mp.mpf("0.6"), mp.mpf("0.9999")), solver="bisect"))
        c_vals.append(c_r)
        d_vals.append(d_r)

    y_pos = np.arange(len(r_list))
    ax2.barh(y_pos, c_vals, left=0.0, height=0.52, color="#85c1e9", edgecolor="#1b4f72", lw=0.8,
             label=r"King and Moser $[0, c_r] \cup [d_r, 1]$")
    ax2.barh(y_pos, [1.0 - d for d in d_vals], left=d_vals, height=0.52, color="#85c1e9", edgecolor="#1b4f72", lw=0.8)
    ax2.barh(y_pos, [d - c for c, d in zip(c_vals, d_vals)], left=c_vals, height=0.52,
             color="#e74c3c", alpha=0.78, edgecolor="#78281f", lw=0.9,
             label=r"Formerly open gap $(c_r, d_r)$ (now closed)")
    ax2.axvline(1.0 / 3.0, color="#2c3e50", lw=1.0, ls=":", label=r"EB threshold $\lambda = 1/3$")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([f"$r = {r}$" for r in r_list])
    ax2.set_xlim(0.0, 1.0)
    ax2.set_xlabel(r"Depolarizing parameter $\lambda$")
    ax2.set_title(r"(b) Closure of King and Moser Table 1 Gaps $(c_r, d_r)$")
    ax2.grid(True, axis="x", ls=":", lw=0.6, alpha=0.6)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=8.0)

    fig.tight_layout()
    out = PAPER_DIR / "fig_depolarizing.pdf"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    make_fig_bounds()
    make_fig_depolarizing()
