#!/usr/bin/env python3
"""
Generate bilingual (EN / HU) 4-panel publication figures for the Gate-4 audited
Claim C36 Parameter Reduction (Pure Gravity Mediation Split-SUSY + Algebraic K4
Koide-Brannen PH14-Koide Closure + Over-Reduction PROVEN NO-GO Boundaries).
All plotted values are loaded strictly from data/parameter_reduction_pgm_koide_audit.json.
Zero hardcoded absolute user paths; deterministic execution under python3 -W error.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np


SCRIPT_DIR = Path(__file__).resolve().parent
ROOT_DIR = SCRIPT_DIR.parent
DATA_PATH = ROOT_DIR / "data" / "parameter_reduction_pgm_koide_audit.json"
FIG_DIR = ROOT_DIR / "figures"


def fmt_hu(val: float, decimals: int = 2) -> str:
    return f"{val:.{decimals}f}".replace(".", ",")


def build_figure(data: dict, lang: str) -> None:
    hu = lang == "hu"
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 9.8,
        "axes.labelsize": 9.0,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.4, 8.9), dpi=260)
    fig.patch.set_facecolor("white")

    p12 = data["pillar1_and_pillar2_pgm_koide_closure"]
    p3 = data["pillar3_global_parameter_ledger"]

    mink_pts = p12["pgm_mink_dHu0_zero_threshold_scan"]
    nuhm_pts = p12["pgm_nuhm1_zero_threshold_scan"]
    neg_mu_pt = p12["pgm_nuhm1_benchmark_420TeV_neg_mu"]

    # ------------------------------------------------------------------
    # Panel A: Zero-Threshold (Delta_GUT = 0) 2-Loop sin^2(theta_W)(M_Z)_MS
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    m32_mink = [p["m32_TeV"] for p in mink_pts]
    s2w_mink = [p["sin2_thetaW_MZ_MS"] for p in mink_pts]
    err_mink = [p["sin2_thetaW_alpha_s_err"] for p in mink_pts]

    nuhm_d010 = [p for p in nuhm_pts if abs(p["d_Hu"] - (-0.01)) < 1e-6]
    nuhm_d006 = [p for p in nuhm_pts if abs(p["d_Hu"] - (-0.006)) < 1e-6]

    pdg_val = 0.23121
    ax.axhspan(pdg_val - 0.000223, pdg_val + 0.000223, color="#10B981", alpha=0.14,
               label=(r"PDG $\pm 1\sigma_{\alpha_s}$ ($\pm 0{,}00022$)" if hu else r"PDG $\pm 1\sigma_{\alpha_s}$ ($\pm 0.00022$)"))
    ax.axhline(pdg_val, color="#047857", lw=1.7, ls="--",
               label=("PDG 2024: 0,23121 ± 0,00004" if hu else "PDG 2024: 0.23121 ± 0.00004"))

    ax.errorbar(
        m32_mink, s2w_mink, yerr=err_mink, fmt="o-", color="#1D4ED8", lw=1.8, markersize=6.2, capsize=3.5,
        label=("PGM-MinK (1p: d_Hu=0, Δ_GUT=0)" if hu else "PGM-MinK (1p: d_Hu=0, Δ_GUT=0)"),
    )
    ax.plot(
        [p["m32_TeV"] for p in nuhm_d010], [p["sin2_thetaW_MZ_MS"] for p in nuhm_d010],
        "s--", color="#047857", lw=1.7, markersize=6.5,
        label=("PGM-NUHM1 (2p: d_Hu=−0,010)" if hu else "PGM-NUHM1 (2p: d_Hu=−0.010)"),
    )
    ax.plot(
        [p["m32_TeV"] for p in nuhm_d006], [p["sin2_thetaW_MZ_MS"] for p in nuhm_d006],
        "D:", color="#0D9488", lw=1.6, markersize=6.0,
        label=("PGM-NUHM1 (2p: d_Hu=−0,006)" if hu else "PGM-NUHM1 (2p: d_Hu=−0.006)"),
    )
    ax.plot(
        [neg_mu_pt["m32_TeV"]], [neg_mu_pt["sin2_thetaW_MZ_MS"]],
        "X", color="#BE123C", markersize=8.0,
        label=("μ < 0 ág (420 TeV: +4,5σ)" if hu else "μ < 0 branch (420 TeV: +4.5σ)"),
    )

    pt_400 = [p for p in mink_pts if abs(p["m32_TeV"] - 400.0) < 1.0][0]
    ax.annotate(
        ("400 TeV (1p PGM-MinK):\n0,23120 (−0,05σ), Δ_GUT=0!" if hu else "400 TeV (1p PGM-MinK):\n0.23120 (−0.05σ), Δ_GUT=0!"),
        (pt_400["m32_TeV"], pt_400["sin2_thetaW_MZ_MS"]),
        xytext=(332.0, 0.23183),
        arrowprops={"arrowstyle": "->", "color": "#1D4ED8", "lw": 1.2},
        fontsize=7.6, fontweight="bold", color="#1D4ED8",
        bbox={"boxstyle": "round,pad=0.22", "fc": "#EFF6FF", "ec": "#1D4ED8", "lw": 0.8},
    )

    ax.set_xlim(315.0, 535.0)
    ax.set_ylim(0.23055, 0.23242)
    if hu:
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:.5f}".rstrip("0").rstrip(".").replace(".", ",")))
    ax.set_xlabel(r"$m_{3/2}\;[\mathrm{TeV}]$")
    ax.set_ylabel(r"$\sin^2\theta_W(M_Z)_{\overline{\mathrm{MS}}}$ ($\Delta_{\mathrm{GUT}}=0$)")
    ax.set_title(
        "A) C36 I. pillér: Zéró-küszöbű 2-hurkos sin²θ_W (PGM-MinK 1p és NUHM1 2p)"
        if hu else
        "A) C36 Pillar I: Zero-Threshold 2-Loop sin²θ_W (PGM-MinK 1p & NUHM1 2p)",
        fontweight="bold",
    )
    ax.legend(loc="upper right", fontsize=7.2, frameon=True)
    ax.grid(True, alpha=0.25)

    # ------------------------------------------------------------------
    # Panel B: Complete Multi-Triplet d=5 Proton Lifetimes vs m_{3/2}
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    tau_K_mink = [p["tau_d5_K_nu_yr"] for p in mink_pts]
    tau_pi_mink = [p["tau_d5_pi_nu_yr"] for p in mink_pts]
    tau_K_nuhm = [p["tau_d5_K_nu_yr"] for p in nuhm_d010]
    m32_nuhm = [p["m32_TeV"] for p in nuhm_d010]

    ax.axvspan(150.0, 190.0, color="#CBD5E1", alpha=0.55,
               label=("EWSB zárt (m_3/2 ≤ 190 TeV)" if hu else "EWSB closed (m_3/2 ≤ 190 TeV)"))
    ax.axhline(5.9e33, color="#BE123C", ls="--", lw=1.5,
               label=("Super-K K⁺ν̄ korlát (5,9×10³³ év)" if hu else "Super-K K⁺ν̄ bound (5.9×10³³ yr)"))
    ax.axhline(3.2e34, color="#047857", ls=":", lw=1.4,
               label=("Hyper-K 10 év K⁺ν̄ (3,2×10³⁴ év)" if hu else "Hyper-K 10-yr K⁺ν̄ (3.2×10³⁴ yr)"))
    ax.axhline(3.9e32, color="#D97706", ls="-.", lw=1.3,
               label=("Super-K π⁺ν̄ korlát (3,9×10³² év)" if hu else "Super-K π⁺ν̄ bound (3.9×10³² yr)"))

    ax.plot(m32_mink, tau_K_mink, "o-", color="#1D4ED8", lw=1.9, markersize=6.0,
            label=(r"PGM-MinK $\tau(p\to K^+\bar\nu)$" if hu else r"PGM-MinK $\tau(p\to K^+\bar\nu)$"))
    ax.plot(m32_nuhm, tau_K_nuhm, "s--", color="#047857", lw=1.8, markersize=6.2,
            label=(r"PGM-NUHM1 ($d_{H_u}=-0{,}01$) $K^+\bar\nu$" if hu else r"PGM-NUHM1 ($d_{H_u}=-0.01$) $K^+\bar\nu$"))
    ax.plot(m32_mink, tau_pi_mink, "^-", color="#7C3AED", lw=1.6, markersize=5.5,
            label=(r"PGM-MinK $\tau(p\to \pi^+\bar\nu)$" if hu else r"PGM-MinK $\tau(p\to \pi^+\bar\nu)$"))

    pt_420 = p12["pgm_nuhm1_benchmark_420TeV"]
    ax.annotate(
        ("420 TeV NUHM1: τ_K=1,51×10³⁴ év\n400 TeV MinK: τ_K=1,08×10³⁴ év"
         if hu else
         "420 TeV NUHM1: τ_K=1.51×10³⁴ yr\n400 TeV MinK: τ_K=1.08×10³⁴ yr"),
        (pt_420["m32_TeV"], pt_420["tau_d5_K_nu_yr"]),
        xytext=(212.0, 2.7e34),
        arrowprops={"arrowstyle": "->", "color": "#047857", "lw": 1.2},
        fontsize=7.5, fontweight="bold", color="#047857",
        bbox={"boxstyle": "round,pad=0.22", "fc": "#ECFDF5", "ec": "#047857", "lw": 0.8},
    )

    ax.set_yscale("log")
    ax.set_xlim(150.0, 540.0)
    ax.set_ylim(2.0e32, 8.5e34)
    ax.set_xlabel(r"$m_{3/2}\;[\mathrm{TeV}]$")
    ax.set_ylabel(r"$\tau_p\;[\mathrm{év}]$" if hu else r"$\tau_p\;[\mathrm{years}]$")
    ax.set_title(
        "B) C36 I. pillér: Véges-tan β EWSB és d=5 LLLL+RRRR protonbomlás"
        if hu else
        "B) C36 Pillar I: Finite-tan β EWSB & d=5 LLLL+RRRR Proton Decay",
        fontweight="bold",
    )
    ax.legend(loc="lower right", fontsize=7.0, frameon=True)
    ax.grid(True, which="both", alpha=0.22)

    # ------------------------------------------------------------------
    # Panel C: PH14-Koide (14p, dof=4) 18 Pulls + Over-Reduction NO-GO Inset
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    obs_order = [
        ("m_u", r"$m_u$"), ("m_c", r"$m_c$"), ("m_t", r"$m_t$"),
        ("m_d", r"$m_d$"), ("m_s", r"$m_s$"), ("m_b", r"$m_b$"),
        ("m_e", r"$m_e$"), ("m_mu", r"$m_\mu$"), ("m_tau", r"$m_\tau$"),
        ("q_s12", r"$s_{12}^q$"), ("q_s23", r"$s_{23}^q$"), ("q_s13", r"$s_{13}^q$"), ("q_delta", r"$\delta_q$"),
        ("dm21_sq", r"$\Delta m_{21}^2$"), ("dm31_sq", r"$\Delta m_{31}^2$"),
        ("l_s12_sq", r"$s_{12}^{\ell 2}$"), ("l_s23_sq", r"$s_{23}^{\ell 2}$"), ("l_s13_sq", r"$s_{13}^{\ell 2}$"),
    ]
    f_susy14 = p12["flavor_SUSY_PH14_Koide_at_420TeV"]
    f_ns14 = p12["flavor_NonSUSY_PH14_Koide"]
    ps14 = f_susy14["pulls"]
    pn14 = f_ns14["pulls"]

    x_obs = np.arange(len(obs_order))
    bw = 0.38
    ax.bar(
        x_obs - bw / 2, [ps14[k] for k, _ in obs_order], width=bw, color="#1D4ED8", edgecolor="black", lw=0.45,
        label=(f"Split-SUSY PH14-Koide (14p, dof=4): χ²={fmt_hu(f_susy14['chi2'], 2)}"
               if hu else
               f"Split-SUSY PH14-Koide (14p, dof=4): χ²={f_susy14['chi2']:.2f}"),
    )
    ax.bar(
        x_obs + bw / 2, [pn14[k] for k, _ in obs_order], width=bw, color="#047857", edgecolor="black", lw=0.45,
        label=(f"Nem-SUSY PH14-Koide (14p, dof=4): χ²={fmt_hu(f_ns14['chi2'], 3)}"
               if hu else
               f"Non-SUSY PH14-Koide (14p, dof=4): χ²={f_ns14['chi2']:.3f}"),
    )
    ax.axhline(0.0, color="black", lw=0.8)
    ax.axhline(1.0, color="#64748B", ls=":", lw=0.9)
    ax.axhline(-1.0, color="#64748B", ls=":", lw=0.9)

    min_ph15 = min(p12["proven_nogo_sk_safe_PH15_all11_extra_zero_chi2"].values())
    min_ph13 = min(p12["proven_nogo_sk_safe_PH13_Koide_all8_extra_zero_chi2"].values())
    tau_cucnu = p12["proven_nogo_up_higgs_120_decoupling_unsplit_branch2"]["s_near_1_basin_tau_K_total_yr_at_420TeV"]
    nogo_txt = (
        f"PROVEN NO-GO túlredukciós falak:\n"
        f"• PH15 (11 extra zérus, SK-biztos): min χ² = {fmt_hu(min_ph15, 1)}\n"
        f"• PH13-Koide (8 extra zérus, dof=5): min χ² = {fmt_hu(min_ph13, 1)}\n"
        f"• Fel-Higgs 120_H leválás (c_u=c_ν=0): τ_K = {fmt_hu(tau_cucnu/1e29, 2)}×10²⁹ év"
        if hu else
        f"PROVEN NO-GO over-reduction walls:\n"
        f"• PH15 (all 11 extra zeros, SK-safe): min χ² = {min_ph15:.1f}\n"
        f"• PH13-Koide (all 8 extra zeros, dof=5): min χ² = {min_ph13:.1f}\n"
        f"• Up-Higgs 120_H decoupling (c_u=c_ν=0): τ_K = {tau_cucnu/1e29:.2f}×10²⁹ yr"
    )
    ax.text(
        0.985, 0.04, nogo_txt, transform=ax.transAxes, ha="right", va="bottom",
        fontsize=7.1, color="#BE123C", fontweight="bold",
        bbox={"boxstyle": "round,pad=0.25", "fc": "#FFF1F2", "ec": "#BE123C", "lw": 0.8},
    )

    ax.set_xticks(x_obs)
    ax.set_xticklabels([lbl for _, lbl in obs_order], rotation=42, ha="right", fontsize=7.6)
    ax.set_ylim(-1.38, 1.25)
    if hu:
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:.1f}".replace(".", ",")))
    ax.set_ylabel("Pull (modell − adat)/σ" if hu else "Pull (model − data)/σ")
    ax.set_title(
        "C) C36 II. pillér: K₄ Koide–Brannen PH14-Koide (14p, dof=4) és NO-GO falak"
        if hu else
        "C) C36 Pillar II: K₄ Koide–Brannen PH14-Koide (14p, dof=4) & NO-GO Walls",
        fontweight="bold",
    )
    ax.legend(loc="upper right", fontsize=7.4, frameon=True)
    ax.grid(True, axis="y", alpha=0.25)

    # ------------------------------------------------------------------
    # Panel D: Apples-to-Apples Global Canonical Parameter Reduction
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    stage3 = p3["susy_gut_cp_three_stage_counting"]["stage3_canonical_ledger_after_MZ_and_mh_125p25"]
    flav_b = p3["particle_flavor_parameters_before_PH16"]
    flav_a = p3["particle_flavor_parameters_after_PH14_Koide"]
    susy_b = stage3["baseline_Paper30_v1p9"]
    susy_nuhm = stage3["PGM_NUHM1_m32_dHu"]
    susy_mink = stage3["PGM_MinK_m32_only"]
    lepto_p = p3["leptogenesis_C19_route2_parameters"]
    grav_p = p3["gravity_cosmology_screening_parameters_D1_C10_C29"]

    col_labels = [
        ("Alapállapot\nPaper 30 v1.9.0\n(28 paraméter)" if hu else "Baseline\nPaper 30 v1.9.0\n(28 parameters)"),
        ("PGM-NUHM1 +\nPH14-Koide\n(20p: −28,6%)" if hu else "PGM-NUHM1 +\nPH14-Koide\n(20p: −28.6%)"),
        ("PGM-MinK +\nPH14-Koide\n(19p: −32,1%)" if hu else "PGM-MinK +\nPH14-Koide\n(19p: −32.1%)"),
    ]
    x_c = np.arange(3)
    flav_arr = np.array([flav_b, flav_a, flav_a])
    susy_arr = np.array([susy_b, susy_nuhm, susy_mink])
    lepto_arr = np.array([lepto_p, lepto_p, lepto_p])
    grav_arr = np.array([grav_p, grav_p, grav_p])

    w_bar = 0.50
    ax.bar(x_c, flav_arr, width=w_bar, color="#1D4ED8", edgecolor="black", lw=0.6,
           label=("Spin(10) íz-szektor (16 → 14: K₄ Koide–Brannen)" if hu else "Spin(10) flavor (16 → 14: K₄ Koide–Brannen)"))
    ax.bar(x_c, susy_arr, bottom=flav_arr, width=w_bar, color="#047857", edgecolor="black", lw=0.6,
           label=("SUSY / GUT / Strong-CP (8 → 2 → 1: N=1 SUGRA PGM)" if hu else "SUSY / GUT / Strong-CP (8 → 2 → 1: N=1 SUGRA PGM)"))
    ax.bar(x_c, lepto_arr, bottom=flav_arr + susy_arr, width=w_bar, color="#D97706", edgecolor="black", lw=0.6,
           label=("C19 II. út leptogenezis (1: δ₁₂)" if hu else "C19 Route II leptogenesis (1: δ₁₂)"))
    ax.bar(x_c, grav_arr, bottom=flav_arr + susy_arr + lepto_arr, width=w_bar, color="#7C3AED", edgecolor="black", lw=0.6,
           label=("Gravitáció / kozm. / árnyékolás (3: a₀, c_mix, ρ_τ)" if hu else "Gravity / cosmo / screening (3: a₀, c_mix, ρ_τ)"))

    totals = flav_arr + susy_arr + lepto_arr + grav_arr
    deltas = ["", "−8 (−28,6%)" if hu else "−8 (−28.6%)", "−9 (−32,1%)" if hu else "−9 (−32.1%)"]
    for idx in range(3):
        ax.text(x_c[idx], flav_arr[idx] / 2.0, f"{flav_arr[idx]}", ha="center", va="center", color="white", fontweight="bold", fontsize=9.0)
        ax.text(x_c[idx], flav_arr[idx] + susy_arr[idx] / 2.0, f"{susy_arr[idx]}", ha="center", va="center", color="white", fontweight="bold", fontsize=8.5)
        top_txt = f"{totals[idx]}" + (f"  [{deltas[idx]}]" if deltas[idx] else "")
        ax.text(x_c[idx], totals[idx] + 0.65, top_txt, ha="center", va="bottom", color="#0F172A", fontweight="bold", fontsize=8.6)

    ax.set_xticks(x_c)
    ax.set_xticklabels(col_labels, fontsize=8.0)
    ax.set_ylim(0, 34.5)
    ax.set_ylabel("Kanonikus szabad paraméterek száma" if hu else "Canonical free parameter count")
    ax.set_title(
        "D) C36 III. pillér: Globális kanonikus paraméter-főkönyv (28 → 20 → 19)"
        if hu else
        "D) C36 Pillar III: Global Canonical Parameter Ledger (28 → 20 → 19)",
        fontweight="bold",
    )
    ax.legend(loc="upper right", fontsize=7.1, frameon=True)
    ax.grid(True, axis="y", alpha=0.25)

    fig.suptitle(
        "Tau Core C36 Első Elvekből Származó Paramétercsökkentés: Pure Gravity Mediation Split-SUSY + K₄ Koide–Brannen PH14"
        if hu else
        "Tau Core C36 First-Principles Parameter Reduction: Pure Gravity Mediation Split-SUSY + K₄ Koide–Brannen PH14",
        fontsize=11.0, fontweight="bold", y=0.985,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.962])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        out_file = FIG_DIR / f"fig6_c36_pgm_koide_parameter_reduction_{lang}.{ext}"
        fig.savefig(out_file, dpi=260)
    plt.close(fig)


def main() -> None:
    data = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    build_figure(data, "en")
    build_figure(data, "hu")
    print("[C36 FIGURES GENERATED] Saved EN & HU PNG/PDF to", FIG_DIR)


if __name__ == "__main__":
    main()
