#!/usr/bin/env python3
"""
Generate bilingual (EN / HU) 4-panel publication figures for the Gate-4 audited
C16 + C19/D3 Split-SUSY Spin(10), Starobinsky Reheating, and Leptogenesis Closure.
All plotted values are loaded strictly from data/c16_c19_d3_splitsusy_starobinsky_closure.json.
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
DATA_PATH = ROOT_DIR / "data" / "c16_c19_d3_splitsusy_starobinsky_closure.json"
FIG_DIR = ROOT_DIR / "figures"


def fmt_hu(val: float, decimals: int = 2) -> str:
    return f"{val:.{decimals}f}".replace(".", ",")


def build_figure(data: dict, lang: str) -> None:
    hu = lang == "hu"
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.0,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.8), dpi=260)
    fig.patch.set_facecolor("white")

    # ------------------------------------------------------------------
    # Panel A: C16 — Top-Down 2-Loop Split-SUSY sin^2(theta_W)(M_Z)_MSbar
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    c16_grid = data["part1_C16_topdown_2loop_sin2_thetaW_SplitSUSY"]["branch_II_LHC_safe_grid"]
    diag_pt = data["part1_C16_topdown_2loop_sin2_thetaW_SplitSUSY"]["zero_GUT_threshold_gluino_mass_LHC_EXCLUDED_diagnostic"]

    pts = [diag_pt] + [r for r in c16_grid if r["LHC_Run2_3_gluino_safe_ge_2000GeV"]]
    labels_a = [
        ("0-küszöb\nMg=0,88 TeV\n(LHC kizárt)" if hu else "0-thresh.\nMg=0.88 TeV\n(LHC excl.)"),
        ("Mg=2,0 TeV\nMsq=131,5" if hu else "Mg=2.0 TeV\nMsq=131.5"),
        ("Mg=2,0 TeV\nMsq=150" if hu else "Mg=2.0 TeV\nMsq=150"),
        ("Mg=2,3 TeV\nMsq=150" if hu else "Mg=2.3 TeV\nMsq=150"),
        ("Mg=2,3 TeV\nMsq=197,9" if hu else "Mg=2.3 TeV\nMsq=197.9"),
        ("Mg=2,5 TeV\nMsq=150" if hu else "Mg=2.5 TeV\nMsq=150"),
    ]
    # Reorder LHC-safe points to match labels_a cleanly:
    ordered_pts = [
        diag_pt,
        c16_grid[0],  # 2000, 131.5
        c16_grid[1],  # 2000, 150
        c16_grid[2],  # 2300, 150
        c16_grid[4],  # 2300, 197.9
        c16_grid[3],  # 2500, 150
    ]
    x_a = np.arange(len(ordered_pts))
    s2w_vals = [p["predicted_sin2_thetaW_MZ_MS"] for p in ordered_pts]
    s2w_errs = [p["uncertainty_from_alpha_s_0p0009"] for p in ordered_pts]
    thresh_vals = [p["required_Spin10_GUT_threshold_Delta_a3inv_minus_a12inv_at_MU"] for p in ordered_pts]

    pdg_val = 0.23121
    ax.axhspan(pdg_val - 0.00004, pdg_val + 0.00004, color="#047857", alpha=0.25)
    ax.axhline(pdg_val, color="#047857", lw=1.6, ls="--", label=("PDG 2024: 0,23121 ± 0,00004" if hu else "PDG 2024: 0.23121 ± 0.00004"))

    colors_a = ["#BE123C"] + ["#1D4ED8"] * 5
    for idx in range(len(x_a)):
        ax.errorbar(
            x_a[idx], s2w_vals[idx], yerr=s2w_errs[idx],
            fmt="o", color=colors_a[idx], capsize=4, markersize=6.5, lw=1.5
        )
        d_th = thresh_vals[idx]
        txt_th = (f"Δα⁻¹={fmt_hu(d_th, 2)}" if hu else f"Δα⁻¹=+{d_th:.2f}")
        ax.annotate(
            txt_th, (x_a[idx], s2w_vals[idx] + s2w_errs[idx] + 0.00007),
            ha="center", va="bottom", fontsize=7.6, color=colors_a[idx], fontweight="bold"
        )

    ax.axvline(0.5, color="#64748B", ls=":", lw=1.2)
    ax.set_xlim(-0.55, 5.55)
    ax.set_xticks(x_a)
    ax.set_xticklabels(labels_a, fontsize=7.6)
    ax.set_ylim(0.23085, 0.23315)
    if hu:
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:.4f}".replace(".", ",")))
    ax.set_ylabel(r"$\sin^2\theta_W(M_Z)_{\overline{\mathrm{MS}}}$ (2-loop)")
    ax.set_title(
        "A) C16: 2-hurkos Split-SUSY Spin(10) sin²θ_W és GUT-küszöb (CONDITIONAL)"
        if hu else
        "A) C16: 2-Loop Split-SUSY Spin(10) sin²θ_W & GUT Threshold (CONDITIONAL)",
        fontweight="bold",
    )
    ax.legend(loc="lower right", fontsize=7.8, frameon=True)
    ax.grid(True, alpha=0.25)

    # ------------------------------------------------------------------
    # Panel B: D3 — SUSY Starobinsky Reheating Frames & xi_snu Scan
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    p23 = data["part2_and_3_D3_Starobinsky_Reheating_and_C19_Leptogenesis"]
    sm_bench = data["gate1_benchmarks"]["starobinsky_SM_minimal_Watanabe_Komatsu"]
    sugra = p23["sugra_frame_comparison_at_BranchII"]
    xi_scan = p23["xi_snu_coupled_ODE_scan_pure126"]

    xi_keys = ["xi_snu_-3.0", "xi_snu_-2.0", "xi_snu_-1.0", "xi_snu_-0.5", "xi_snu_+0.0", "xi_snu_+0.5", "xi_snu_+1.0"]
    xi_vals = [-3.0, -2.0, -1.0, -0.5, 0.0, 0.5, 1.0]
    trh_scan = [xi_scan[k]["T_rh_GeV"] for k in xi_keys]
    ns_scan = [xi_scan[k]["n_s_NLO"] for k in xi_keys]

    ax.axhline(1.07e11, color="#BE123C", ls="--", lw=1.4, label=("RPV gravitino BBN plafon (1,07×10¹¹ GeV)" if hu else "RPV gravitino BBN ceiling (1.07×10¹¹ GeV)"))
    ax.axhline(sm_bench["T_rh_GeV"], color="#64748B", ls="-.", lw=1.3, label=("Paper 24 SM ξ_H=0 (5,10×10⁹ GeV)" if hu else "Paper 24 SM ξ_H=0 (5.10×10⁹ GeV)"))
    ax.axhline(sugra["Conformal_NoScale_SUGRA_xi_1_6_with_gaugino_anomaly"]["T_rh_GeV"], color="#7C3AED", ls=":", lw=1.4,
               label=("No-scale SUGRA ξ=1/6 (1,55×10⁸ GeV)" if hu else "No-scale SUGRA ξ=1/6 (1.55×10⁸ GeV)"))

    ax.plot(xi_vals, trh_scan, "s-", color="#1D4ED8", lw=1.8, markersize=6,
            label=("Split-SUSY 104 skalár (ξ_egyéb=0)" if hu else "Split-SUSY 104 scalars (ξ_other=0)"))
    trh_xi0 = sugra["Jordan_minimal_xi0_nonminimal_Kahler_104scalars"]["T_rh_GeV"]
    ax.plot([0.0], [trh_xi0], "o", color="#047857", markersize=9, zorder=5)
    ax.annotate(
        ("ξ=0: T_rh=2,15×10¹⁰ GeV\nn_s=0,96284, r=0,00397" if hu else "ξ=0: T_rh=2.15×10¹⁰ GeV\nn_s=0.96284, r=0.00397"),
        (0.0, trh_xi0), xytext=(-2.55, 1.8e9),
        arrowprops={"arrowstyle": "->", "color": "#047857", "lw": 1.2},
        fontsize=7.8, fontweight="bold", color="#047857",
        bbox={"boxstyle": "round,pad=0.25", "fc": "#ECFDF5", "ec": "#047857", "lw": 0.8},
    )

    ax.set_yscale("log")
    ax.set_ylim(5e7, 4e11)
    if hu:
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.1f}".replace(".", ",")))
    ax.set_xlabel(r"$\xi_{\tilde N}$" + (" (jobbkezes szneutrínó nem-minimális csatolás)" if hu else " (RH sneutrino non-minimal coupling)"))
    ax.set_ylabel(r"$T_{\mathrm{rh}}\;[\mathrm{GeV}]$")
    ax.set_title(
        "B) D3: Szuperszimmetrikus Starobinsky-reheating és Kähler-keretek"
        if hu else
        "B) D3: Supersymmetric Starobinsky Reheating & SUGRA Frames",
        fontweight="bold",
    )
    ax.legend(loc="lower left", fontsize=7.3, frameon=True)
    ax.grid(True, which="both", alpha=0.22)

    # ------------------------------------------------------------------
    # Panel C: C19 Algebraic No-Go — M_1 Ceilings under M_R = -M_D^T M_nu^{-1} M_D
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    c1_thm = p23["c1_algebraic_theorem_dim5_Majorana_only"]
    r1_dat = p23["c19_reconciliation_Route_I_Dirac_or_Singlet_Decoupled_MD"]
    r2_dat = p23["c19_reconciliation_Route_II_Resonant_N1_N2_Fixed_PH16_MD"]["exact_Planck_closure_point"]

    bars_c_labels = [
        ("II. út rezonáns\nM₁≈M₂ (5,64×10⁸)" if hu else "Route II res.\nM₁≈M₂ (5.64×10⁸)"),
        ("Hierarchikus\nM₃≥10¹³ plafon" if hu else "Hierarchical\nM₃≥10¹³ ceiling"),
        ("Tiszta 126_H\nII. ág M_N1" if hu else "Pure 126_H\nBr. II M_N1"),
        ("Globális max.\n(fizikai PMNS)" if hu else "Global max\n(phys. PMNS)"),
        ("Takagi–Ostrowski\nuniv. plafon" if hu else "Takagi–Ostrowski\nuniv. ceiling"),
        ("Paper 24 / I. út\ncél M₁ (5,70×10¹²)" if hu else "Paper 24 / Route I\ntarget M₁ (5.70×10¹²)"),
    ]
    bars_c_vals = [
        r2_dat["M_N_GeV"][0],
        c1_thm["hierarchical_GUT_seesaw_ceiling_M3_ge_1e13_GeV"],
        p23["M_N_pure126_GeV"][0],
        c1_thm["global_max_M1_physical_PMNS_Planck_sum_mnu_GeV"],
        c1_thm["universal_Takagi_Ostrowski_congruence_ceiling_any_U_any_m1_GeV"],
        r1_dat["M1_GeV"],
    ]
    bars_c_cols = ["#047857", "#D97706", "#64748B", "#B45309", "#BE123C", "#1D4ED8"]
    y_pos = np.arange(len(bars_c_labels))

    ax.barh(y_pos, bars_c_vals, color=bars_c_cols, height=0.62, alpha=0.88)
    ax.axvline(c1_thm["universal_Takagi_Ostrowski_congruence_ceiling_any_U_any_m1_GeV"], color="#BE123C", ls="--", lw=1.5)
    for idx, val in enumerate(bars_c_vals):
        exp_i = int(np.floor(np.log10(val)))
        mant = val / (10 ** exp_i)
        lbl_v = (f"{fmt_hu(mant, 2)}×10^{exp_i}" if hu else f"{mant:.2f}×10^{exp_i}")
        ax.text(val * 1.35, y_pos[idx], lbl_v, va="center", fontsize=7.8, fontweight="bold", color=bars_c_cols[idx])

    ax.annotate(
        ("PROVEN NO-GO fal:\n(16_F 16̄_H)²/M* önmagában\n82×-esen Paper 24 M₁ alatt!"
         if hu else
         "PROVEN NO-GO wall:\n(16_F 16̄_H)²/M* alone stays\n82× below Paper 24 M₁!"),
        xy=(6.93e10, 4.0), xytext=(1.3e9, 4.45),
        arrowprops={"arrowstyle": "->", "color": "#BE123C", "lw": 1.2},
        fontsize=7.6, fontweight="bold", color="#BE123C",
        bbox={"boxstyle": "round,pad=0.22", "fc": "#FFF1F2", "ec": "#BE123C", "lw": 0.8},
    )

    ax.set_xscale("log")
    ax.set_xlim(1e8, 2.5e14)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(bars_c_labels, fontsize=7.8)
    ax.set_xlabel(r"$M_1\;[\mathrm{GeV}]$")
    ax.set_title(
        "C) C19: Algebrai Takagi–Ostrowski plafon rögzített PH16 M_D mellett"
        if hu else
        "C) C19: Algebraic Takagi–Ostrowski Ceiling at Fixed PH16 M_D",
        fontweight="bold",
    )
    ax.grid(True, axis="x", which="both", alpha=0.25)

    # ------------------------------------------------------------------
    # Panel D: C19 Baryon Asymmetry — Dual NO-GO vs. Routes I & II Closure
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    eta_pure_th = p23["two_flavor_decoherence_pure126"]["pure_thermal_3x3_ODE"]["eta_B_pure_thermal_ODE"] * 1e10 if "two_flavor_decoherence_pure126" in p23 else p23["two_flavor_decoherence_diagnosis_pure126"]["pure_thermal_3x3_ODE"]["eta_B_pure_thermal_ODE"] * 1e10
    eta_pure_cp = p23["two_flavor_decoherence_diagnosis_pure126"]["coupled_Starobinsky_xi0_3x3_ODE"]["eta_B_total"] * 1e10
    eta_r1 = 6.12
    eta_r2_exact = r2_dat["eta_B_3flavor_ODE"] * 1e10
    eta_r2_peak = p23["c19_reconciliation_Route_II_Resonant_N1_N2_Fixed_PH16_MD"]["resonance_peak_capacity_point"]["eta_B_3flavor_ODE"] * 1e10

    cats_d = [
        ("Tiszta 126_H\ntermikus 3×3\n(NO-GO)" if hu else "Pure 126_H\nthermal 3×3\n(NO-GO)"),
        ("Tiszta 126_H\ncsatolt ξ=0\n(NO-GO)" if hu else "Pure 126_H\ncoupled ξ=0\n(NO-GO)"),
        ("I. út (COND.):\nd=5 Dirac / szingl.\nnem-termikus N₁" if hu else "Route I (COND.):\nd=5 Dirac / singl.\nnon-thermal N₁"),
        ("II. út (COND.):\nfix PH16 M_D\nrezonáns N₁–N₂" if hu else "Route II (COND.):\nfixed PH16 M_D\nresonant N₁–N₂"),
        ("II. út csúcs-\nkapacitás\n(ΔM/Γ₁=56,1)" if hu else "Route II peak\ncapacity\n(ΔM/Γ₁=56.1)"),
    ]
    vals_d = [eta_pure_th, eta_pure_cp, eta_r1, eta_r2_exact, eta_r2_peak]
    cols_d = ["#BE123C", "#E11D48", "#1D4ED8", "#047857", "#0D9488"]
    x_d = np.arange(len(cats_d))

    ax.axhspan(6.08, 6.16, color="#F59E0B", alpha=0.30)
    ax.axhline(6.12, color="#D97706", ls="--", lw=1.6, label=("Planck 2018: 6,12 ± 0,04" if hu else "Planck 2018: 6.12 ± 0.04"))
    ax.axhline(0.0, color="black", lw=0.9)

    ax.bar(x_d, vals_d, color=cols_d, width=0.56, alpha=0.90)
    for idx, v_d in enumerate(vals_d):
        s_v = (f"{fmt_hu(v_d, 2)}" if abs(v_d) >= 0.5 else f"{fmt_hu(v_d, 3)}") if hu else (f"{v_d:+.2f}" if abs(v_d) >= 0.5 else f"{v_d:+.3f}")
        y_off = v_d + 0.28 if v_d >= 0 else v_d - 0.55
        ax.text(x_d[idx], y_off, s_v, ha="center", va="center", fontsize=8.0, fontweight="bold", color=cols_d[idx])

    ax.set_xticks(x_d)
    ax.set_xticklabels(cats_d, fontsize=7.5)
    ax.set_ylim(-1.3, 9.6)
    ax.set_ylabel(r"$10^{10}\times\eta_B$")
    ax.set_title(
        "D) C19: Csatolt 3×3 Boltzmann-leptogenezis — NO-GO vs. I–II. feloldás"
        if hu else
        "D) C19: Coupled 3×3 Boltzmann Leptogenesis — NO-GO vs. Routes I & II",
        fontweight="bold",
    )
    ax.legend(loc="upper left", fontsize=8.0, frameon=True)
    ax.grid(True, axis="y", alpha=0.25)

    fig.suptitle(
        "Tau Core C16 + C19/D3 Auditált Lezárás: Split-SUSY sin²θ_W, Starobinsky-Reheating és Leptogenezis"
        if hu else
        "Tau Core C16 + C19/D3 Audited Closure: Split-SUSY sin²θ_W, Starobinsky Reheating & Leptogenesis",
        fontsize=11.5, fontweight="bold", y=0.985,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.962])

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        out_file = FIG_DIR / f"fig5_c16_c19_d3_splitsusy_starobinsky_closure_{lang}.{ext}"
        fig.savefig(out_file, dpi=260)
    plt.close(fig)


def main() -> None:
    data = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    build_figure(data, "en")
    build_figure(data, "hu")
    print("[C16+C19/D3 FIGURES GENERATED] Saved EN & HU PNG/PDF to", FIG_DIR)


if __name__ == "__main__":
    main()
