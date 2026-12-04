#!/usr/bin/env python3
r"""
Stage-A 4-Gate verification (revision 6): does the C19 "Route II" resonant N_1-N_2 leptogenesis closure still exist
when the Dirac neutrino mass matrix is that of the C42 restriction c_u = c_nu = 0 (real M_nuD = r (H - 3 s F))?

Route II (parent: verify_c16_c19_d3_splitsusy_starobinsky_closure.py, Paper 30 Pillar 3F). With M_D fixed by the flavour
fit and the light-neutrino matrix M_nu taken as an INPUT (PMNS angles fixed, free x = (log10 m_1/eV, delta_CP, alpha_21,
alpha_31)), the Majorana matrix is unique,

    M_R = - M_D^T M_nu^{-1} M_D,       M_nu = U^* diag(m_1, m_2, m_3) U^dagger,      (flavour basis of charged leptons),

so there is no Casas-Ibarra freedom. On a two-dimensional locus in x-space two singular values of M_R are degenerate;
close to it the regulated (Pilaftsis-Underwood) flavoured CP asymmetries are resonantly enhanced, and the parent closes
eta_B = 6.12e-10 with a 3-flavour Boltzmann system for (N_1, N_2). The quantity delta_12 = (M_2 - M_1) / M_1 at closure
is the ledger parameter of C19.

Question asked here. At the published PH16 point the parent found the closure from a hand-supplied anchor. Here the
anchors are searched for (minimisation of delta_12), and eta_B is mapped along rays leaving each anchor and the best valid
points of either sign are refined locally, for:
  - positive control: the parent's own PH16 M_D (captured from the parent at run time). The search MUST rediscover a
    Planck closure there (asserted), otherwise a negative result at the new points would mean nothing;
  - the four reported C42 points of c_u = c_nu = 0 (18 observables at 400 / 420 TeV, NuFIT 6.0 IC19 / IC24);
  - the free PH14-Koide minima of the same four data sets (comparison);
  - the c_u = c_nu = 0 optima under the five-weight triplet-robust proton gate (lam = 1) wherever they
    differ from the nominal-gate points; read from data/c42_triplet_robust_proton_gate_audit.json, so
    verify_c42_triplet_robust_proton_gate_audit.py (revision 6) must be run first.

Scope of the negative statements. The reported maxima are SEARCH maxima, i.e. lower bounds on the true maximum of eta_B
over the inputs (16 anchors x 24 rays plus a local refinement; an independent denser search of the hostile audit of
revision 1 found maxima 10-45% higher; the maxima found so far are a factor ~25-65 below Planck). Only best-fit points are tested, not the
allowed chi^2 region. A point whose degenerate pair lies above T_mu^eq is labelled NOT_EVALUABLE (the 3-flavour system
does not apply), which is not a failure of leptogenesis.

What is and is not tested. The Route II physics (regulator, Delta L = 1 terms only, no flavour coherences, spectator
matrix C_3f, strong-washout ODE, thermal initial abundance zero) is the parent's and is transcribed, not re-derived:
`route2_eval` below is a transcription of the parent closures `eval_mr_at_fixed_md` and `eval_route2_resonant_point`,
and Gate 1 asserts that it reproduces the parent's closure point (M_N, delta_12, eta_B) to 1e-6. The result is therefore
"the parent's Route II closure does / does not carry over to the new M_D", conditional on the parent's treatment.
On Route II the oscillation observables are inputs, not predictions of the flavour fit (as stated in Paper 30).

Conventions (parent's): v = 174.104 GeV, v_u = v sin(beta); Y = M_D_flav U_R / v_u with U_R^T M_R U_R = diag(M_N);
K_ia = |Y_ai|^2 v_u^2 / (M_i m_*), m_* the MSSM equilibrium mass; eta_B = ETA_PER_YBL * sum_a Y_Delta_a;
PMNS in the PDG convention with Majorana phases diag(1, e^{i alpha_21 / 2}, e^{i alpha_31 / 2}); sin^2 theta_12,13,23 =
0.304, 0.0222, 0.573; dm21 = 7.42e-5 eV^2, dm31 = 2.511e-3 eV^2 (normal ordering). tan(beta) is that of each benchmark
(2.5 for the parent's point; the PGM values for the C42 points).

Validity conditions recorded for every candidate (the parent's): Delta M / Gamma_1 >= 20 (perturbative resonance),
M_2 < T_mu^eq = 1e9 (1 + tan^2 beta) GeV (3-flavour regime), M_2 < T_rh (xi = 0 Starobinsky frame of the parent),
sum m_nu < 0.12 eV, M_3 below the reduced Planck mass.

Gate 1: Buchmuller-Di Bari-Plumacher kappa_f at K = 10 and at the working washout K = 2e4 (literature fit; parent's
        solver, 3%); reproduction of the parent's closure point by the transcribed evaluator.
Gate 2: spectator matrix C_3f from the parent's SymPy derivation (re-executed).
Gate 3: charged-lepton rephasing invariance of the flavoured CP asymmetries (tested on the eps tensor only); CP conjugation (M_D -> M_D^*, phases -> -phases) flips the sign of
        eta_B; CP-conserving limit (real M_D in the flavour basis, real PMNS) gives eta_B = 0; seesaw reconstruction.

Output: data/c42_route2_leptogenesis_at_cu_cnu_zero_audit.json.  NATURE_LEVEL_CLOSURE = false.
"""
from __future__ import annotations

import cmath
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, differential_evolution, minimize
from scipy.special import kn

SCRIPT_DIR = Path(__file__).resolve().parent
P30_DATA = SCRIPT_DIR.parent / "data"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import verify_c16_c19_d3_splitsusy_starobinsky_closure as c19  # noqa: E402
import verify_120H_up_bidoublet_tie_reduction_audit as aud  # noqa: E402

V_EW = 174.104
DM21, DM31 = 7.42e-5, 2.511e-3
S12, S13, S23 = math.sqrt(0.304), math.sqrt(0.0222), math.sqrt(0.573)
C12, C13, C23 = math.sqrt(1.0 - S12 ** 2), math.sqrt(1.0 - S13 ** 2), math.sqrt(1.0 - S23 ** 2)
BOUNDS = [(-5.0, -1.522), (-math.pi, math.pi), (-2.0 * math.pi, 2.0 * math.pi), (-2.0 * math.pi, 2.0 * math.pi)]
MIN_DM_OVER_GAMMA = 20.0
N_ANCHOR_SEEDS = 16          # independent global minimisations of delta_12 per point
N_RANDOM_DIRS = 16           # random ray directions in addition to the 8 coordinate directions
SRC = SCRIPT_DIR / "verify_c16_c19_d3_splitsusy_starobinsky_closure.py"
ANCHOR = "route2_peak_point = eval_route2_resonant_point"
PROBE = """
    _AUDIT_SINK.update(dict(M_D_flav=M_D_flav.copy(), vu=float(vu), m_star=float(m_star_mssm), T_mu_eq=float(T_mu_eq),
                            T_rh=float(res_xi0["reheating"]["T_rh_GeV"]), closure=dict(route2_planck_closure),
                            C_3f=np.array(C_3f, dtype=float)))
    raise SystemExit(0)
"""


def m_star_mssm(vu: float) -> float:
    """MSSM equilibrium neutrino mass in eV (parent's expression)."""
    return (4.0 * math.pi * (vu ** 2) / c19.M_PL_RED) * math.sqrt((math.pi ** 2) * c19.G_STAR_MSSM / 90.0) * 1.0e9


def pmns(dcp: float, a21: float, a31: float) -> np.ndarray:
    ed = cmath.exp(1j * dcp)
    return np.array([
        [C12 * C13, S12 * C13, S13 * ed.conjugate()],
        [-S12 * C23 - C12 * S23 * S13 * ed, C12 * C23 - S12 * S23 * S13 * ed, S23 * C13],
        [S12 * S23 - C12 * C23 * S13 * ed, -C12 * S23 - S12 * C23 * S13 * ed, C23 * C13],
    ], dtype=complex) @ np.diag([1.0, cmath.exp(0.5j * a21), cmath.exp(0.5j * a31)])


def majorana_matrix(MD_flav: np.ndarray, x) -> tuple:
    """M_R = -M_D^T M_nu^{-1} M_D (GeV) and sum m_nu (eV); transcription of the parent's eval_mr_at_fixed_md."""
    l_m1, dcp, a21, a31 = x
    m1_ev = 10.0 ** l_m1
    m2_ev, m3_ev = math.sqrt(m1_ev ** 2 + DM21), math.sqrt(m1_ev ** 2 + DM31)
    U = pmns(dcp, a21, a31)
    Mnu_inv = U @ np.diag([1.0e9 / m1_ev, 1.0e9 / m2_ev, 1.0e9 / m3_ev]) @ U.T
    return -MD_flav.T @ Mnu_inv @ MD_flav, m1_ev + m2_ev + m3_ev


def splitting(MD_flav: np.ndarray, x) -> tuple:
    MR, _ = majorana_matrix(MD_flav, x)
    sv = np.sort(np.linalg.svd(MR, compute_uv=False))
    return float((sv[1] - sv[0]) / sv[0]), sv


def route2_eval(MD_flav: np.ndarray, x, vu: float, C_3f: np.ndarray) -> dict:
    """eta_B of the two-heavy-neutrino resonant 3-flavour system; transcription of the parent's eval_route2_resonant_point."""
    MR, sum_mnu = majorana_matrix(MD_flav, x)
    M_N, U_R = c19.exact_takagi_sym(MR)
    Mnu_rec = -(MD_flav @ U_R) @ np.diag(1.0 / M_N) @ (MD_flav @ U_R).T
    eig, _ = c19.takagi(Mnu_rec)
    assert abs(float(np.sum(eig)) * 1.0e9 - sum_mnu) < 1.0e-6          # seesaw reconstruction
    m_star = m_star_mssm(vu)
    Y = (MD_flav @ U_R) / vu
    eps = np.real(np.diagonal(c19.compute_susy_cp_asymmetry_tensor(Y, M_N, regularized=True), axis1=1, axis2=2))
    K = np.array([[(abs(Y[a, i]) ** 2) * (vu ** 2) / (M_N[i] * 1.0e-9 * m_star) for a in range(3)] for i in range(3)])
    K_tot = np.sum(K, axis=1)
    P = K / K_tot[:, None]
    Hm = Y.conj().T @ Y
    gam = [float(Hm[i, i].real) / (4.0 * math.pi) for i in range(3)]
    M_ref = M_N[0]

    def ode(z: float, y: np.ndarray) -> list:
        Yd = y[2:5]
        D_v, W_v, ddY = [], [], []
        for idx, zn in ((0, z), (1, z * (M_N[1] / M_ref))):
            ratio = M_N[idx] / M_ref
            if zn < 50.0:
                k1, k2 = float(kn(1, zn)), float(kn(2, zn))
                Dn = K_tot[idx] * ratio * zn * (k1 / k2)
                dYeq = -c19.Y_SUPER_EQ_0 * 0.5 * (zn ** 2) * k1 * ratio
                Wn = 0.25 * K_tot[idx] * (zn ** 3) * k1 * ratio
            else:
                Dn, dYeq, Wn = K_tot[idx] * ratio * zn, 0.0, 0.0
            D_v.append(Dn)
            W_v.append(Wn)
            ddY.append(-Dn * float(y[idx]) - dYeq)
        wash = -(C_3f @ Yd)
        dYd = -eps[0] * D_v[0] * float(y[0]) - eps[1] * D_v[1] * float(y[1]) - (W_v[0] * P[0] + W_v[1] * P[1]) * wash
        return [ddY[0], ddY[1], float(dYd[0]), float(dYd[1]), float(dYd[2])]

    sol = solve_ivp(ode, (0.05, 25.0), [0.0] * 5, method="Radau", rtol=1.0e-9, atol=1.0e-17)
    eta = c19.ETA_PER_YBL * float(np.sum(sol.y[2:5, -1]))
    d12 = float((M_N[1] - M_N[0]) / M_N[0])
    return {"x": [float(t) for t in x], "m1_meV": (10.0 ** float(x[0])) * 1.0e3, "sum_m_nu_eV": float(sum_mnu),
            "M_N_GeV": [float(t) for t in M_N], "delta_12": d12, "Gamma1_over_M1": gam[0],
            "deltaM_over_Gamma1": d12 / gam[0], "eps_1": [float(t) for t in eps[0]], "eps_2": [float(t) for t in eps[1]],
            "K_1_tot": float(K_tot[0]), "K_2_tot": float(K_tot[1]),
            "cp_structure_abs_Im_h12sq_over_h11_h22": float(abs((Hm[0, 1] ** 2).imag) / (Hm[0, 0].real * Hm[1, 1].real)),
            "pair_alignment_abs_h12_sq_over_h11_h22": float(abs(Hm[0, 1]) ** 2 / (Hm[0, 0].real * Hm[1, 1].real)),
            "eta_B": eta, "eta_B_over_Planck": eta / c19.ETA_B_PLANCK}


def valid(r: dict, T_mu_eq: float, T_rh: float, min_ratio: float = MIN_DM_OVER_GAMMA) -> bool:
    return bool(r["deltaM_over_Gamma1"] >= min_ratio and r["M_N_GeV"][1] < T_mu_eq and r["M_N_GeV"][1] < T_rh
                and r["sum_m_nu_eV"] < 0.12 and r["M_N_GeV"][2] < c19.M_PL_RED)


def search_point(task: tuple) -> dict:
    """Anchors (degenerate N_1, N_2) by minimising delta_12, then eta_B along rays leaving each anchor."""
    name, MD_flav, vu, C_3f, T_mu_eq, T_rh, rng_seed = task
    rng = np.random.default_rng(rng_seed)

    def obj(x):
        d, sv = splitting(MD_flav, x)
        return 1.0e3 if sv[2] > c19.M_PL_RED else d

    anchors = []
    for seed in range(N_ANCHOR_SEEDS):
        de = differential_evolution(obj, BOUNDS, seed=1000 + seed, maxiter=150, popsize=20, tol=1.0e-12, polish=False)
        nm = minimize(lambda x: obj(np.clip(x, [b[0] for b in BOUNDS], [b[1] for b in BOUNDS])), de.x, method="Nelder-Mead",
                      options={"maxiter": 4000, "xatol": 1.0e-13, "fatol": 1.0e-16})
        xa = np.clip(nm.x, [b[0] for b in BOUNDS], [b[1] for b in BOUNDS])
        d, sv = splitting(MD_flav, xa)
        if d < 1.0e-6 and not any(np.max(np.abs(xa - a["x"])) < 1.0e-3 for a in anchors):
            anchors.append({"x": xa, "delta_12_at_anchor": d, "M1_GeV": float(sv[0]), "M3_GeV": float(sv[2])})
    best_pos, best_neg, best_relaxed, n_ode, closures = None, None, None, 0, []
    n_skip = [0]          # evaluations skipped because a parent consistency assert or the linear algebra failed
    dirs = [s * e for e in np.eye(4) for s in (1.0, -1.0)]
    for _ in range(N_RANDOM_DIRS):
        u = rng.normal(size=4)
        dirs.append(u / np.linalg.norm(u))
    for a in anchors:
        for u in dirs:
            ts = [10.0 ** k for k in np.arange(-9.0, -0.75, 0.25)]
            cand = []
            for t in ts:                                   # cheap pre-selection on the splitting
                xt = a["x"] + t * u
                if any(not (b[0] <= xt[i] <= b[1]) for i, b in enumerate(BOUNDS)):
                    break
                d, sv = splitting(MD_flav, xt)
                if 1.0e-8 <= d <= 3.0e-2:
                    cand.append((t, xt))
            ray = []
            for t, xt in cand:
                try:
                    r = route2_eval(MD_flav, xt, vu, C_3f)
                except (AssertionError, ArithmeticError, ValueError, np.linalg.LinAlgError):
                    n_skip[0] += 1
                    continue
                n_ode += 1
                r["valid"] = valid(r, T_mu_eq, T_rh)
                r["t"] = t
                ray.append(r)
                # diagnostic only: the same conditions with the resonance allowed down to Delta M = Gamma_1
                if valid(r, T_mu_eq, T_rh, 1.0) and (best_relaxed is None or abs(r["eta_B"]) > abs(best_relaxed["eta_B"])):
                    best_relaxed = r
                if r["valid"]:
                    if r["eta_B"] > 0.0 and (best_pos is None or r["eta_B"] > best_pos["eta_B"]):
                        best_pos = r
                    if r["eta_B"] < 0.0 and (best_neg is None or r["eta_B"] < best_neg["eta_B"]):
                        best_neg = r
            # exact Planck closure on this ray: between a valid point above Planck and the next valid point below it
            for r_hi, r_lo in zip(ray[:-1], ray[1:]):
                if r_hi["valid"] and r_lo["valid"] and r_hi["eta_B"] >= c19.ETA_B_PLANCK > r_lo["eta_B"] and len(closures) < 3:
                    brent_cnt = [0]

                    def f(tt, brent_cnt=brent_cnt):
                        brent_cnt[0] += 1
                        return route2_eval(MD_flav, a["x"] + tt * u, vu, C_3f)["eta_B"] - c19.ETA_B_PLANCK

                    try:
                        t_c = brentq(f, r_hi["t"], r_lo["t"], xtol=1.0e-4 * r_hi["t"], rtol=1.0e-10)
                    except (ValueError, AssertionError):
                        n_ode += brent_cnt[0]
                        n_skip[0] += 1
                        continue
                    n_ode += brent_cnt[0] + 1
                    rc = route2_eval(MD_flav, a["x"] + t_c * u, vu, C_3f)
                    rc["valid"] = valid(rc, T_mu_eq, T_rh)
                    if rc["valid"] and abs(rc["eta_B_over_Planck"] - 1.0) < 1.0e-3:
                        rc["DeltaM_GeV"] = rc["delta_12"] * rc["M_N_GeV"][0]
                        closures.append(rc)
    # local refinement of the best valid points of either sign (Nelder-Mead on the 4 inputs, step = 20% of the ray distance)
    refined = {}
    for tag, start, sign in (("positive", best_pos, 1.0), ("negative", best_neg, -1.0)):
        if start is None:
            continue
        x_s, step = np.array(start["x"], dtype=float), 0.2 * float(start["t"])
        memo = {"best": start, "n_ode": 0}

        def neg_eta(d, x_s=x_s, step=step, sign=sign, memo=memo):
            xt = x_s + step * np.asarray(d)
            if any(not (b[0] <= xt[i] <= b[1]) for i, b in enumerate(BOUNDS)):
                return 0.0
            try:
                r = route2_eval(MD_flav, xt, vu, C_3f)
            except (AssertionError, ArithmeticError, ValueError, np.linalg.LinAlgError):
                n_skip[0] += 1
                return 0.0
            memo["n_ode"] += 1
            if not valid(r, T_mu_eq, T_rh):
                return 0.0
            if sign * r["eta_B"] > sign * memo["best"]["eta_B"]:
                r["valid"] = True
                r["t"] = float(start["t"])
                memo["best"] = r
            return -sign * r["eta_B"] / c19.ETA_B_PLANCK

        minimize(neg_eta, np.zeros(4), method="Nelder-Mead", options={"maxfev": 250, "xatol": 1.0e-3, "fatol": 1.0e-6,
                                                                      "initial_simplex": np.vstack([np.zeros(4), np.eye(4)])})
        n_ode += memo["n_ode"]
        refined[tag] = memo["best"]
    if "positive" in refined:
        best_pos = refined["positive"]
    if "negative" in refined:
        best_neg = refined["negative"]
    return {"name": name, "n_anchors": len(anchors),
            "max_abs_eta_B_over_Planck_with_resonance_relaxed_to_deltaM_ge_Gamma1_DIAGNOSTIC":
                None if best_relaxed is None else abs(best_relaxed["eta_B_over_Planck"]),
            "relaxed_diagnostic_point": best_relaxed,
            "anchors": [{"x": [float(t) for t in a["x"]], "delta_12_at_anchor": a["delta_12_at_anchor"], "M1_GeV": a["M1_GeV"],
                         "M3_GeV": a["M3_GeV"]} for a in anchors],
            "n_ode_evaluations": n_ode, "n_skipped_evaluations_parent_assert_or_linear_algebra": n_skip[0],
            "max_valid_positive_eta_B_over_Planck": None if best_pos is None else best_pos["eta_B_over_Planck"],
            "max_valid_negative_eta_B_over_Planck": None if best_neg is None else best_neg["eta_B_over_Planck"],
            "best_valid_positive_point": best_pos, "best_valid_negative_point": best_neg,
            "planck_closures": closures, "planck_closure_found": bool(closures),
            "valid_eta_B_at_or_above_Planck_reached": bool(best_pos is not None and best_pos["eta_B_over_Planck"] >= 1.0)}


def capture_parent() -> dict:
    """Run the parent up to its Route II closure and capture M_D (flavour basis), v_u, T_rh and the closure point."""
    lines = SRC.read_text(encoding="utf-8").split("\n")
    ipk = next(i for i, l in enumerate(lines) if l.strip().startswith(ANCHOR))
    code = "\n".join(lines[:ipk + 1] + PROBE.split("\n") + lines[ipk + 1:])
    sink: dict = {}
    glb = {"__name__": "__main__", "__file__": str(SRC), "_AUDIT_SINK": sink}
    try:
        exec(compile(code, str(SRC), "exec"), glb)
    except SystemExit:
        pass
    assert sink, "probe did not run"
    return sink


def flavour_basis_md(bm: "aud.Benchmark", v: dict) -> tuple:
    """M_D = r (H - 3 s F + i c_nu A) in the charged-lepton mass basis (parent's convention), and v_u."""
    ev = bm.evaluate(v)
    assert ev is not None
    H, F, A = bm.matrices(v)
    r = float(ev["params"]["r"])
    MD = r * (H - 3.0 * v["s"] * F + 1j * v["c_nu"] * A)
    Me = H - 3.0 * F + 1j * v["c_e"] * A
    ev_e, Ue = np.linalg.eigh(Me)
    UeL = Ue[:, np.argsort(np.abs(ev_e))]
    sb = bm.tanb / math.sqrt(1.0 + bm.tanb ** 2)
    return UeL.conj().T @ MD, V_EW * sb, MD


def main() -> None:
    t0 = time.time()
    out: dict = {"suite": "C42_route2_leptogenesis_at_cu_cnu_zero_StageA_rev6", "NATURE_LEVEL_CLOSURE": False}

    # ------------------------------------------------------------------ Gate 1 (literature) and Gate 2
    k_ode, k_bdp = c19.solve_single_species_susy_kappa_ode(10.0)
    assert abs(k_ode / k_bdp - 1.0) < 0.03, (k_ode, k_bdp)
    k_ode_w, k_bdp_w = c19.solve_single_species_susy_kappa_ode(2.0e4)        # the washout regime of the c_u = c_nu = 0 points
    assert abs(k_ode_w / k_bdp_w - 1.0) < 0.03, (k_ode_w, k_bdp_w)
    g2 = c19.run_gate2_sympy_derivations()
    C_3f = np.array(g2["C_MSSM_no_mu_3flavor"], dtype=float)
    assert g2["C_MSSM_no_mu_3flavor_rational"][0][0] == "-167/170"

    # ------------------------------------------------------------------ Gate 1 (regression on the parent's closure)
    par = capture_parent()
    assert np.max(np.abs(par["C_3f"] - C_3f)) == 0.0
    MD_par, vu_par = par["M_D_flav"], par["vu"]
    assert abs(m_star_mssm(vu_par) / par["m_star"] - 1.0) < 1.0e-12
    pc = par["closure"]
    mine = route2_eval(MD_par, pc["pmns_input_log10m1_dcp_a21_a31"], vu_par, C_3f)
    for a_, b_ in zip(mine["M_N_GeV"], pc["M_N_GeV"]):
        assert abs(a_ / b_ - 1.0) < 1.0e-9
    assert abs(mine["delta_12"] / pc["delta_12_rel_mass_splitting"] - 1.0) < 1.0e-6
    assert abs(mine["eta_B"] / pc["eta_B_3flavor_ODE"] - 1.0) < 1.0e-6
    out["gate1"] = {"BDP_kappa_K10_ode_over_fit": k_ode / k_bdp, "BDP_kappa_K2e4_ode_over_fit": k_ode_w / k_bdp_w,
                    "parent_closure_reproduced": {"eta_B_parent": pc["eta_B_3flavor_ODE"], "eta_B_here": mine["eta_B"],
                                                  "delta_12_parent": pc["delta_12_rel_mass_splitting"], "delta_12_here": mine["delta_12"],
                                                  "M_N_GeV": mine["M_N_GeV"]}}
    out["gate2"] = {"C_MSSM_no_mu_3flavor_rational_from_parent_sympy": g2["C_MSSM_no_mu_3flavor_rational"]}

    # ------------------------------------------------------------------ Gate 3
    x0 = np.array(pc["pmns_input_log10m1_dcp_a21_a31"], dtype=float)
    PL = np.diag([cmath.exp(0.73j), cmath.exp(-1.41j), cmath.exp(2.19j)])
    # A charged-lepton rephasing M_D -> P_L M_D changes M_R = -M_D^T M_nu^{-1} M_D unless M_nu is rephased too
    # (M_nu -> P_L^* M_nu P_L^*); the invariant statement is therefore tested on (Y, M_N) directly:
    MR0, _ = majorana_matrix(MD_par, x0)
    M_N0, U_R0 = c19.exact_takagi_sym(MR0)
    Y0 = (MD_par @ U_R0) / vu_par
    e0 = np.real(np.diagonal(c19.compute_susy_cp_asymmetry_tensor(Y0, M_N0, regularized=True), axis1=1, axis2=2))
    e1 = np.real(np.diagonal(c19.compute_susy_cp_asymmetry_tensor(PL @ Y0, M_N0, regularized=True), axis1=1, axis2=2))
    assert float(np.max(np.abs(e1 - e0))) <= 1.0e-12 * float(np.max(np.abs(e0)))
    # (the washout K_ia = |Y_ai|^2 ... is rephasing invariant identically; nothing to test there)
    # CP conjugation: M_D -> M_D^*, (delta, alpha_21, alpha_31) -> -(...) gives M_R -> M_R^*, Y -> Y^*, eps -> -eps
    x_cp = np.array([x0[0], -x0[1], -x0[2], -x0[3]])
    r_cp = route2_eval(MD_par.conj(), x_cp, vu_par, C_3f)
    assert abs(r_cp["eta_B"] / mine["eta_B"] + 1.0) < 1.0e-6
    # CP-conserving limit: real M_D in the flavour basis and real PMNS -> real M_R, real Y up to factors i -> eps = 0
    r_real = route2_eval(np.real(MD_par) + 0.0j, np.array([x0[0], 0.0, 0.0, 0.0]), vu_par, C_3f)
    assert abs(r_real["eta_B"]) < 1.0e-9 * abs(mine["eta_B"]), r_real["eta_B"]
    out["gate3"] = {"charged_lepton_rephasing_leaves_flavoured_eps_invariant_tested_on_the_eps_tensor_only": True,
                    "CP_conjugation_flips_eta_B": r_cp["eta_B"] / mine["eta_B"],
                    "CP_conserving_limit_eta_B_over_closure": r_real["eta_B"] / mine["eta_B"],
                    "seesaw_reconstruction_asserted_in_every_evaluation": True}

    # ------------------------------------------------------------------ points
    kb = aud.pk.koide_brannen_pole_and_msbar_ratios()
    pt420 = aud.pk.solve_self_consistent_pgm_point(420.0e3, d_Hu=-0.010, sign_mu=+1.0)
    pt400 = aud.pk.solve_self_consistent_pgm_point(400.0e3, d_Hu=0.0, sign_mu=+1.0)
    b400 = aud.Benchmark(aud.Benchmark.build(pt400, 400.0e3, kb))
    b420 = aud.Benchmark(aud.Benchmark.build(pt420, 420.0e3, kb))
    with open(P30_DATA / "120H_up_bidoublet_tie_reduction_audit.json", encoding="utf-8") as fh:
        c42 = json.load(fh)["audit"]
    reps = {"obs18_MinK_400TeV": (b400, c42["obs18_MinK_400TeV"]),
            "obs19_IC19_MinK_400TeV": (b400, c42["obs19_MinK_400TeV"]["NuFIT6.0_NO_IC19_noSKatm"]),
            "obs19_IC24_MinK_400TeV": (b400, c42["obs19_MinK_400TeV"]["NuFIT6.0_NO_IC24_SKatm"]),
            "obs18_NUHM1_420TeV": (b420, c42["obs18_NUHM1_420TeV"])}
    T_rh = par["T_rh"]
    tasks = [("CONTROL parent PH16 point (tan beta = 2.5)", MD_par, vu_par, C_3f, par["T_mu_eq"], T_rh, 1)]
    meta = {tasks[0][0]: {"sigma_MD_flav_GeV": [float(t) for t in np.sort(np.linalg.svd(MD_par, compute_uv=False))],
                           "M_D_real_before_flavour_rotation": False, "T_mu_eq_GeV": par["T_mu_eq"]}}
    for model in ("c_nu=0 & c_u=0", "FREE"):
        for dname, (bm, rep) in reps.items():
            v = {k: float(rep[model]["sk_safe_best"]["v"][k]) for k in aud.NAMES}
            MDf, vu, MD = flavour_basis_md(bm, v)
            nm = f"{model} | {dname}"
            if model != "FREE":
                assert v["c_nu"] == 0.0 and np.max(np.abs(MD.imag)) == 0.0      # real M_D before the flavour rotation
            tasks.append((nm, MDf, vu, C_3f, 1.0e9 * (1.0 + bm.tanb ** 2), T_rh, len(tasks) + 1))
            meta[nm] = {"sigma_MD_flav_GeV": [float(t) for t in np.sort(np.linalg.svd(MDf, compute_uv=False))],
                        "M_D_real_before_flavour_rotation": bool(np.max(np.abs(MD.imag)) == 0.0),
                        "T_mu_eq_GeV": 1.0e9 * (1.0 + bm.tanb ** 2),
                        "tan_beta": bm.tanb, "pure_126_seesaw_M1_GeV_of_the_fit": rep[model]["sk_safe_best"]["c19"]["M1_GeV"]}
    # c_u = c_nu = 0 optima under the five-weight triplet-robust proton gate (lam = 1), where they differ from the nominal points
    with open(P30_DATA / "c42_triplet_robust_proton_gate_audit.json", encoding="utf-8") as fh:
        rob = json.load(fh)
    assert rob["suite"].endswith("rev6"), "run verify_c42_triplet_robust_proton_gate_audit.py (revision 6) first"
    n_robust_points = 0
    for dname, (bm, rep) in reps.items():
        e = rob["robust_refit"]["lam=1"][dname]["c_nu=0 & c_u=0"]
        if e.get("c42_nominal_point_is_robust_safe") or "v" not in e:
            continue
        v = {k: float(e["v"][k]) for k in aud.NAMES}
        MDf, vu, MD = flavour_basis_md(bm, v)
        assert v["c_nu"] == 0.0 and v["c_u"] == 0.0 and np.max(np.abs(MD.imag)) == 0.0
        nm = f"c_nu=0 & c_u=0 ROBUST lam=1 | {dname}"
        tasks.append((nm, MDf, vu, C_3f, 1.0e9 * (1.0 + bm.tanb ** 2), T_rh, len(tasks) + 1))
        meta[nm] = {"sigma_MD_flav_GeV": [float(t) for t in np.sort(np.linalg.svd(MDf, compute_uv=False))],
                    "M_D_real_before_flavour_rotation": True, "T_mu_eq_GeV": 1.0e9 * (1.0 + bm.tanb ** 2), "tan_beta": bm.tanb,
                    "chi2_robust_gate": e["chi2_robust_gate"]}
        n_robust_points += 1
    n_workers = max(1, min(len(tasks), (os.cpu_count() or 2) - 1))
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        res = list(ex.map(search_point, tasks, chunksize=1))
    points = {}
    for r in res:
        r.update(meta[r["name"]])
        points[r["name"]] = r
    out["points"] = points

    ctrl = points[tasks[0][0]]
    assert ctrl["planck_closure_found"], "positive control failed: the search does not rediscover the parent's closure"
    out["positive_control"] = {
        "planck_closure_rediscovered_at_parent_point": True,
        "delta_12_found": [c["delta_12"] for c in ctrl["planck_closures"]],
        "delta_12_parent": pc["delta_12_rel_mass_splitting"],
        "M1_GeV_found": [c["M_N_GeV"][0] for c in ctrl["planck_closures"]]}

    summ = {}
    for nm, r in points.items():
        bp = r["best_valid_positive_point"]
        no_valid = r["best_valid_positive_point"] is None and r["best_valid_negative_point"] is None
        above = bool(r["anchors"]) and all(a["M1_GeV"] >= r["T_mu_eq_GeV"] for a in r["anchors"])
        status = ("PLANCK_CLOSURE_FOUND" if r["planck_closure_found"] else
                  ("NOT_EVALUABLE_DEGENERATE_PAIR_ABOVE_T_MU_EQ" if (no_valid and above) else
                   ("NO_VALID_POINT_FOUND" if no_valid else "NO_CLOSURE_FOUND_BY_SEARCH")))
        summ[nm] = {"status": status, "n_anchors": r["n_anchors"], "planck_closure_found": r["planck_closure_found"],
                    "cp_structure_abs_Im_h12sq_over_h11_h22_at_best_point": None if bp is None else bp["cp_structure_abs_Im_h12sq_over_h11_h22"],
                    "pair_alignment_abs_h12_sq_over_h11_h22_at_best_point": None if bp is None else bp["pair_alignment_abs_h12_sq_over_h11_h22"],
                    "M1_GeV_range_of_anchors": [min(a["M1_GeV"] for a in r["anchors"]), max(a["M1_GeV"] for a in r["anchors"])] if r["anchors"] else None,
                    "washout_K1_tot_at_best_point": None if bp is None else bp["K_1_tot"],
                    "sum_abs_eps1_at_best_point": None if bp is None else float(sum(abs(t) for t in bp["eps_1"])),
                    "max_abs_eta_B_over_Planck_resonance_relaxed_DIAGNOSTIC": r["max_abs_eta_B_over_Planck_with_resonance_relaxed_to_deltaM_ge_Gamma1_DIAGNOSTIC"],
                    "max_valid_positive_eta_B_over_Planck": r["max_valid_positive_eta_B_over_Planck"],
                    "max_valid_negative_eta_B_over_Planck": r["max_valid_negative_eta_B_over_Planck"],
                    "closures": [{"M1_GeV": c["M_N_GeV"][0], "delta_12": c["delta_12"], "DeltaM_GeV": c["DeltaM_GeV"],
                                  "deltaM_over_Gamma1": c["deltaM_over_Gamma1"], "m1_meV": c["m1_meV"], "sum_m_nu_eV": c["sum_m_nu_eV"],
                                  "delta_CP_input_deg": math.degrees(c["x"][1]) % 360.0} for c in r["planck_closures"]]}
    z = [nm for nm in points if nm.startswith("c_nu=0 & c_u=0")]
    all_ok = all(points[nm]["planck_closure_found"] for nm in z)
    n_no = sum(1 for nm in z if not points[nm]["planck_closure_found"])
    n_fail_txt = ("all %d tested" % len(z)) if n_no == len(z) else ("%d of the %d tested" % (n_no, len(z)))
    for nm in points:      # a point that reaches the Planck value must also have a bracketed closure (else the verdict would understate it)
        assert points[nm]["planck_closure_found"] or not points[nm]["valid_eta_B_at_or_above_Planck_reached"], nm
    zmax = {nm: points[nm]["max_valid_positive_eta_B_over_Planck"] for nm in z}
    out["verdict"] = {
        "summary": summ,
        "route_II_closure_exists_at_all_cu_cnu_zero_points": bool(all_ok),
        "n_cu_cnu_zero_points_tested_nominal_gate_plus_robust_gate": [4, n_robust_points],
        "max_valid_eta_B_over_Planck_at_the_cu_cnu_zero_points_SEARCH_MAXIMA": zmax,
        "diagnosis": "where the closure fails, the two quasi-degenerate states carry the two large singular values of M_D. Two "
                     "factors are then recorded per point in 'summary': (i) the washout K = m_tilde / m_* is of order 1e4 (control: "
                     "~1e3), which lowers the efficiency; (ii) the pair is nearly pseudo-Dirac (pair_alignment ~ 1, K_1 ~ K_2) and "
                     "the CP structure |Im h_12^2| / (h_11 h_22) is small compared with the control. At fixed Delta M / Gamma_1 the "
                     "regulator itself is width independent, so the widths are not the cause",
        "tier": "CONDITIONAL" if all_ok else "OPEN",
        "statement": ("the parent's Route II resonant closure carries over to the real M_D of c_u = c_nu = 0: a Planck closure with "
                      "Delta M / Gamma_1 >= 20 exists at each tested point" if all_ok else
                      "no valid Planck closure was found by this search at " + n_fail_txt + " c_u = c_nu = 0 points (see the maxima in "
                      "'summary'); a search statement at best-fit points only, not a no-go. Route I (M_D decoupled from the flavour fit) is not tested here"),
        "conditions": "the parent's Route II treatment (regulator, Delta L = 1 only, no flavour coherences); oscillation observables and "
                      "(m_1, delta_CP, alpha_21, alpha_31) are inputs; delta_12 remains one explicit ledger parameter; the reported "
                      "maxima are search maxima, i.e. lower bounds on the true maximum of eta_B, so a negative result is not a proof",
        "ledger": "unchanged (28 -> 19); c_u = c_nu = 0 stays not booked",
        "NATURE_LEVEL_CLOSURE": False}
    src = Path(__file__).read_text(encoding="utf-8")
    out["hygiene"] = {"zero_hardcoded_user_paths": ("/" + "Users" + "/") not in src, "n_workers": n_workers}
    assert out["hygiene"]["zero_hardcoded_user_paths"]
    out["runtime_s"] = round(time.time() - t0, 1)

    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v_) for k, v_ in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v_) for v_ in o]
        if isinstance(o, np.ndarray):
            return clean(o.tolist())
        if isinstance(o, complex):
            return [o.real, o.imag]
        if isinstance(o, (np.floating, np.integer, np.bool_)):
            return o.item()
        return o

    with open(P30_DATA / "c42_route2_leptogenesis_at_cu_cnu_zero_audit.json", "w", encoding="utf-8") as fh:
        json.dump(clean(out), fh, indent=1)

    print("=" * 110)
    print("C42 Route II leptogenesis at c_u = c_nu = 0 - Stage A")
    print("=" * 110)
    print(f"  Gate 1: BDP kappa ratio {k_ode / k_bdp:.4f} (K=10), {k_ode_w / k_bdp_w:.4f} (K=2e4); parent closure eta_B {mine['eta_B']:.6e} (parent {pc['eta_B_3flavor_ODE']:.6e})")
    for nm, s_ in summ.items():
        cl = s_["closures"][0] if s_["closures"] else None
        print(f"  {nm:52s} {s_['status']} anchors={s_['n_anchors']} "
              f"max eta_B/Planck=+{s_['max_valid_positive_eta_B_over_Planck']} / {s_['max_valid_negative_eta_B_over_Planck']} "
              f"(relaxed {s_['max_abs_eta_B_over_Planck_resonance_relaxed_DIAGNOSTIC']}) K1={s_['washout_K1_tot_at_best_point']}"
              + ("" if cl is None else f" | M1={cl['M1_GeV']:.3e} GeV d12={cl['delta_12']:.3e} dM/G={cl['deltaM_over_Gamma1']:.1f} sum={cl['sum_m_nu_eV']:.4f}"))
    print("  Verdict:", out["verdict"]["tier"], "-", out["verdict"]["statement"])
    print(f"  runtime {out['runtime_s']} s; JSON: c42_route2_leptogenesis_at_cu_cnu_zero_audit.json")


if __name__ == "__main__":
    main()
