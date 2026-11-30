#!/usr/bin/env python3
r"""
Stage-A 4-Gate Physics Verification Suite for C16, C19, C20 & C22 (Working Hypothesis D3):
  1. [C16] Two-Loop Top-Down sin^2(theta_W)(M_Z)_{MS} in Split-SUSY Spin(10) Unification
     (with n_f=5 QCD running on [M_Z, m_t], 2-loop top-Yukawa RGEs, exact additive 2-loop
     wino/higgsino/gluino increments, MS-bar -> DR-bar conversion at M_sq = M_A, LHC-safe
     gluino benchmarks, alpha_s(M_Z) = 0.1180 +- 0.0009 propagation, and exact Spin(10)
     1-loop GUT threshold Delta(alpha_3^{-1} - alpha_{1,2}^{-1})(M_U)).
  2. [D3a + D3c] Supersymmetric Starobinsky Scalaron Reheating & NLO CMB Observables
     (comparing Jordan-minimal xi_a = 0 across all 104 real MSSM+3nu^c scalars against
     conformal/no-scale SUGRA xi_eff = +1/6, with explicit 1-loop MSSM gauge-boson Weyl
     anomaly width at mu = M_inf).
  3. [D3b + C19] Exact Coupled Reheating + 3x3 Flavor Density-Matrix SUSY Boltzmann ODE
     on Branch II (pure-126_H PROVEN NO-GO), Exact Weyl & Cauchy-Schwarz Algebraic Ceiling
     proving (16_F bar{16}_H)^2 / M_* alone cannot lift M_1 to Paper 24's 5.70e12 GeV at
     fixed PH16 M_D, and Quantitative Closure of BOTH Valid C19 Reconciliations:
       - Route I (d=5 Dirac / singlet double-seesaw decoupling of M_D): exact coupled
         reheating Boltzmann ODE for M_1 = 5.696e12 GeV > T_max = 4.21e12 GeV;
       - Route II (Thermal Resonant N_1-N_2 Leptogenesis via (16_F bar{16}_H)^2 / M_* at
         100% Fixed PH16 M_D): exact Autonne-Takagi + Pilaftsis-Underwood 3-flavor SUSY
         Boltzmann ODE hitting Planck eta_B = +6.120e-10 at M_1 ~ M_2 = 5.64e8 GeV.

Conventions (explicitly declared per AGENTS.md Gate 2):
  - Metric signature in Jordan/Einstein frame: (-,+,+,+), reduced Planck mass
    M_Pl = (8 pi G)^(-1/2) = 2.4353632189e18 GeV.
  - Non-minimal scalar curvature coupling in Jordan frame:
      S_J = int d^4x sqrt(-g_J) [ (M_Pl^2 / 2) Omega^2 R_J
            - (1/2) sum_a ( g_J^{mn} d_m s_a d_n s_a + xi_a R_J s_a^2 + m_a^2 s_a^2 ) ],
    so xi_a = +1/6 is the 4D conformally invariant point where tree-level massless
    scalaron decay Gamma(phi -> s_a s_a) vanishes identically, while finite mass m_a
    induces lambda_{3,eff} = -[(1 - 6 xi_a) M_inf^2 + 2 m_a^2] / (sqrt(6) M_Pl).
  - Note on SUGRA frames: Jordan-frame minimal coupling (xi_a = 0 for all 104 real scalars)
    requires non-minimal Kahler couplings in N=1 supergravity; canonical / no-scale SUGRA
    Kahler potentials correspond to xi_eff = +1/6 (both frames are evaluated explicitly).
  - Lie-algebra trace normalization: Tr(T^a T^b) = T(R) delta^{ab} with T(fund SU(N)) = 1/2,
    GUT-normalized hypercharge g_1^2 = (5/3) g_Y^2.
  - 1-loop MS-bar <-> DR-bar vector conversion (Martin & Vaughn, PLB 318, 331 (1993)):
      alpha_i^{-1}(mu)_{DR} = alpha_i^{-1}(mu)_{MS} - C_2(G_i) / (12 pi),  C_2 = (0, 2, 3),
    applied at the sfermion/heavy-Higgs threshold M_sq = M_A.
  - Supersymmetric Type-I seesaw superpotential (LH chiral superfields L_a, H_u, N_i^c):
      W = Y_{a i} L_a H_u N_i^c + (1/2) M_i N_i^c N_i^c,
    giving M_D = v_u Y, M_nu = -M_D M_R^{-1} M_D^T, tree width Gamma_{N_i}^{MSSM} =
    Gamma_{tilde N_i}^{MSSM} = (Y^dag Y)_{ii} M_i / (4 pi) = 2 Gamma_{N_i}^{SM}, equilibrium
    mass m_*^{MSSM} = (4 pi v_u^2 / M_Pl) sqrt(pi^2 g_*^{MSSM} / 90) = 0.7834e-3 eV sin^2(beta),
    combined N_i + tilde{N}_i + tilde{N}_i^* relativistic equilibrium yield
    Y_super^{eq}(0) = (7/4) * 45 zeta(3) / (pi^4 g_*^{MSSM}) = 4.2483e-3, and Covi-Roulet-Vissani
    flavored lepton asymmetry eps_{i,a} driving Delta_a = B/3 - L_a via source -eps_{i,a}.
  - Low-T Split-SUSY sphaleron conversion at T_sph ~ 130 GeV << M_w, |mu|, M_sq:
      c_sph = 28/79,  eta_B = (s_0 / n_{gamma,0}) * (28/79) * sum_a Y_{Delta_a}.
"""

from __future__ import annotations

import cmath
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, differential_evolution, minimize
from scipy.special import kn
import sympy as sp


SCRIPT_DIR = Path(__file__).resolve().parent
P30_ROOT = SCRIPT_DIR.parent
P30_DATA = P30_ROOT / "data"

if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from verify_deep_proton_decay_d6_unification_splitsusy import (  # noqa: E402
    run_true_splitsusy_targets,
    seeded_refine,
    takagi,
)


# Locked physical constants (CODATA / PDG 2024 / Paper 24)
M_PL_RED = 2.4353632189e18
M_INF_EXACT_RATIO = 5.0 / (12288.0 * (math.pi ** 3))
M_INF_GEV = M_PL_RED * M_INF_EXACT_RATIO  # 3.195919e13 GeV

MZ_GEV = 91.1876
MT_POLE_GEV = 172.69
ALPHA_EM_INV_MZ_MS = 127.951
ALPHA_S_MZ_MS = 0.1180
ALPHA_S_MZ_ERR = 0.0009
SIN2_THETAW_MZ_EXP = 0.23121
SIN2_THETAW_MZ_ERR = 0.00004

G_STAR_SM = 106.75
G_STAR_MSSM = 228.75
ZETA_3 = 1.2020569031595942
S0_OVER_NGAMMA0 = (43.0 / 11.0) * (math.pi ** 4) / (45.0 * ZETA_3)  # 7.03944
C_SPH_SPLITSUSY = 28.0 / 79.0
ETA_PER_YBL = S0_OVER_NGAMMA0 * C_SPH_SPLITSUSY  # 2.49525
Y_SUPER_EQ_0 = (7.0 / 4.0) * 45.0 * ZETA_3 / ((math.pi ** 4) * G_STAR_MSSM)  # 4.24830e-3
ETA_B_PLANCK = 6.12e-10


# =============================================================================
# HELPER: EXACT AUTONNE-TAKAGI FACTORIZATION (ROBUST AT NEAR-DEGENERACY)
# =============================================================================
def exact_takagi_sym(M_sym: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Computes exact Autonne-Takagi factorization U^T M_sym U = diag(s) (s_1 <= s_2 <= s_3)
    for complex symmetric M_sym = M_sym^T, handling both hierarchical and degenerate spectra.
    """
    M = 0.5 * (M_sym + M_sym.T)
    u_svd, s_desc, _ = np.linalg.svd(M)
    idx = np.argsort(s_desc)
    s = s_desc[idx]
    U0 = u_svd.conj()[:, idx]
    Z = U0.T @ M @ U0

    U_fix = np.eye(M.shape[0], dtype=complex)
    used = [False] * len(s)
    for i in range(len(s)):
        if used[i]:
            continue
        grp = [i]
        for j in range(i + 1, len(s)):
            if abs(s[j] - s[i]) <= 1e-11 * max(float(s[j]), 1e-30):
                grp.append(j)
                used[j] = True
        used[i] = True
        if len(grp) == 1:
            ph = cmath.phase(Z[i, i])
            U_fix[i, i] = cmath.exp(-0.5j * ph)
        else:
            Z_sub = Z[np.ix_(grp, grp)]
            s_avg = float(np.mean(s[grp]))
            W = Z_sub / max(s_avg, 1e-30)
            R_mat = 0.5 * (W.real + W.real.T)
            J_mat = 0.5 * (W.imag + W.imag.T)
            _, O_real = np.linalg.eigh(R_mat + 1.234567 * J_mat)
            D_w = O_real.T @ Z_sub @ O_real
            phs = [cmath.phase(D_w[k, k]) for k in range(len(grp))]
            U_fix[np.ix_(grp, grp)] = O_real @ np.diag([cmath.exp(-0.5j * p) for p in phs])

    U = U0 @ U_fix
    D_fin = U.T @ M @ U
    s_fin = np.real(np.diag(D_fin))
    ord2 = np.argsort(s_fin)
    U = U[:, ord2]
    s_fin = s_fin[ord2]
    rel_err = float(np.max(np.abs(U.T @ M @ U - np.diag(s_fin)))) / max(float(np.max(s_fin)), 1e-30)
    assert rel_err < 1e-11, f"Autonne-Takagi residual too large: {rel_err}"
    return s_fin, U


# =============================================================================
# GATE 2: FIRST-PRINCIPLES SYMPY DERIVATIONS (VERTEX, BETAS & SPECTATOR MATRICES)
# =============================================================================
def run_gate2_sympy_derivations() -> dict:
    """
    Derives from first principles via SymPy:
      (A) Conformal Jordan -> Einstein cubic scalaron-scalar vertex lam3_eff (with finite m_s^2)
          and 2-body width Gamma(phi -> s s), including massless and xi_s=1/6 conformal limits.
      (B) 1-loop Dynkin-index gauge betas across n_f=5 SM, n_f=6 SM, +Wino, +Higgsino, +Gluino
          (Split-SUSY), and full MSSM, plus exact 2-loop Machacek-Vaughn Weyl increments.
      (C) Exact stoichiometric Hodge-projection derivation of Nardi-Nir-Roulet-Racker SM and
          Antusch-King-Riotto / Fong-Gonzalez-Felipe-Joaquim-Nardi MSSM spectator matrices
          (both Superequilibration Hu+Hd=0 and high-T |mu|-out-of-equilibrium regimes).
    """
    # --- (A) Conformal Jordan -> Einstein cubic scalaron-scalar vertex ---
    Mpl, Minf, ms = sp.symbols("Mpl Minf ms", real=True, positive=True)
    xi_s = sp.Symbol("xi_s", real=True)
    alpha_c = sp.sqrt(sp.Rational(2, 3)) / Mpl

    p1_dot_p2 = (-Minf ** 2 + 2 * ms ** 2) / 2
    box_phi_coeff = Minf ** 2  # (-Box + Minf^2) phi = 0 in (-,+,+,+) => Box phi = +Minf^2 phi
    V_kin_over_minus_i = alpha_c * p1_dot_p2
    V_mass_over_minus_i = -2 * alpha_c * ms ** 2
    V_xi_over_minus_i = 3 * xi_s * alpha_c * box_phi_coeff
    lam3_eff = sp.simplify(V_kin_over_minus_i + V_mass_over_minus_i + V_xi_over_minus_i)

    expected_exact = -((1 - 6 * xi_s) * Minf ** 2 + 2 * ms ** 2) / (sp.sqrt(6) * Mpl)
    assert sp.simplify(lam3_eff - expected_exact) == 0
    assert sp.simplify(lam3_eff.subs({ms: 0, xi_s: sp.Rational(1, 6)})) == 0

    Gamma_1real = sp.simplify((lam3_eff ** 2) / (32 * sp.pi * Minf) * sp.sqrt(1 - 4 * ms ** 2 / Minf ** 2))
    assert sp.simplify(Gamma_1real.subs({ms: 0, xi_s: 0}) - Minf ** 3 / (192 * sp.pi * Mpl ** 2)) == 0
    Gamma_conf_massive = sp.simplify(Gamma_1real.subs(xi_s, sp.Rational(1, 6)))
    assert sp.simplify(Gamma_conf_massive - (ms ** 4) / (48 * sp.pi * Minf * Mpl ** 2) * sp.sqrt(1 - 4 * ms ** 2 / Minf ** 2)) == 0

    # --- (B) 1-loop & 2-loop gauge beta coefficients from Dynkin/Casimir invariants ---
    c2_g = [sp.Rational(0), sp.Rational(2), sp.Rational(3)]
    f_sm6 = [sp.Rational(6), sp.Rational(6), sp.Rational(6)]
    s_h1 = [sp.Rational(3, 10), sp.Rational(1, 2), sp.Rational(0)]

    def calc_b1(w_extra, s_extra, f_base=f_sm6):
        return [
            -sp.Rational(11, 3) * c2_g[i]
            + sp.Rational(2, 3) * (f_base[i] + w_extra[i])
            + sp.Rational(1, 3) * (s_h1[i] + s_extra[i])
            for i in range(3)
        ]

    b1_sm5_qcd3 = -sp.Rational(11, 3) * 3 + sp.Rational(2, 3) * 5  # 5 Dirac quark flavors -> T_3 = 5
    assert b1_sm5_qcd3 == -sp.Rational(23, 3)

    b_sm = calc_b1([0, 0, 0], [0, 0, 0])
    assert b_sm == [sp.Rational(41, 10), -sp.Rational(19, 6), sp.Rational(-7)]

    w_wino = [sp.Rational(0), sp.Rational(2), sp.Rational(0)]
    w_higgsino = [sp.Rational(3, 5), sp.Rational(1), sp.Rational(0)]
    w_gluino = [sp.Rational(0), sp.Rational(0), sp.Rational(3)]
    b_split = calc_b1([w_wino[i] + w_higgsino[i] + w_gluino[i] for i in range(3)], [0, 0, 0])
    assert b_split == [sp.Rational(9, 2), -sp.Rational(7, 6), sp.Rational(-5)]

    b_mssm = calc_b1(
        [w_wino[i] + w_higgsino[i] + w_gluino[i] for i in range(3)],
        [s_h1[i] + f_sm6[i] for i in range(3)],
    )
    assert b_mssm == [sp.Rational(33, 5), sp.Rational(1), sp.Rational(-3)]

    # Machacek-Vaughn 2-loop Weyl fermion increment: Delta B_{ij} = [(10/3) C_2(G_i) delta_{ij} + 2 C_2(R_j)] T_i(R)
    def weyl_db2(T_vec, C2_vec):
        return sp.Matrix([
            [((sp.Rational(10, 3) * c2_g[i] if i == j else 0) + 2 * C2_vec[j]) * T_vec[i] for j in range(3)]
            for i in range(3)
        ])

    db2_wino = weyl_db2([0, 2, 0], [0, 2, 0])
    db2_higgsino = weyl_db2([sp.Rational(3, 5), 1, 0], [sp.Rational(3, 20), sp.Rational(3, 4), 0])
    db2_gluino = weyl_db2([0, 0, 3], [0, 0, 3])
    b2_sm6_sp = sp.Matrix([
        [sp.Rational(199, 50), sp.Rational(27, 10), sp.Rational(44, 5)],
        [sp.Rational(9, 10), sp.Rational(35, 6), sp.Integer(12)],
        [sp.Rational(11, 10), sp.Rational(9, 2), sp.Integer(-26)],
    ])
    b2_split_sp = sp.Matrix([
        [sp.Rational(104, 25), sp.Rational(18, 5), sp.Rational(44, 5)],
        [sp.Rational(6, 5), sp.Rational(106, 3), sp.Integer(12)],
        [sp.Rational(11, 10), sp.Rational(9, 2), sp.Integer(22)],
    ])
    assert b2_sm6_sp + db2_wino + db2_higgsino + db2_gluino == b2_split_sp

    n_real_mssm_no_snur = 4 + 4 + 3 * (12 + 6 + 6 + 4 + 2)
    n_real_mssm_with_3snur = n_real_mssm_no_snur + 3 * 2
    assert n_real_mssm_no_snur == 98 and n_real_mssm_with_3snur == 104

    # --- (C) Stoichiometric SymPy derivation of SM & MSSM spectator chemical-potential matrices ---
    def rxn(terms, n_sp):
        v = [0] * n_sp
        for idx, coeff in terms:
            v[idx] += coeff
        return v

    def solve_stoich_cmat(gw, fast_rxns, n_dec_rxns, delta_qvecs, ell_indices, h_idx, norm_factor):
        n_sp = len(gw)
        G = sp.diag(*gw)
        M_fast = sp.Matrix(fast_rxns)
        _, piv_f = M_fast.T.rref()
        basis_fast = [M_fast.row(i) for i in piv_f]
        M_tot = sp.Matrix(fast_rxns + n_dec_rxns)
        null_tot = M_tot.nullspace()

        m_syms = sp.symbols(f"m0:{n_sp}")
        m_vec = sp.Matrix(m_syms)
        D_syms = sp.symbols(f"D0:{len(delta_qvecs)}")
        eqs = [(r * m_vec)[0] for r in basis_fast]
        eqs += [(w.T * G * m_vec)[0] for w in null_tot]
        for qv, Ds in zip(delta_qvecs, D_syms):
            eqs.append((sp.Matrix(qv).T * G * m_vec)[0] - Ds)
        sol = sp.solve(eqs, m_syms)
        assert len(sol) == n_sp
        nf = len(ell_indices)
        assert nf == len(D_syms)
        return sp.Matrix([
            [
                sp.simplify(
                    (norm_factor * (sol[m_syms[ell_indices[i]]] + sol[m_syms[h_idx]])).subs(
                        {D_syms[k]: int(k == j) for k in range(nf)}
                    )
                )
                for j in range(nf)
            ]
            for i in range(nf)
        ])

    # 1. Verify Nardi et al. (JHEP 0601 (2006) 164) SM 2-flavor & 3-flavor matrices:
    gw_sm = [6, 6, 6, 3, 3, 3, 3, 3, 3, 2, 2, 2, 1, 1, 1, 4]
    r_qcd_s = rxn([(0, -2), (1, -2), (2, -2), (3, 1), (4, 1), (5, 1), (6, 1), (7, 1), (8, 1)], 16)
    r_ew_s = rxn([(0, 3), (1, 3), (2, 3), (9, 1), (10, 1), (11, 1)], 16)
    r_ckm_s = [rxn([(0, 1), (2, -1)], 16), rxn([(1, 1), (2, -1)], 16)]
    r_yt_s, r_yb_s = rxn([(2, -1), (15, -1), (5, 1)], 16), rxn([(2, -1), (15, 1), (8, 1)], 16)
    r_yc_s, r_ys_s = rxn([(1, -1), (15, -1), (4, 1)], 16), rxn([(1, -1), (15, 1), (7, 1)], 16)
    r_ytau_s, r_ymu_s = rxn([(11, -1), (15, 1), (14, 1)], 16), rxn([(10, -1), (15, 1), (13, 1)], 16)
    q_b3_s = [sp.Rational(1, 9)] * 9 + [0] * 7
    dq_sm = []
    for a in range(3):
        qa = list(q_b3_s)
        qa[9 + a] = -1
        qa[12 + a] = -1
        dq_sm.append(qa)

    C_sm_2f = solve_stoich_cmat(
        gw_sm,
        [r_qcd_s, r_ew_s] + r_ckm_s + [r_yt_s, r_yb_s, r_yc_s, r_ytau_s],
        [rxn([(10, 1), (15, 1)], 16), rxn([(11, 1), (15, 1)], 16)],
        [dq_sm[1], dq_sm[2]], [10, 11], 15, 2,
    )
    C_sm_3f = solve_stoich_cmat(
        gw_sm,
        [r_qcd_s, r_ew_s] + r_ckm_s + [r_yt_s, r_yb_s, r_yc_s, r_ys_s, r_ytau_s, r_ymu_s],
        [rxn([(9 + a, 1), (15, 1)], 16) for a in range(3)],
        dq_sm, [9, 10, 11], 15, 2,
    )
    assert C_sm_2f == sp.Matrix([[sp.Rational(-311, 316), sp.Rational(-6, 79)], [sp.Rational(-6, 79), sp.Rational(-66, 79)]])
    assert C_sm_3f == sp.Matrix([
        [sp.Rational(-339, 358), sp.Rational(-6, 179), sp.Rational(-6, 179)],
        [sp.Rational(-6, 179), sp.Rational(-422, 537), sp.Rational(-64, 537)],
        [sp.Rational(-6, 179), sp.Rational(-64, 537), sp.Rational(-422, 537)],
    ])

    # 2. Full 35-species MSSM stoichiometry (fermions + sfermions + Higgses + higgsinos + gauginos):
    gw_m = [6, 6, 6, 3, 3, 3, 3, 3, 3, 2, 2, 2, 1, 1, 1, 2, 2] + [12, 12, 12, 6, 6, 6, 6, 6, 6, 4, 4, 4, 2, 2, 2, 4, 4] + [12]
    r_sg = [rxn([(17 + i, -1), (i, 1), (34, 1)], 35) for i in [0, 1, 2, 9, 10, 11, 15, 16]]
    r_sg += [rxn([(17 + i, -1), (34, -1), (i, 1)], 35) for i in [3, 4, 5, 6, 7, 8, 12, 13, 14]]
    r_qcd_m = rxn([(0, -2), (1, -2), (2, -2), (3, 1), (4, 1), (5, 1), (6, 1), (7, 1), (8, 1), (34, -6)], 35)
    r_ew_m = rxn([(0, 3), (1, 3), (2, 3), (9, 1), (10, 1), (11, 1), (15, 1), (16, 1), (34, 4)], 35)
    r_ckm_m = [rxn([(0, 1), (2, -1)], 35), rxn([(1, 1), (2, -1)], 35)]
    r_yt_m, r_yb_m = rxn([(2, -1), (32, -1), (5, 1)], 35), rxn([(2, -1), (33, -1), (8, 1)], 35)
    r_yc_m, r_ys_m = rxn([(1, -1), (32, -1), (4, 1)], 35), rxn([(1, -1), (33, -1), (7, 1)], 35)
    r_ytau_m, r_ymu_m = rxn([(11, -1), (33, -1), (14, 1)], 35), rxn([(10, -1), (33, -1), (13, 1)], 35)
    r_mgaug, r_mu = rxn([(34, 1)], 35), rxn([(15, 1), (16, 1)], 35)

    q_b3_m = [sp.Rational(1, 9)] * 9 + [0] * 8 + [sp.Rational(1, 9)] * 9 + [0] * 9
    dq_m = []
    for a in range(3):
        qa = list(q_b3_m)
        qa[9 + a] = -1
        qa[12 + a] = -1
        qa[26 + a] = -1
        qa[29 + a] = -1
        dq_m.append(qa)

    # 2a. Antusch-King-Riotto MSSM Superequilibration (mu in eq, M_gaugino/R broken):
    C_mssm_se_2f = solve_stoich_cmat(
        gw_m,
        r_sg + [r_qcd_m, r_ew_m] + r_ckm_m + [r_yt_m, r_yb_m, r_yc_m, r_ytau_m, r_mgaug, r_mu],
        [rxn([(10, 1), (32, 1)], 35), rxn([(11, 1), (32, 1)], 35)],
        [dq_m[1], dq_m[2]], [10, 11], 32, 6,
    )
    C_mssm_se_3f = solve_stoich_cmat(
        gw_m,
        r_sg + [r_qcd_m, r_ew_m] + r_ckm_m + [r_yt_m, r_yb_m, r_yc_m, r_ys_m, r_ytau_m, r_ymu_m, r_mgaug, r_mu],
        [rxn([(9 + a, 1), (32, 1)], 35) for a in range(3)],
        dq_m, [9, 10, 11], 32, 6,
    )
    assert C_mssm_se_2f == C_sm_2f and C_mssm_se_3f == C_sm_3f

    # 2b. High-T MSSM with |mu|=2 TeV OUT of equilibrium (Gamma_mu ~ 1e-5 GeV << H at T ~ 3.6e9 - 2e10 GeV,
    # while strong K_{1,2} >> 1 breaks R via tilde{N}_i <-> sl_a Hu_s vs N_i <-> l_a Hu_s):
    C_mssm_nomu_2f = solve_stoich_cmat(
        gw_m,
        r_sg + [r_qcd_m, r_ew_m] + r_ckm_m + [r_yt_m, r_yb_m, r_yc_m, r_ytau_m, r_mgaug],
        [rxn([(10, 1), (32, 1)], 35), rxn([(11, 1), (32, 1)], 35)],
        [dq_m[1], dq_m[2]], [10, 11], 32, 6,
    )
    C_mssm_nomu_2f_in_3basis = solve_stoich_cmat(
        gw_m,
        r_sg + [r_qcd_m, r_ew_m] + r_ckm_m + [r_yt_m, r_yb_m, r_yc_m, r_ytau_m, r_mgaug],
        [rxn([(9 + a, 1), (32, 1)], 35) for a in range(3)],
        dq_m, [9, 10, 11], 32, 6,
    )
    C_mssm_nomu_3f = solve_stoich_cmat(
        gw_m,
        r_sg + [r_qcd_m, r_ew_m] + r_ckm_m + [r_yt_m, r_yb_m, r_yc_m, r_ys_m, r_ytau_m, r_ymu_m, r_mgaug],
        [rxn([(9 + a, 1), (32, 1)], 35) for a in range(3)],
        dq_m, [9, 10, 11], 32, 6,
    )
    assert C_mssm_nomu_2f == sp.Matrix([[sp.Integer(-1), sp.Rational(-1, 13)], [sp.Rational(-1, 13), sp.Rational(-706, 845)]])
    assert C_mssm_nomu_2f_in_3basis == sp.Matrix([
        [sp.Integer(-1), sp.Integer(0), sp.Rational(-1, 13)],
        [sp.Integer(0), sp.Integer(-1), sp.Rational(-1, 13)],
        [sp.Rational(-1, 13), sp.Rational(-1, 13), sp.Rational(-706, 845)],
    ])
    assert C_mssm_nomu_3f == sp.Matrix([
        [sp.Rational(-167, 170), sp.Rational(-1, 17), sp.Rational(-1, 17)],
        [sp.Rational(-1, 17), sp.Rational(-41, 51), sp.Rational(-7, 51)],
        [sp.Rational(-1, 17), sp.Rational(-7, 51), sp.Rational(-41, 51)],
    ])

    return {
        "cubic_vertex_lam3_exact": str(lam3_eff),
        "Gamma_1real_scalar_exact": str(Gamma_1real),
        "Gamma_1real_conformal_massive_xi_1_6": str(Gamma_conf_massive),
        "b1_sm5_qcd3": float(b1_sm5_qcd3),
        "b1_sm6": [float(x) for x in b_sm],
        "b1_split_full": [float(x) for x in b_split],
        "b1_mssm": [float(x) for x in b_mssm],
        "db2_wino_22": float(db2_wino[1, 1]),
        "db2_gluino_33": float(db2_gluino[2, 2]),
        "N_real_scalars_MSSM_only": n_real_mssm_no_snur,
        "N_real_scalars_MSSM_plus_3snuR": n_real_mssm_with_3snur,
        "C_MSSM_SE_2flavor_rational": [[str(C_mssm_se_2f[i, j]) for j in range(2)] for i in range(2)],
        "C_MSSM_SE_3flavor_rational": [[str(C_mssm_se_3f[i, j]) for j in range(3)] for i in range(3)],
        "C_MSSM_no_mu_2flavor_rational": [[str(C_mssm_nomu_2f[i, j]) for j in range(2)] for i in range(2)],
        "C_MSSM_no_mu_2flavor_in_3basis": np.array(C_mssm_nomu_2f_in_3basis.tolist(), dtype=float).tolist(),
        "C_MSSM_no_mu_3flavor_rational": [[str(C_mssm_nomu_3f[i, j]) for j in range(3)] for i in range(3)],
        "C_MSSM_no_mu_3flavor": np.array(C_mssm_nomu_3f.tolist(), dtype=float).tolist(),
    }


# =============================================================================
# PART 1 (C16): EXACT 2-LOOP TOP-DOWN sin^2(theta_W)(M_Z) IN SPLIT-SUSY
# =============================================================================
def predict_topdown_2loop_sin2_thetaW(
    M_wino_GeV: float,
    mu_higgsino_GeV: float,
    M_gluino_GeV: float,
    M_sq_GeV: float,
    include_dr_ms_conversion: bool = True,
    alpha_s_mz: float = ALPHA_S_MZ_MS,
    tanb: float = 2.5,
    delta_gut_a3_minus_a12: float = 0.0,
) -> dict:
    """
    Top-down 2-loop gauge-unification solver (with heavy Higgs M_A = M_sq):
      - n_f = 5 QCD + 5-flavor SM 2-loop gauge running on [M_Z, m_t = 172.69 GeV],
      - Exact additive 1-loop & 2-loop gaugino/higgsino increments across intermediate thresholds,
      - Coupled 2-loop top-Yukawa RGE contributions +c_i y_t^2 / (32 pi^3) above m_t,
      - 1-loop MS-bar -> DR-bar vector conversion and y_t^{MSSM} = y_t^{Split}/sin(beta) at M_sq,
      - Exact Spin(10) boundary condition alpha_3^{-1}(M_U) - alpha_{1,2}^{-1}(M_U) = delta_gut,
      - Returns predicted sin^2(theta_W)(M_Z)_{MS}, alpha_s(M_Z) +- 0.0009 uncertainty band,
        required 1-loop GUT threshold parameter Delta(alpha_3^{-1} - alpha_{1,2}^{-1})(M_U) to
        match PDG 0.23121, and alpha_i^{-1}(M_inf) for Part 2 anomaly widths.
    """
    b1_sm6 = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])
    b2_sm6 = np.array([
        [199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0],
        [9.0 / 10.0, 35.0 / 6.0, 12.0],
        [11.0 / 10.0, 9.0 / 2.0, -26.0],
    ])
    b1_sm5 = np.array([41.0 / 10.0, -19.0 / 6.0, -23.0 / 3.0])
    b2_sm5 = np.array([
        [199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0 - 16.0 / 15.0],
        [9.0 / 10.0, 35.0 / 6.0, 10.0],
        [11.0 / 10.0 - 17.0 / 30.0, 3.0, -116.0 / 3.0],
    ])
    db2_wino = np.array([[0.0, 0.0, 0.0], [0.0, 64.0 / 3.0, 0.0], [0.0, 0.0, 0.0]])
    db2_higgsino = np.array([[9.0 / 50.0, 9.0 / 10.0, 0.0], [3.0 / 10.0, 49.0 / 6.0, 0.0], [0.0, 0.0, 0.0]])
    db2_gluino = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 48.0]])
    b1_ms = np.array([33.0 / 5.0, 1.0, -3.0])
    b2_ms = np.array([[199.0 / 25.0, 27.0 / 5.0, 88.0 / 5.0], [9.0 / 5.0, 25.0, 24.0], [11.0 / 5.0, 9.0, 14.0]])

    c_top_sm = np.array([17.0 / 10.0, 3.0 / 2.0, 2.0])
    c_top_ms = np.array([26.0 / 5.0, 6.0, 4.0])
    sb = tanb / math.sqrt(1.0 + tanb ** 2)
    dr_shift = np.array([0.0, 2.0 / (12.0 * math.pi), 3.0 / (12.0 * math.pi)]) if include_dr_ms_conversion else np.zeros(3)
    events = sorted([(M_wino_GeV, "wino"), (mu_higgsino_GeV, "higgsino"), (M_gluino_GeV, "gluino")], key=lambda x: x[0])

    def get_stage_betas(active: set[str]):
        b1 = b1_sm6.copy()
        b2 = b2_sm6.copy()
        if "wino" in active:
            b1[1] += 4.0 / 3.0
            b2 += db2_wino
        if "higgsino" in active:
            b1[0] += 2.0 / 5.0
            b1[1] += 2.0 / 3.0
            b2 += db2_higgsino
        if "gluino" in active:
            b1[2] += 2.0
            b2 += db2_gluino
        return b1, b2

    def run_no_yt(a_init: np.ndarray, dt: float, b1: np.ndarray, b2: np.ndarray) -> np.ndarray:
        if abs(dt) < 1e-14:
            return a_init.copy()

        def rhs(_t, a):
            return -(b1 / (2.0 * math.pi)) - (b2 @ (1.0 / a)) / (8.0 * math.pi ** 2)

        return solve_ivp(rhs, (0.0, dt), a_init, method="DOP853", rtol=1e-11, atol=1e-13).y[:, -1]

    def run_with_yt(y_init: np.ndarray, dt: float, b1: np.ndarray, b2: np.ndarray, c_top: np.ndarray, is_mssm: bool) -> np.ndarray:
        if abs(dt) < 1e-14:
            return y_init.copy()

        def rhs(_t, y):
            a = y[:3]
            yt = y[3]
            alp = 1.0 / a
            g1_sq, g2_sq, g3_sq = 4.0 * math.pi * alp[0], 4.0 * math.pi * alp[1], 4.0 * math.pi * alp[2]
            da = -(b1 / (2.0 * math.pi)) - (b2 @ alp) / (8.0 * math.pi ** 2) + c_top * (yt ** 2) / (32.0 * math.pi ** 3)
            if is_mssm:
                dyt = (yt / (16.0 * math.pi ** 2)) * (6.0 * yt ** 2 - (16.0 / 3.0) * g3_sq - 3.0 * g2_sq - (13.0 / 15.0) * g1_sq)
            else:
                dyt = (yt / (16.0 * math.pi ** 2)) * (4.5 * yt ** 2 - 8.0 * g3_sq - 2.25 * g2_sq - (17.0 / 20.0) * g1_sq)
            return np.append(da, dyt)

        return solve_ivp(rhs, (0.0, dt), y_init, method="DOP853", rtol=1e-11, atol=1e-13).y[:, -1]

    def evolve_from_mz(s2_mz: float, as_mz: float, d_gut: float):
        yt_mt = 0.93690 + 0.00556 * (MT_POLE_GEV - 173.34) - 0.00042 * ((as_mz - 0.1184) / 0.0007)
        a_cur = np.array([
            (3.0 / 5.0) * ALPHA_EM_INV_MZ_MS * (1.0 - s2_mz),
            ALPHA_EM_INV_MZ_MS * s2_mz,
            1.0 / as_mz,
        ])
        mu_cur = MZ_GEV
        active: set[str] = set()
        idx = 0
        while idx < len(events) and events[idx][0] <= MT_POLE_GEV:
            m_thr, tag = events[idx]
            if m_thr > mu_cur:
                b1, b2 = (b1_sm5, b2_sm5) if len(active) == 0 else get_stage_betas(active)
                a_cur = run_no_yt(a_cur, math.log(m_thr / mu_cur), b1, b2)
                mu_cur = m_thr
            active.add(tag)
            idx += 1

        if M_sq_GeV <= MT_POLE_GEV:
            if M_sq_GeV > mu_cur:
                b1, b2 = (b1_sm5, b2_sm5) if len(active) == 0 else get_stage_betas(active)
                a_cur = run_no_yt(a_cur, math.log(M_sq_GeV / mu_cur), b1, b2)
                mu_cur = M_sq_GeV
            a_cur = a_cur - dr_shift
            y_cur = np.append(a_cur, yt_mt / sb)
            y_cur = run_with_yt(y_cur, math.log(MT_POLE_GEV / mu_cur), b1_ms, b2_ms, c_top_ms, True)
            mu_cur = MT_POLE_GEV
        else:
            if mu_cur < MT_POLE_GEV:
                b1, b2 = (b1_sm5, b2_sm5) if len(active) == 0 else get_stage_betas(active)
                a_cur = run_no_yt(a_cur, math.log(MT_POLE_GEV / mu_cur), b1, b2)
                mu_cur = MT_POLE_GEV
            y_cur = np.append(a_cur, yt_mt)
            while idx < len(events):
                m_thr, tag = events[idx]
                if m_thr > mu_cur:
                    b1, b2 = get_stage_betas(active)
                    y_cur = run_with_yt(y_cur, math.log(m_thr / mu_cur), b1, b2, c_top_sm, False)
                    mu_cur = m_thr
                active.add(tag)
                idx += 1
            if M_sq_GeV > mu_cur:
                b1, b2 = get_stage_betas(active)
                y_cur = run_with_yt(y_cur, math.log(M_sq_GeV / mu_cur), b1, b2, c_top_sm, False)
                mu_cur = M_sq_GeV
            y_cur[:3] = y_cur[:3] - dr_shift
            y_cur[3] = y_cur[3] / sb

        y_at_msq = y_cur.copy()
        mu_msq_eff = mu_cur

        def diff12(lmu: float) -> float:
            yu = run_with_yt(y_at_msq, math.log((10.0 ** lmu) / mu_msq_eff), b1_ms, b2_ms, c_top_ms, True)
            return float(yu[0] - yu[1])

        lmu = brentq(diff12, 12.0, 20.5, xtol=1e-12)
        MU = 10.0 ** lmu
        yu = run_with_yt(y_at_msq, math.log(MU / mu_msq_eff), b1_ms, b2_ms, c_top_ms, True)
        y_minf = run_with_yt(y_at_msq, math.log(M_INF_GEV / mu_msq_eff), b1_ms, b2_ms, c_top_ms, True)
        return float((yu[2] - yu[0]) - d_gut), MU, float(yu[0]), yu, y_minf[:3]

    s2_pred = brentq(lambda s: evolve_from_mz(s, alpha_s_mz, delta_gut_a3_minus_a12)[0], 0.220, 0.242, xtol=1e-12)
    rem, MU, aU_inv, yu_vec, a_inv_minf = evolve_from_mz(s2_pred, alpha_s_mz, delta_gut_a3_minus_a12)
    assert abs(rem) < 1e-9

    # Propagate PDG alpha_s(M_Z) = 0.1180 +- 0.0009 uncertainty:
    s2_as_plus = brentq(lambda s: evolve_from_mz(s, alpha_s_mz + ALPHA_S_MZ_ERR, delta_gut_a3_minus_a12)[0], 0.220, 0.242, xtol=1e-11)
    s2_as_minus = brentq(lambda s: evolve_from_mz(s, alpha_s_mz - ALPHA_S_MZ_ERR, delta_gut_a3_minus_a12)[0], 0.220, 0.242, xtol=1e-11)
    sigma_s2_from_as = 0.5 * abs(s2_as_minus - s2_as_plus)
    sigma_tot_no_gut = math.hypot(SIN2_THETAW_MZ_ERR, sigma_s2_from_as)

    # Required 1-loop Spin(10) GUT threshold Delta(alpha_3^{-1} - alpha_{1,2}^{-1})(M_U) to match PDG 0.23121:
    req_delta_gut, MU_at_pdg, aU_at_pdg, _, _ = evolve_from_mz(SIN2_THETAW_MZ_EXP, alpha_s_mz, 0.0)

    # Gate 3 reversibility test (for M_sq >= m_t): integrate top-down from yu_vec at MU back to M_Z!
    rev_err = 0.0
    if M_sq_GeV >= MT_POLE_GEV:
        y_down = run_with_yt(yu_vec, -math.log(MU / M_sq_GeV), b1_ms, b2_ms, c_top_ms, True)
        y_down[3] = y_down[3] * sb
        y_down[:3] = y_down[:3] + dr_shift
        active_rev = {"wino", "higgsino", "gluino"}
        mu_d = M_sq_GeV
        for m_thr, tag in reversed(events):
            if m_thr >= MT_POLE_GEV and mu_d > m_thr:
                b1, b2 = get_stage_betas(active_rev)
                y_down = run_with_yt(y_down, -math.log(mu_d / m_thr), b1, b2, c_top_sm, False)
                mu_d = m_thr
            if m_thr >= MT_POLE_GEV:
                active_rev.remove(tag)
        if mu_d > MT_POLE_GEV:
            b1, b2 = get_stage_betas(active_rev)
            y_down = run_with_yt(y_down, -math.log(mu_d / MT_POLE_GEV), b1, b2, c_top_sm, False)
            mu_d = MT_POLE_GEV
        a_down = run_no_yt(y_down[:3], -math.log(MT_POLE_GEV / MZ_GEV), b1_sm5, b2_sm5)
        s2_back = float(a_down[1] / (a_down[1] + (5.0 / 3.0) * a_down[0]))
        rev_err = abs(s2_back - s2_pred)
        assert rev_err < 1e-10, f"Top-down <-> bottom-up RG reversibility failed: {rev_err}"

    return {
        "M_wino_GeV": M_wino_GeV,
        "mu_higgsino_GeV": mu_higgsino_GeV,
        "M_gluino_GeV": M_gluino_GeV,
        "M_sq_TeV": M_sq_GeV / 1e3,
        "M_A_equals_M_sq": True,
        "LHC_Run2_3_gluino_safe_ge_2000GeV": bool(M_gluino_GeV >= 2000.0),
        "include_DR_MS_conversion": include_dr_ms_conversion,
        "predicted_sin2_thetaW_MZ_MS": round(s2_pred, 6),
        "uncertainty_from_alpha_s_0p0009": round(sigma_s2_from_as, 6),
        "offset_from_PDG_0p23121": round(s2_pred - SIN2_THETAW_MZ_EXP, 6),
        "pull_with_alpha_s_sigma": round((s2_pred - SIN2_THETAW_MZ_EXP) / sigma_tot_no_gut, 2),
        "required_Spin10_GUT_threshold_Delta_a3inv_minus_a12inv_at_MU": round(req_delta_gut, 4),
        "log10_MU": round(math.log10(MU), 4),
        "MU_GeV": MU,
        "alpha_U_inv_DR": round(aU_inv, 4),
        "alpha_inv_at_Minf_DR": [round(float(x), 4) for x in a_inv_minf],
        "rg_reversibility_residual": rev_err,
    }


# =============================================================================
# PART 2 (D3a + D3c): SUPERSYMMETRIC STAROBINSKY REHEATING & NLO CMB OBSERVABLES
# =============================================================================
def compute_1loop_gauge_anomaly_width(is_mssm: bool, a_inv_at_minf: np.ndarray | None = None) -> dict:
    """
    Computes exact 1-loop Weyl-anomaly scalaron decay width into vector bosons at mu = M_inf:
      Gamma(phi -> V_i V_i) = N_{V,i} * (b_i * alpha_i(M_inf))^2 * M_inf^3 / (1536 pi^3 M_Pl^2),
    where b_i * alpha_i is identical in GUT U(1)_1 and standard U(1)_Y normalizations.
    """
    pref = (M_INF_GEV ** 3) / (1536.0 * (math.pi ** 3) * (M_PL_RED ** 2))
    n_vec = np.array([1.0, 3.0, 8.0])
    if is_mssm:
        a_inv = a_inv_at_minf if a_inv_at_minf is not None else np.array([33.50, 27.85, 18.25])
        b_gut = np.array([33.0 / 5.0, 1.0, -3.0])
        widths = n_vec * ((b_gut / a_inv) ** 2) * pref
    else:
        t_log = math.log(M_INF_GEV / MZ_GEV)
        alpha_em = 1.0 / ALPHA_EM_INV_MZ_MS
        inv_ay = (1.0 - SIN2_THETAW_MZ_EXP) / alpha_em + (-41.0 / 6.0) / (2.0 * math.pi) * t_log
        inv_a2 = SIN2_THETAW_MZ_EXP / alpha_em + (19.0 / 6.0) / (2.0 * math.pi) * t_log
        inv_a3 = (1.0 / ALPHA_S_MZ_MS) + 7.0 / (2.0 * math.pi) * t_log
        b_sm_y = np.array([-41.0 / 6.0, 19.0 / 6.0, 7.0])
        widths = n_vec * ((b_sm_y / np.array([inv_ay, inv_a2, inv_a3])) ** 2) * pref
    return {
        "Gamma_BB_GeV": float(widths[0]),
        "Gamma_WW_GeV": float(widths[1]),
        "Gamma_gg_GeV": float(widths[2]),
        "Gamma_VV_total_GeV": float(np.sum(widths)),
    }


def compute_starobinsky_reheating_and_cmb(
    n_real_other_scalars: int,
    xi_other: float,
    M_N_vec: np.ndarray,
    xi_snu: float,
    g_star_reh: float,
    m_other_scalar_GeV: float = 0.0,
    a_inv_at_minf: np.ndarray | None = None,
    include_sugra_gaugino_anom: bool = False,
) -> dict:
    """
    Computes Starobinsky scalaron partial widths, T_rh, T_max (Giudice-Kolb-Riotto), and NLO
    CMB observables (N_*, A_s, n_s, r) for both Jordan-minimal (xi = 0) and conformal/no-scale
    SUGRA (xi_eff = +1/6) frames.
    """
    is_mssm = g_star_reh > 150.0
    if 2.0 * m_other_scalar_GeV < M_INF_GEV:
        beta_other = math.sqrt(1.0 - 4.0 * (m_other_scalar_GeV / M_INF_GEV) ** 2)
        c_other = (1.0 - 6.0 * xi_other) + 2.0 * ((m_other_scalar_GeV / M_INF_GEV) ** 2)
        gamma_mssm_sc = n_real_other_scalars * (c_other ** 2) * (M_INF_GEV ** 3) / (192.0 * math.pi * M_PL_RED ** 2) * beta_other
    else:
        gamma_mssm_sc = 0.0

    gamma_snu = []
    gamma_nu = []
    for mn in M_N_vec:
        if 2.0 * mn >= M_INF_GEV:
            gamma_snu.append(0.0)
            gamma_nu.append(0.0)
            continue
        beta_kin = math.sqrt(1.0 - 4.0 * (mn ** 2) / (M_INF_GEV ** 2))
        c_factor = (1.0 - 6.0 * xi_snu) + 2.0 * (mn ** 2) / (M_INF_GEV ** 2)
        g_s = (2.0 * (c_factor ** 2) * (M_INF_GEV ** 3) / (192.0 * math.pi * M_PL_RED ** 2) * beta_kin) if is_mssm else 0.0
        g_f = (M_INF_GEV * (mn ** 2)) / (96.0 * math.pi * M_PL_RED ** 2) * (beta_kin ** 3)
        gamma_snu.append(g_s)
        gamma_nu.append(g_f)

    anom = compute_1loop_gauge_anomaly_width(is_mssm=is_mssm, a_inv_at_minf=a_inv_at_minf)
    gamma_vv = anom["Gamma_VV_total_GeV"] * (2.0 if (is_mssm and include_sugra_gaugino_anom) else 1.0)
    gamma_tot = gamma_mssm_sc + sum(gamma_snu) + sum(gamma_nu) + gamma_vv

    rho_rh = 3.0 * (M_PL_RED ** 2) * (gamma_tot ** 2)
    t_rh = (30.0 * rho_rh / (math.pi ** 2 * g_star_reh)) ** 0.25

    n_tot_sc = n_real_other_scalars + (6 if is_mssm else 0)
    bar_xi_sc = (
        (n_real_other_scalars * xi_other + (6.0 * xi_snu if is_mssm else 0.0)) / n_tot_sc
        if n_tot_sc > 0 else 0.0
    )

    s23 = math.sqrt(2.0 / 3.0)

    def v_norm(x: float) -> float:
        return 0.75 * ((1.0 - math.exp(-s23 * x)) ** 2)

    def dlnv_dx(x: float) -> float:
        em = math.exp(-s23 * x)
        return 2.0 * s23 * em / (1.0 - em)

    def kg_rhs(_n: float, y: np.ndarray) -> list[float]:
        x, xp = float(y[0]), float(y[1])
        eps_h = 0.5 * xp * xp
        return [xp, -(3.0 - eps_h) * (xp + dlnv_dx(x))]

    def hit_end(_n: float, y: np.ndarray) -> float:
        return 0.5 * float(y[1]) ** 2 - 1.0

    hit_end.terminal = True  # type: ignore[attr-defined]
    hit_end.direction = 1    # type: ignore[attr-defined]

    sol = solve_ivp(kg_rhs, [0.0, 120.0], [5.85, -dlnv_dx(5.85)], events=hit_end, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    n_tot = float(sol.t_events[0][0])
    x_end = float(sol.y_events[0][0][0])
    rho_end = 1.5 * v_norm(x_end) * (M_PL_RED ** 2) * (M_INF_GEV ** 2)
    h_end = math.sqrt(rho_end / (3.0 * M_PL_RED ** 2))

    # Exact Giudice-Kolb-Riotto (PRD 64, 023508 (2001)) maximum radiation temperature during reheating:
    rho_r_max = 0.25 * ((3.0 / 8.0) ** 0.6) * math.sqrt(rho_rh * rho_end)
    t_max_gkr = (30.0 * rho_r_max / (math.pi ** 2 * g_star_reh)) ** 0.25

    k_star_gev = (0.05 / 3.08567758149e22) * 1.973269804e-16
    t_0_gev = 2.7255 * 8.617333262e-5 * 1e-9
    g_s0 = 43.0 / 11.0
    n_star = 52.0
    for _ in range(25):
        xs_arr, xps_arr = sol.sol(n_tot - n_star)
        xs_v, xps_v = float(xs_arr), float(xps_arr)
        eps_s = 0.5 * xps_v ** 2
        h_s = M_INF_GEV * math.sqrt(v_norm(xs_v) / (3.0 - eps_s))
        ln_aend_a0 = (1.0 / 3.0) * math.log(rho_rh / rho_end) + (1.0 / 3.0) * math.log(g_s0 / g_star_reh) + math.log(t_0_gev / t_rh)
        n_star = -math.log(k_star_gev) + math.log(h_s) + ln_aend_a0

    xs_arr, xps_arr = sol.sol(n_tot - n_star)
    xs_f, xps_f = float(xs_arr), float(xps_arr)
    eps1 = 0.5 * xps_f ** 2
    xpps_f = -(3.0 - eps1) * (xps_f + dlnv_dx(xs_f))
    eps2 = 2.0 * (xpps_f / xps_f)
    h_star = M_INF_GEV * math.sqrt(v_norm(xs_f) / (3.0 - eps1))

    c_sl = -2.0 + math.log(2.0) + 0.5772156649015329
    a_s_nlo = (h_star ** 2) / (8.0 * (math.pi ** 2) * (M_PL_RED ** 2) * eps1) * (
        (1.0 - (c_sl + 1.0) * eps1 - 0.5 * c_sl * eps2) ** 2
    )
    # 2026-11-29 audit (N5): complete second-order Hubble-flow expressions (Stewart & Lyth 1993;
    # Leach, Liddle, Martin & Schwarz 2002, Eq. 18): n_s carries -C*eps2*eps3 and r = 16*eps1*(1 + C*eps2),
    # with eps3 = d ln(eps2)/dN from the exact background equation (matches Paper 32, Gate 1B).
    d2lnv_f = (dlnv_dx(xs_f + 1.0e-5) - dlnv_dx(xs_f - 1.0e-5)) / 2.0e-5
    xppps_f = (xps_f * xpps_f) * (xps_f + dlnv_dx(xs_f)) - (3.0 - eps1) * (xpps_f + d2lnv_f * xps_f)
    eps3 = 2.0 * (xppps_f / xps_f - (xpps_f / xps_f) ** 2) / eps2
    n_s_nlo = (
        1.0 - 2.0 * eps1 - eps2 - 2.0 * (eps1 ** 2) - (2.0 * c_sl + 3.0) * eps1 * eps2
        - c_sl * eps2 * eps3
    )
    r_nlo = 16.0 * eps1 * (1.0 + c_sl * eps2)

    return {
        "n_real_other_scalars": n_real_other_scalars,
        "xi_other": xi_other,
        "xi_snu": xi_snu,
        "bar_xi_sc": round(bar_xi_sc, 6),
        "passes_all6_induced_gravity_bounds_lt_0p11859": bool(bar_xi_sc < 0.11859),
        "passes_24cell_link_supermetric_lt_0p17308": bool(bar_xi_sc < 0.173077),
        "H_end_GeV": h_end,
        "Gamma_mssm_scalars_GeV": gamma_mssm_sc,
        "Gamma_sneutrinos_GeV": gamma_snu,
        "Gamma_RH_neutrinos_GeV": gamma_nu,
        "Gamma_1loop_gauge_anomaly_GeV": gamma_vv,
        "Gamma_total_GeV": gamma_tot,
        "BR_sneutrinos": [g / gamma_tot for g in gamma_snu],
        "BR_RH_neutrinos": [g / gamma_tot for g in gamma_nu],
        "T_rh_GeV": t_rh,
        "T_max_GKR_analytic_GeV": t_max_gkr,
        "passes_RPV_gravitino_BBN_lt_1p07e11_GeV": bool(t_rh < 1.07e11),
        "N_star": n_star,
        "A_s_NLO": a_s_nlo,
        "n_s_NLO": n_s_nlo,
        "n_s_Planck2018_pull_sigma": (n_s_nlo - 0.9649) / 0.0042,
        "r_NLO": r_nlo,
    }


# =============================================================================
# PART 3 (D3b + C19): EXACT COUPLED BOLTZMANN ODE & C19 RECONCILIATION ROUTES
# =============================================================================
def compute_susy_cp_asymmetry_tensor(Y_flav: np.ndarray, M_N: np.ndarray, regularized: bool = False) -> np.ndarray:
    """
    Computes exact 3x3 Hermitian SUSY 1-loop CP-asymmetry matrices eps^{(i)}_{ab} (a,b in {e,mu,tau}),
    whose diagonal entries equal Covi, Roulet & Vissani (PLB 384, 169 (1996)) flavored eps_{i,a}.
    When regularized=True, includes the Pilaftsis-Underwood (NPB 692, 303 (2004)) width regulator.
    """
    H_nu = Y_flav.conj().T @ Y_flav
    gam_over_M = np.array([float(H_nu[i, i].real) / (4.0 * math.pi) for i in range(3)])
    eps_mat = np.zeros((3, 3, 3), dtype=complex)
    for i in range(3):
        h_ii = float(H_nu[i, i].real)
        for a in range(3):
            for b in range(3):
                ep_ab = 0.0 + 0.0j
                for j in range(3):
                    if j == i:
                        continue
                    x = (M_N[j] / M_N[i]) ** 2
                    f_vert = -math.sqrt(x) * math.log((1.0 + x) / x)
                    if regularized:
                        denom = ((1.0 - x) ** 2) + ((M_N[j] * gam_over_M[j] / M_N[i]) ** 2)
                        s_fac = 2.0 * (1.0 - x) / denom
                    else:
                        s_fac = 2.0 / (1.0 - x)
                    f_tot = f_vert + math.sqrt(x) * s_fac
                    c1 = (Y_flav[a, j] * Y_flav[b, i].conjugate() * H_nu[i, j]) - (Y_flav[a, i] * Y_flav[b, j].conjugate() * H_nu[j, i])
                    c2 = (Y_flav[a, j] * Y_flav[b, i].conjugate() * H_nu[j, i]) - (Y_flav[a, i] * Y_flav[b, j].conjugate() * H_nu[i, j])
                    ep_ab += (c1 * f_tot + c2 * s_fac) / (16.0 * math.pi * h_ii * 1j)
                eps_mat[i, a, b] = ep_ab
    return eps_mat


def solve_single_species_susy_kappa_ode(K_val: float) -> tuple[float, float]:
    """
    Gate 1D benchmark solver: integrates exact SUSY radiation-dominated strong-washout ODE
    d(delta Y)/dz = -D(z) delta Y - dY^{eq}/dz, dY_{B-L}/dz = +D(z) delta Y - W^{ID}(z) Y_{B-L}
    and compares kappa_f(K) against Buchmuller-Di Bari-Plumacher (Annals Phys. 315, 305 (2005)).
    """
    def rhs(z: float, y: np.ndarray) -> list[float]:
        dY, Y_BL = float(y[0]), float(y[1])
        if z < 50.0:
            k1, k2 = float(kn(1, z)), float(kn(2, z))
            D = K_val * z * (k1 / k2)
            dYeq = -Y_SUPER_EQ_0 * 0.5 * (z ** 2) * k1
            W = 0.25 * K_val * (z ** 3) * k1
        else:
            D, dYeq, W = K_val * z, 0.0, 0.0
        return [-D * dY - dYeq, D * dY - W * Y_BL]

    sol = solve_ivp(rhs, (0.05, 30.0), [0.0, 0.0], method="Radau", rtol=1e-11, atol=1e-18)
    kappa_ode = float(sol.y[1, -1]) / Y_SUPER_EQ_0
    zB = 2.0 + 4.0 * (K_val ** 0.13) * math.exp(-2.5 / K_val)
    kappa_bdp = (2.0 / (K_val * zB)) * (1.0 - math.exp(-0.5 * K_val * zB))
    return kappa_ode, kappa_bdp


def evaluate_branch_II_and_c19_closure(
    p_sp25: dict,
    a_inv_at_minf: np.ndarray,
    sympy_spec: dict,
    tanb: float = 2.5,
) -> dict:
    """
    Executes the complete referee-hardened Branch II + C19 analysis:
      (1) Pure thermal 3x3 density-matrix SUSY Boltzmann ODE on Branch II pure-126_H;
      (2) Coupled Starobinsky reheating + momentum-redshifted non-thermal + thermal 3x3
          density-matrix SUSY Boltzmann ODE across xi_snu in [-3, +1], Plus conformal/no-scale
          SUGRA xi_eff = +1/6 comparison;
      (3) Exact algebraic refutation (Weyl multiplicative inequality + Cauchy-Schwarz + global
          optimization) proving (16_F bar{16}_H)^2 / M_* alone cannot realize M_1 = 5.70e12 GeV;
      (4) Quantitative closure of BOTH valid C19 reconciliations:
          - Route I: d=5 Dirac / singlet decoupling of M_D with exact coupled reheating ODE at
            M_1 = 5.6964e12 GeV > T_max = 4.211e12 GeV (capturing the 0.939x gradual-reheating factor);
          - Route II: Thermal resonant N_1-N_2 leptogenesis via (16_F bar{16}_H)^2 / M_* at 100%
            fixed PH16 M_D (hitting exact Planck eta_B = +6.120e-10 at M_1 ~ M_2 = 5.64e8 GeV).
    """
    v = 174.104
    sb = tanb / math.sqrt(1.0 + tanb ** 2)
    vu = v * sb
    m_star_mssm = (4.0 * math.pi * (vu ** 2) / M_PL_RED) * math.sqrt((math.pi ** 2) * G_STAR_MSSM / 90.0) * 1e9

    H = np.array(p_sp25["H"], dtype=float)
    F = np.diag(p_sp25["F_diag"]).astype(float)
    a12, a13, a23 = p_sp25["A_12_13_23"]
    A = np.array([[0.0, a12, a13], [-a12, 0.0, a23], [-a13, -a23, 0.0]], dtype=float)
    M_D = p_sp25["r"] * (H - 3.0 * p_sp25["s"] * F + 1j * p_sp25["c_nu"] * A)
    Y_nu = M_D / vu
    F_inv = np.diag(1.0 / np.array(p_sp25["F_diag"], dtype=float))
    S_nu = M_D @ F_inv @ M_D.T
    s_eig, _ = takagi(S_nu)
    c_R = float(s_eig[2] / (math.sqrt(2.511e-3) * 1.0e-9))

    MR_raw = c_R * np.array(p_sp25["F_diag"], dtype=float)
    order = np.argsort(np.abs(MR_raw))
    M_N = np.abs(MR_raw[order])
    phases = np.where(MR_raw[order] >= 0.0, 1.0 + 0.0j, 1j)
    U_R = np.zeros((3, 3), dtype=complex)
    for col, orig_idx in enumerate(order):
        U_R[orig_idx, col] = phases[col]

    Y_hat = Y_nu @ U_R
    M_nu_check = -(vu ** 2) * (Y_hat @ np.diag(1.0 / M_N) @ Y_hat.T)
    eig_check, _ = takagi(M_nu_check)
    assert abs(float(eig_check[2]) * 1e9 - math.sqrt(2.511e-3)) < 1e-7

    M_e = H - 3.0 * F + 1j * p_sp25["c_e"] * A
    ev_e, Ue = np.linalg.eigh(M_e)
    UeL = Ue[:, np.argsort(np.abs(ev_e))]
    M_D_flav = UeL.conj().T @ M_D
    Y_flav = UeL.conj().T @ Y_hat
    H_nu = Y_flav.conj().T @ Y_flav

    eps_mat = compute_susy_cp_asymmetry_tensor(Y_flav, M_N, regularized=False)
    eps_ia = np.real(np.diagonal(eps_mat, axis1=1, axis2=2))
    eps_unflav = np.sum(eps_ia, axis=1)

    # Gate 3: diagonal lepton & RH-neutrino phase-reparameterization invariance of eps_ia!
    P_L_test = np.diag([cmath.exp(0.73j), cmath.exp(-1.41j), cmath.exp(2.19j)])
    P_R_test = np.diag([1.0, -1.0, 1.0])  # real signs preserving real positive Majorana masses M_N
    eps_rephased = np.real(np.diagonal(compute_susy_cp_asymmetry_tensor(P_L_test @ Y_flav @ P_R_test, M_N, False), axis1=1, axis2=2))
    assert float(np.max(np.abs(eps_rephased - eps_ia))) < 1e-15

    K_ia = np.array([[(abs(Y_flav[a, i]) ** 2) * (vu ** 2) / (M_N[i] * 1e-9 * m_star_mssm) for a in range(3)] for i in range(3)])
    K_tot = np.sum(K_ia, axis=1)
    Gamma_rest = np.array([float(H_nu[i, i].real) * M_N[i] / (4.0 * math.pi) for i in range(3)])
    P_proj = [np.outer(Y_flav[:, i], Y_flav[:, i].conj()) / float(H_nu[i, i].real) for i in range(3)]

    C_2f_in_3 = np.array(sympy_spec["C_MSSM_no_mu_2flavor_in_3basis"], dtype=float)
    C_3f = np.array(sympy_spec["C_MSSM_no_mu_3flavor"], dtype=float)
    H_rad_pref = math.sqrt((math.pi ** 2) * G_STAR_MSSM / 90.0) / M_PL_RED
    T_mu_eq = 1.0e9 * (1.0 + tanb ** 2)
    T_tau_eq = T_mu_eq * ((1.7462 / 0.10272) ** 2)
    c_dec_mu = H_rad_pref * T_mu_eq
    c_dec_tau = H_rad_pref * T_tau_eq

    def pack_herm(M3: np.ndarray) -> list[float]:
        return [
            float(M3[0, 0].real), float(M3[1, 1].real), float(M3[2, 2].real),
            float(M3[0, 1].real), float(M3[0, 1].imag),
            float(M3[0, 2].real), float(M3[0, 2].imag),
            float(M3[1, 2].real), float(M3[1, 2].imag),
        ]

    def unpack_herm(v9) -> np.ndarray:
        dee, dmm, dtt, rem, iem, ret, iet, rmt, imt = v9
        return np.array([
            [dee, rem + 1j * iem, ret + 1j * iet],
            [rem - 1j * iem, dmm, rmt + 1j * imt],
            [ret - 1j * iet, rmt - 1j * imt, dtt],
        ], dtype=complex)

    def apply_spectator_3x3(D_mat: np.ndarray, T_val: float) -> np.ndarray:
        # Smooth transition at T_mu between 2-flavor (y_mu, y_s out of eq) and 3-flavor (y_mu, y_s in eq):
        w3 = 1.0 / (1.0 + (T_val / T_mu_eq) ** 2)
        C_eff = (1.0 - w3) * C_2f_in_3 + w3 * C_3f
        out_m = D_mat.copy()
        diag_w = -(C_eff @ np.real(np.diag(D_mat)))
        for a in range(3):
            out_m[a, a] = diag_w[a]
        return out_m

    # --- (1) Pure thermal radiation-dominated 3x3 density-matrix SUSY Boltzmann ODE ---
    def solve_pure_thermal_branch2() -> dict:
        lnT_init = math.log(10.0 * M_N[2])
        lnT_fin = math.log(M_N[0] / 25.0)
        # Integrate wrt u = ln(T_init / T) in [0, ln(T_init / T_fin)] where du = dN in rad domination!
        u_max = lnT_init - lnT_fin

        def rhs_th(u: float, y: np.ndarray) -> list[float]:
            T = math.exp(lnT_init - u)
            h_rad = H_rad_pref * (T ** 2)
            dY = [float(y[0]), float(y[1]), float(y[2])]
            D_mat = unpack_herm(y[3:12])
            w_comb = apply_spectator_3x3(D_mat, T)
            ddY = []
            src_m = np.zeros((3, 3), dtype=complex)
            wash_m = np.zeros((3, 3), dtype=complex)
            for i in range(3):
                zi = M_N[i] / T
                if zi < 50.0:
                    k1, k2 = float(kn(1, zi)), float(kn(2, zi))
                    rk = k1 / k2
                    dYeq_du = -Y_SUPER_EQ_0 * 0.5 * (zi ** 2) * k1 * zi
                    gam_D = (Gamma_rest[i] * rk) / h_rad
                    W_ov_H = 0.25 * (Gamma_rest[i] / h_rad) * (zi ** 2) * k1
                else:
                    dYeq_du, gam_D, W_ov_H = 0.0, (Gamma_rest[i] * (1.0 - 1.5 / zi)) / h_rad, 0.0
                dec_flux = gam_D * dY[i]
                ddY.append(-dec_flux - dYeq_du)
                src_m += (-eps_mat[i]) * dec_flux
                wash_m += 0.5 * W_ov_H * (P_proj[i] @ w_comb + w_comb @ P_proj[i])
            dec_rates = np.array([
                [0.0, c_dec_mu * T, c_dec_tau * T],
                [c_dec_mu * T, 0.0, c_dec_tau * T],
                [c_dec_tau * T, c_dec_tau * T, 0.0],
            ]) / h_rad
            dD = src_m - wash_m - dec_rates * D_mat
            return ddY + pack_herm(dD)

        sol_th = solve_ivp(rhs_th, (0.0, u_max), [0.0] * 12, method="Radau", rtol=1e-9, atol=1e-18, max_step=0.05)
        D_f = unpack_herm(sol_th.y[3:12, -1])
        y_flav = [float(D_f[a, a].real) for a in range(3)]
        eta_b = ETA_PER_YBL * sum(y_flav)
        return {
            "Y_Delta_final_e_mu_tau": y_flav,
            "eta_B_pure_thermal_ODE": eta_b,
            "ratio_vs_Planck": eta_b / ETA_B_PLANCK,
        }

    pure_thermal_res = solve_pure_thermal_branch2()

    # --- (2) Coupled Starobinsky reheating + momentum-redshifted NT + thermal 3x3 Boltzmann ODE ---
    def solve_coupled_reheating_branch2(xi_snu_val: float, xi_other_val: float = 0.0, m_other_GeV: float = 150e3) -> dict:
        reh = compute_starobinsky_reheating_and_cmb(
            98, xi_other_val, M_N, xi_snu_val, G_STAR_MSSM,
            m_other_scalar_GeV=m_other_GeV, a_inv_at_minf=a_inv_at_minf,
        )
        gam_tot = reh["Gamma_total_GeV"]
        h_end = reh["H_end_GeV"]
        br_i = [reh["BR_sneutrinos"][i] + reh["BR_RH_neutrinos"][i] for i in range(3)]
        p_inj = [math.sqrt(max(0.25 * (M_INF_GEV ** 2) - (M_N[i] ** 2), 0.0)) for i in range(3)]

        rho_phi_0 = 3.0 * (M_PL_RED ** 2) * (h_end ** 2)
        e_phi_0 = rho_phi_0 / (M_INF_GEV ** 4)
        dn0 = 1.0e-5
        e_rad_0 = (gam_tot / h_end) * e_phi_0 * dn0
        t0_i = (30.0 * e_rad_0 * math.exp(-4.0 * dn0) * (M_INF_GEV ** 4) / ((math.pi ** 2) * G_STAR_MSSM)) ** 0.25
        s0_com = (2.0 * math.pi ** 2 / 45.0) * G_STAR_MSSM * ((t0_i / M_INF_GEV) ** 3) * math.exp(3.0 * dn0)

        # State y (20 vars):
        #   0: E_phi, 1: E_R,
        #   2..4: dX_th[0..2] (thermal departure X_th - X_eq),
        #   5..7: X_nt[0..2] (non-thermal comoving number density from phi decay),
        #   8..10: u_nt[0..2] (bounded dimensionless mean momentum <p/M_inf> in [0, 0.5]!),
        #   11..19: Hermitian 3x3 D_mat
        dX_th0 = []
        for mn in M_N:
            z0 = mn / t0_i
            yeq0 = Y_SUPER_EQ_0 * 0.5 * (z0 ** 2) * float(kn(2, z0)) if z0 < 50.0 else 0.0
            dX_th0.append(-yeq0 * s0_com)
        X_nt0 = [2.0 * br_i[i] * (gam_tot / h_end) * e_phi_0 * dn0 for i in range(3)]
        u_nt0 = [p_inj[i] / M_INF_GEV for i in range(3)]
        y0 = [e_phi_0 * (1.0 - gam_tot / h_end * dn0), e_rad_0] + dX_th0 + X_nt0 + u_nt0 + [0.0] * 9

        n_reh_est = (2.0 / 3.0) * math.log(max(h_end / gam_tot, 1.0))
        n_extra = max(4.5, math.log(max(reh["T_rh_GeV"] / (M_N[0] / 18.0), 2.0)))
        n_max = n_reh_est + n_extra

        def rhs_c(n_ef: float, y: np.ndarray) -> list[float]:
            ep = max(float(y[0]), 0.0)
            er = max(float(y[1]), 1e-120)
            dX_th = [float(y[2 + i]) for i in range(3)]
            X_nt = [max(float(y[5 + i]), 0.0) for i in range(3)]
            u_nt = [max(float(y[8 + i]), 0.0) for i in range(3)]
            D_mat = unpack_herm(y[11:20])

            rp = ep * math.exp(-3.0 * n_ef) * (M_INF_GEV ** 4)
            rr = er * math.exp(-4.0 * n_ef) * (M_INF_GEV ** 4)
            T = (30.0 * rr / ((math.pi ** 2) * G_STAR_MSSM)) ** 0.25
            h_val = math.sqrt((rp + rr) / (3.0 * M_PL_RED ** 2))
            s_com = (2.0 * math.pi ** 2 / 45.0) * G_STAR_MSSM * ((T / M_INF_GEV) ** 3) * math.exp(3.0 * n_ef)

            dep = -(gam_tot / h_val) * float(y[0])
            # On Branch II pure-126_H, Gamma_{N_i} >= 1.5e5 GeV >> Gamma_phi, so all phi decays heat the bath promptly:
            der = math.exp(n_ef) * (gam_tot / h_val) * float(y[0])
            dln_er = der / er
            dz_ov_z = 1.0 - 0.25 * dln_er
            w_comb = apply_spectator_3x3(D_mat, T)

            ddX_th, dX_nt, du_nt = [], [], []
            src_m = np.zeros((3, 3), dtype=complex)
            wash_m = np.zeros((3, 3), dtype=complex)

            for i in range(3):
                p_mean = u_nt[i] * M_INF_GEV
                e_mean = math.sqrt((M_N[i] ** 2) + (p_mean ** 2))
                gam_nt_ov_h = min((Gamma_rest[i] * (M_N[i] / e_mean)) / h_val, 1.0e5)
                zi = M_N[i] / max(T, 1e-30)
                src_phi = 2.0 * br_i[i] * (gam_tot / h_val) * float(y[0])
                dec_nt = gam_nt_ov_h * float(y[5 + i])
                dX_nt.append(src_phi - dec_nt)
                du_nt.append(-float(y[8 + i]) + ((p_inj[i] / M_INF_GEV) - float(y[8 + i])) * (src_phi / (X_nt[i] + 1.0)))

                if zi < 50.0:
                    k1, k2 = float(kn(1, zi)), float(kn(2, zi))
                    rk = k1 / k2
                    X_eq_i = s_com * Y_SUPER_EQ_0 * 0.5 * (zi ** 2) * k2
                    dX_eq_i = X_eq_i * (0.75 * dln_er - zi * rk * dz_ov_z)
                    gam_th_ov_H = min((Gamma_rest[i] * rk) / h_val, 1.0e5)
                    W_ov_H = 0.25 * (Gamma_rest[i] / h_val) * (zi ** 2) * k1
                else:
                    dX_eq_i = 0.0
                    gam_th_ov_H = min((Gamma_rest[i] * (1.0 - 1.5 / zi)) / h_val, 1.0e5)
                    W_ov_H = 0.0

                dec_th = gam_th_ov_H * dX_th[i]
                ddX_th.append(-dec_th - dX_eq_i)
                src_m += (-eps_mat[i]) * (dec_th + dec_nt)
                wash_m += 0.5 * W_ov_H * (P_proj[i] @ w_comb + w_comb @ P_proj[i])

            dec_rates = np.array([
                [0.0, c_dec_mu * T, c_dec_tau * T],
                [c_dec_mu * T, 0.0, c_dec_tau * T],
                [c_dec_tau * T, c_dec_tau * T, 0.0],
            ]) / h_val
            dD = src_m - wash_m - dec_rates * D_mat
            return [dep, der] + ddX_th + dX_nt + du_nt + pack_herm(dD)

        sol_c = solve_ivp(rhs_c, (dn0, n_max), y0, method="Radau", rtol=1e-8, atol=1e-18, max_step=0.06)
        er_f = float(sol_c.y[1, -1])
        T_f = (30.0 * er_f * math.exp(-4.0 * n_max) * (M_INF_GEV ** 4) / ((math.pi ** 2) * G_STAR_MSSM)) ** 0.25
        s_com_f = (2.0 * math.pi ** 2 / 45.0) * G_STAR_MSSM * ((T_f / M_INF_GEV) ** 3) * math.exp(3.0 * n_max)
        D_fin = unpack_herm(sol_c.y[11:20, -1]) / s_com_f
        y_flav_f = [float(D_fin[a, a].real) for a in range(3)]
        eta_b = ETA_PER_YBL * sum(y_flav_f)

        T_traj = []
        max_gamID_N3_over_H = 0.0
        for nv, ep_v, er_v in zip(sol_c.t, sol_c.y[0], sol_c.y[1]):
            rp = max(float(ep_v), 0.0) * math.exp(-3.0 * float(nv)) * (M_INF_GEV ** 4)
            rr = max(float(er_v), 1e-120) * math.exp(-4.0 * float(nv)) * (M_INF_GEV ** 4)
            Tv = (30.0 * rr / ((math.pi ** 2) * G_STAR_MSSM)) ** 0.25
            T_traj.append(Tv)
            hv = math.sqrt((rp + rr) / (3.0 * M_PL_RED ** 2))
            z3 = M_N[2] / Tv
            if z3 < 40.0:
                # Gamma_ID / H = 2 * W_ID / H:
                max_gamID_N3_over_H = max(max_gamID_N3_over_H, 0.5 * (Gamma_rest[2] / hv) * (z3 ** 2) * float(kn(1, z3)))

        return {
            "reheating": reh,
            "T_max_ODE_GeV": max(T_traj),
            "max_GammaID_N3_over_H_pre_Trh": max_gamID_N3_over_H,
            "N3_thermalizes_pre_Trh_then_entropy_diluted": bool(max_gamID_N3_over_H > 1.0),
            "Y_Delta_final_e_mu_tau": y_flav_f,
            "eta_B_total": eta_b,
            "ratio_vs_Planck": eta_b / ETA_B_PLANCK,
        }

    res_xi0 = solve_coupled_reheating_branch2(0.0, 0.0)
    reh_conformal_sugra = compute_starobinsky_reheating_and_cmb(
        98, 1.0 / 6.0, M_N, 1.0 / 6.0, G_STAR_MSSM,
        m_other_scalar_GeV=150e3, a_inv_at_minf=a_inv_at_minf, include_sugra_gaugino_anom=True,
    )

    xi_scan = {}
    for xi_t in (0.0, -0.5, -1.0, -2.0, -3.0, +0.5, +1.0):
        rt = res_xi0 if xi_t == 0.0 else solve_coupled_reheating_branch2(xi_t, 0.0)
        xi_scan[f"xi_snu_{xi_t:+.1f}"] = {
            "bar_xi_sc": rt["reheating"]["bar_xi_sc"],
            "passes_induced_gravity": rt["reheating"]["passes_all6_induced_gravity_bounds_lt_0p11859"],
            "T_rh_GeV": rt["reheating"]["T_rh_GeV"],
            "T_max_ODE_GeV": rt["T_max_ODE_GeV"],
            "passes_gravitino_BBN": rt["reheating"]["passes_RPV_gravitino_BBN_lt_1p07e11_GeV"],
            "N_star": round(rt["reheating"]["N_star"], 4),
            "n_s_NLO": round(rt["reheating"]["n_s_NLO"], 6),
            "r_NLO": round(rt["reheating"]["r_NLO"], 6),
            "eta_B": rt["eta_B_total"],
            "ratio_vs_Planck": round(rt["ratio_vs_Planck"], 4),
        }

    # --- (3) [C1] Exact Algebraic Ceiling on (16_F bar{16}_H)^2 / M_* at Fixed PH16 M_D ---
    u_svd, sig_md_desc, _ = np.linalg.svd(M_D_flav)
    sig_md = sig_md_desc[::-1]  # ascending: sigma_1 <= sigma_2 <= sigma_3
    u1_min = u_svd[:, 2]
    det_md = float(abs(np.linalg.det(M_D_flav)))
    assert det_md > 0.1  # M_D is strictly invertible!

    dm21 = 7.42e-5
    dm31 = 2.511e-3
    # Weyl multiplicative singular-value bound M_1 <= sigma_2(M_D)*sigma_3(M_D)/sqrt(dm21)
    # and exact Takagi-Ostrowski symmetric-congruence bound M_1 <= sigma_2(M_D)^2/sqrt(dm21)
    # BOTH hold for ARBITRARY unitary U_PMNS and ARBITRARY m_1 > 0:
    m1_weyl_universal_ceiling = float(sig_md[1] * sig_md[2] / (math.sqrt(dm21) * 1e-9))
    m1_takagi_ostrowski_universal_ceiling = float((sig_md[1] ** 2) / (math.sqrt(dm21) * 1e-9))
    assert m1_takagi_ostrowski_universal_ceiling < m1_weyl_universal_ceiling < 5.6964442355e12

    s12, s13, s23 = math.sqrt(0.304), math.sqrt(0.0222), math.sqrt(0.573)
    c12, c13, c23 = math.sqrt(1.0 - s12 ** 2), math.sqrt(1.0 - s13 ** 2), math.sqrt(1.0 - s23 ** 2)

    def eval_mr_at_fixed_md(x):
        l_m1, dcp, a21, a31 = x
        m1_ev = 10.0 ** l_m1
        m2_ev = math.sqrt(m1_ev ** 2 + dm21)
        m3_ev = math.sqrt(m1_ev ** 2 + dm31)
        m1, m2, m3 = m1_ev * 1e-9, m2_ev * 1e-9, m3_ev * 1e-9
        ed = cmath.exp(1j * dcp)
        U_pmns = np.array([
            [c12 * c13, s12 * c13, s13 * ed.conjugate()],
            [-s12 * c23 - c12 * s23 * s13 * ed, c12 * c23 - s12 * s23 * s13 * ed, s23 * c13],
            [s12 * s23 - c12 * c23 * s13 * ed, -c12 * s23 - s12 * c23 * s13 * ed, c23 * c13],
        ], dtype=complex) @ np.diag([1.0, cmath.exp(0.5j * a21), cmath.exp(0.5j * a31)])
        Mnu = U_pmns.conj() @ np.diag([m1, m2, m3]) @ U_pmns.conj().T
        cs_bound = float((sig_md[0] ** 2) / max(float(abs(np.vdot(u1_min, Mnu @ u1_min.conj()))), 1e-35))
        Mnu_inv = U_pmns @ np.diag([1.0 / m1, 1.0 / m2, 1.0 / m3]) @ U_pmns.T
        MR = -M_D_flav.T @ Mnu_inv @ M_D_flav
        svals = np.sort(np.linalg.svd(MR, compute_uv=False))
        return svals, cs_bound, m1_ev + m2_ev + m3_ev, MR

    # Global max M_1 under Planck sum(m_nu) <= 0.12 eV (log10(m1/eV) <= -1.522),
    # including a targeted search in the narrow Majorana cancellation funnel log10(m1/eV) in [-3.15, -2.35]:
    best_x_all = None
    best_m1_all = -1.0
    for bounds_all, seed_all in [
        ([(-9.0, -1.522), (-math.pi, math.pi), (-2 * math.pi, 2 * math.pi), (-2 * math.pi, 2 * math.pi)], 42),
        ([(-3.15, -2.35), (-math.pi, math.pi), (-2 * math.pi, 2 * math.pi), (-2 * math.pi, 2 * math.pi)], 17),
        ([(-3.15, -2.35), (-math.pi, math.pi), (-2 * math.pi, 2 * math.pi), (-2 * math.pi, 2 * math.pi)], 99),
    ]:
        de_cand = differential_evolution(
            lambda x: 1e12 if eval_mr_at_fixed_md(x)[0][2] > M_PL_RED else -eval_mr_at_fixed_md(x)[0][0],
            bounds_all, seed=seed_all, maxiter=100, popsize=16, polish=False,
        )
        nm_cand = minimize(
            lambda x: 1e12 if (x[0] > -1.522 or eval_mr_at_fixed_md(x)[0][2] > M_PL_RED) else -eval_mr_at_fixed_md(x)[0][0],
            de_cand.x, method="Nelder-Mead", options={"maxiter": 1500, "xatol": 1e-10, "fatol": 1e-10},
        )
        sv_c, _, _, _ = eval_mr_at_fixed_md(nm_cand.x)
        if sv_c[2] <= M_PL_RED and float(sv_c[0]) > best_m1_all:
            best_m1_all = float(sv_c[0])
            best_x_all = nm_cand.x
    assert best_x_all is not None
    sv_max_all, cs_max_all, sm_max_all, _ = eval_mr_at_fixed_md(best_x_all)
    assert sv_max_all[0] <= m1_takagi_ostrowski_universal_ceiling * (1.0 + 1e-9)

    # Hierarchical GUT-seesaw ceiling (requiring M_3 >= 1e13 GeV, away from the fine-tuned M_3=7e10 GeV cancellation):
    res_max_hier = differential_evolution(
        lambda x: 1e12 if (eval_mr_at_fixed_md(x)[0][2] > M_PL_RED or eval_mr_at_fixed_md(x)[0][2] < 1.0e13) else -eval_mr_at_fixed_md(x)[0][0],
        [(-9.0, -1.522), (-math.pi, math.pi), (-2 * math.pi, 2 * math.pi), (-2 * math.pi, 2 * math.pi)],
        seed=24, maxiter=80, popsize=14, polish=False,
    )
    nm_max_hier = minimize(
        lambda x: 1e12 if (x[0] > -1.522 or eval_mr_at_fixed_md(x)[0][2] > M_PL_RED or eval_mr_at_fixed_md(x)[0][2] < 1.0e13) else -eval_mr_at_fixed_md(x)[0][0],
        res_max_hier.x, method="Nelder-Mead", options={"maxiter": 800},
    )
    sv_max_hier, cs_max_hier, _, _ = eval_mr_at_fixed_md(nm_max_hier.x)
    assert sv_max_hier[0] < 1.0e9 and sv_max_all[0] < 5.0e10

    # --- (4A) C19 Resolution Route I: d=5 Dirac / Singlet Decoupling of M_D (Non-Thermal M_1 = 5.70e12 GeV) ---
    # Integrate exact coupled reheating ODE for M_1 = 5.6964e12 GeV > T_max = 4.211e12 GeV!
    M1_p24 = 5.6964442355e12
    reh_r1 = compute_starobinsky_reheating_and_cmb(
        98, 0.0, np.array([M1_p24, 1.85496e14, 5.0e14]), 0.0, G_STAR_MSSM,
        m_other_scalar_GeV=150e3, a_inv_at_minf=a_inv_at_minf,
    )
    br1_tot = reh_r1["BR_sneutrinos"][0] + reh_r1["BR_RH_neutrinos"][0]
    gam_tot_r1 = reh_r1["Gamma_total_GeV"]
    h_end_r1 = reh_r1["H_end_GeV"]
    # Choose benchmark weak Yukawa tilde{m}_1 = 1e-3 eV (zero washout since M_1 > T_max):
    gamma_rest_1 = (1.0e-12 * (M1_p24 ** 2)) / (4.0 * math.pi * (vu ** 2))
    p_inj_1 = math.sqrt(0.25 * (M_INF_GEV ** 2) - (M1_p24 ** 2))

    e_phi_0_r1 = 3.0 * (M_PL_RED ** 2) * (h_end_r1 ** 2) / (M_INF_GEV ** 4)
    dn0_r1 = 1.0e-5
    er0_r1 = (1.0 - br1_tot) * (gam_tot_r1 / h_end_r1) * e_phi_0_r1 * dn0_r1
    x1_0 = 2.0 * br1_tot * (gam_tot_r1 / h_end_r1) * e_phi_0_r1 * dn0_r1
    u1_0 = p_inj_1 / M_INF_GEV
    n_max_r1 = 21.0

    def rhs_r1(n_ef: float, y: np.ndarray) -> list[float]:
        ep = max(float(y[0]), 0.0)
        er = max(float(y[1]), 1e-120)
        x1 = max(float(y[2]), 0.0)
        u1 = max(float(y[3]), 0.0)
        rp = ep * math.exp(-3.0 * n_ef) * (M_INF_GEV ** 4)
        rr = er * math.exp(-4.0 * n_ef) * (M_INF_GEV ** 4)
        p_m = u1 * M_INF_GEV
        e_m = math.sqrt((M1_p24 ** 2) + (p_m ** 2))
        rn1 = e_m * x1 * math.exp(-3.0 * n_ef) * (M_INF_GEV ** 3)
        hv = math.sqrt((rp + rn1 + rr) / (3.0 * M_PL_RED ** 2))
        gam_d_ov_h = (gamma_rest_1 * (M1_p24 / e_m)) / hv
        src1 = 2.0 * br1_tot * (gam_tot_r1 / hv) * float(y[0])
        dec1 = gam_d_ov_h * float(y[2])
        return [
            -(gam_tot_r1 / hv) * float(y[0]),
            math.exp(n_ef) * ((1.0 - br1_tot) * (gam_tot_r1 / hv) * float(y[0]) + (e_m / M_INF_GEV) * dec1),
            src1 - dec1,
            -float(y[3]) + ((p_inj_1 / M_INF_GEV) - float(y[3])) * (src1 / (x1 + 1.0)),
            dec1,  # unit-eps yield accumulator!
        ]

    sol_r1 = solve_ivp(rhs_r1, (dn0_r1, n_max_r1), [e_phi_0_r1 * (1.0 - gam_tot_r1 / h_end_r1 * dn0_r1), er0_r1, x1_0, u1_0, 0.0], method="Radau", rtol=1e-10, atol=1e-18, max_step=0.05)
    T_f_r1 = (30.0 * float(sol_r1.y[1, -1]) * math.exp(-4.0 * n_max_r1) * (M_INF_GEV ** 4) / ((math.pi ** 2) * G_STAR_MSSM)) ** 0.25
    s_com_r1 = (2.0 * math.pi ** 2 / 45.0) * G_STAR_MSSM * ((T_f_r1 / M_INF_GEV) ** 3) * math.exp(3.0 * n_max_r1)
    Y_NT_r1_ode = float(sol_r1.y[4, -1]) / s_com_r1
    Y_NT_r1_inst = 2.0 * br1_tot * (3.0 * reh_r1["T_rh_GeV"]) / (4.0 * M_INF_GEV)
    gradual_factor_r1 = Y_NT_r1_ode / Y_NT_r1_inst
    T_max_r1_ode = max(
        (30.0 * max(float(er), 0.0) * math.exp(-4.0 * float(nv)) * (M_INF_GEV ** 4) / ((math.pi ** 2) * G_STAR_MSSM)) ** 0.25
        for nv, er in zip(sol_r1.t, sol_r1.y[1])
    )
    assert M1_p24 > T_max_r1_ode  # Genuinely never thermalizes!
    eps1_req_r1 = ETA_B_PLANCK / (ETA_PER_YBL * Y_NT_r1_ode)
    eps1_DI_susy = (3.0 / (8.0 * math.pi)) * M1_p24 * (50.361e-12) / (vu ** 2)
    assert eps1_req_r1 < eps1_DI_susy

    # --- (4B) C19 Resolution Route II: Thermal Resonant N_1-N_2 Leptogenesis at Fixed PH16 M_D ---
    def eval_route2_resonant_point(x_vec: list[float] | np.ndarray) -> dict:
        svals, cs_b, sum_mnu_ev, MR_sym = eval_mr_at_fixed_md(x_vec)
        M_N_r2, U_R_r2 = exact_takagi_sym(MR_sym)
        # Gate 3 seesaw reconstruction check:
        Mnu_rec = -(M_D_flav @ U_R_r2) @ np.diag(1.0 / M_N_r2) @ (M_D_flav @ U_R_r2).T
        eig_r2, _ = takagi(Mnu_rec)
        assert abs(float(np.sum(eig_r2)) * 1e9 - sum_mnu_ev) < 1e-6

        Y_r2 = (M_D_flav @ U_R_r2) / vu
        eps_m_r2 = compute_susy_cp_asymmetry_tensor(Y_r2, M_N_r2, regularized=True)
        eps_ia_r2 = np.real(np.diagonal(eps_m_r2, axis1=1, axis2=2))
        K_ia_r2 = np.array([[(abs(Y_r2[a, i]) ** 2) * (vu ** 2) / (M_N_r2[i] * 1e-9 * m_star_mssm) for a in range(3)] for i in range(3)])
        K_tot_r2 = np.sum(K_ia_r2, axis=1)
        P_ia_r2 = K_ia_r2 / K_tot_r2[:, None]
        H_r2 = Y_r2.conj().T @ Y_r2
        gam_ov_m_r2 = [float(H_r2[i, i].real) / (4.0 * math.pi) for i in range(3)]
        M_ref = M_N_r2[0]

        def ode_3f_r2(z: float, y: np.ndarray) -> list[float]:
            dY1, dY2 = float(y[0]), float(y[1])
            Yd = y[2:5]
            D_v, W_v, ddY = [], [], []
            for idx_n, zn in [(0, z), (1, z * (M_N_r2[1] / M_ref))]:
                if zn < 50.0:
                    k1, k2 = float(kn(1, zn)), float(kn(2, zn))
                    Dn = K_tot_r2[idx_n] * (M_N_r2[idx_n] / M_ref) * zn * (k1 / k2)
                    dYeq = -Y_SUPER_EQ_0 * 0.5 * (zn ** 2) * k1 * (M_N_r2[idx_n] / M_ref)
                    Wn = 0.25 * K_tot_r2[idx_n] * (zn ** 3) * k1 * (M_N_r2[idx_n] / M_ref)
                else:
                    Dn, dYeq, Wn = K_tot_r2[idx_n] * (M_N_r2[idx_n] / M_ref) * zn, 0.0, 0.0
                D_v.append(Dn)
                W_v.append(Wn)
                ddY.append(-Dn * float(y[idx_n]) - dYeq)
            wash_c = -(C_3f @ Yd)
            dYd = -eps_ia_r2[0] * D_v[0] * dY1 - eps_ia_r2[1] * D_v[1] * dY2 - (W_v[0] * P_ia_r2[0] + W_v[1] * P_ia_r2[1]) * wash_c
            return [ddY[0], ddY[1], float(dYd[0]), float(dYd[1]), float(dYd[2])]

        sol_r2 = solve_ivp(ode_3f_r2, (0.05, 25.0), [0.0] * 5, method="Radau", rtol=1e-9, atol=1e-17)
        eta_b_r2 = ETA_PER_YBL * float(np.sum(sol_r2.y[2:5, -1]))
        delta_12 = float((M_N_r2[1] - M_N_r2[0]) / M_N_r2[0])
        return {
            "pmns_input_log10m1_dcp_a21_a31": [float(v_x) for v_x in x_vec],
            "m1_meV": (10.0 ** float(x_vec[0])) * 1e3,
            "sum_m_nu_eV": sum_mnu_ev,
            "passes_Planck_sum_mnu_lt_0p12eV": bool(sum_mnu_ev < 0.12),
            "M_N_GeV": [float(x) for x in M_N_r2],
            "M12_below_Trh_xi0": bool(M_N_r2[1] < res_xi0["reheating"]["T_rh_GeV"]),
            "M12_in_3flavor_regime_below_Tmu": bool(M_N_r2[1] < T_mu_eq),
            "delta_12_rel_mass_splitting": delta_12,
            "Gamma1_over_M1": gam_ov_m_r2[0],
            "deltaM_over_Gamma1_perturbative_ratio": delta_12 / gam_ov_m_r2[0],
            "eps_1_e_mu_tau": eps_ia_r2[0].tolist(),
            "eps_2_e_mu_tau": eps_ia_r2[1].tolist(),
            "K_1_e_mu_tau": K_ia_r2[0].tolist(),
            "K_2_e_mu_tau": K_ia_r2[1].tolist(),
            "eta_B_3flavor_ODE": eta_b_r2,
            "ratio_vs_Planck": eta_b_r2 / ETA_B_PLANCK,
        }

    # Refine exact Planck closure along the verified Route II resonant ray:
    x_deg_anchor = np.array([-3.03500684, -1.47131100, -4.97975346, 6.23832383])
    x_planck_seed = np.array([-3.0350029586469622, -1.471310948774902, -4.979757031962653, 6.238311664546149])
    dx_ray = x_planck_seed - x_deg_anchor
    t_exact = brentq(lambda tt: eval_route2_resonant_point(x_deg_anchor + tt * dx_ray)["eta_B_3flavor_ODE"] - ETA_B_PLANCK, 0.5, 1.5, xtol=1e-6)
    route2_planck_closure = eval_route2_resonant_point(x_deg_anchor + t_exact * dx_ray)
    route2_peak_point = eval_route2_resonant_point(x_deg_anchor + 0.10 * dx_ray)
    assert abs(route2_planck_closure["eta_B_3flavor_ODE"] / ETA_B_PLANCK - 1.0) < 1e-3
    assert route2_planck_closure["deltaM_over_Gamma1_perturbative_ratio"] > 20.0

    K2_perp = float(K_ia[1, 0] + K_ia[1, 1])
    w_e_proj = float(abs(Y_flav[0, 1]) ** 2 / (abs(Y_flav[0, 1]) ** 2 + abs(Y_flav[1, 1]) ** 2))

    return {
        "m_star_MSSM_at_tanb2p5_eV": m_star_mssm,
        "m_star_MSSM_over_sin2beta_eV": m_star_mssm / (sb ** 2),
        "Y_super_eq_relativistic": Y_SUPER_EQ_0,
        "M_N_pure126_GeV": [float(x) for x in M_N],
        "eps_ia_pure126": eps_ia.tolist(),
        "eps_unflav_pure126": [float(x) for x in eps_unflav],
        "K_ia_pure126_corrected": K_ia.tolist(),
        "K_tot_pure126_corrected": [float(x) for x in K_tot],
        "two_flavor_decoherence_diagnosis_pure126": {
            "epistemic_status": "PROVEN NO-GO (non-resonant pure-126_H M_R = c_R F_diag on Branch II)",
            "T_mu_equilibrium_MSSM_tb2p5_GeV": T_mu_eq,
            "M_N2_GeV": float(M_N[1]),
            "M_N2_above_T_mu_2flavor_regime": bool(M_N[1] > T_mu_eq),
            "K2_perp_coherent_e_plus_mu": K2_perp,
            "e_projection_weight_in_perp": w_e_proj,
            "pure_thermal_3x3_ODE": pure_thermal_res,
            "coupled_Starobinsky_xi0_3x3_ODE": res_xi0,
        },
        "sugra_frame_comparison_at_BranchII": {
            "Jordan_minimal_xi0_nonminimal_Kahler_104scalars": res_xi0["reheating"],
            "Conformal_NoScale_SUGRA_xi_1_6_with_gaugino_anomaly": reh_conformal_sugra,
        },
        "xi_snu_coupled_ODE_scan_pure126": xi_scan,
        "c1_algebraic_theorem_dim5_Majorana_only": {
            "epistemic_status": "PROVEN NO-GO (for lifting M_1 to Paper 24's 5.70e12 GeV via (16_F bar{16}_H)^2 / M_* alone)",
            "sigma_M_D_GeV": [float(x) for x in sig_md],
            "abs_det_M_D_GeV3": det_md,
            "zero_Casas_Ibarra_R_freedom_identity": "M_R = -M_D^T M_nu^{-1} M_D (unique once M_D and M_nu are fixed)",
            "universal_Weyl_singular_value_ceiling_any_U_any_m1_GeV": m1_weyl_universal_ceiling,
            "universal_Takagi_Ostrowski_congruence_ceiling_any_U_any_m1_GeV": m1_takagi_ostrowski_universal_ceiling,
            "global_max_M1_physical_PMNS_Planck_sum_mnu_GeV": float(sv_max_all[0]),
            "M2_M3_at_global_max_M1_GeV": [float(sv_max_all[1]), float(sv_max_all[2])],
            "hierarchical_GUT_seesaw_ceiling_M3_ge_1e13_GeV": float(sv_max_hier[0]),
            "Cauchy_Schwarz_ceiling_at_hierarchical_opt_GeV": cs_max_hier,
        },
        "c19_reconciliation_Route_I_Dirac_or_Singlet_Decoupled_MD": {
            "epistemic_status": "CONDITIONAL (requires Spin(10) d=5 Dirac operator (16_F bar{16}_H)(10_H 16_H)/M_* or singlet double/inverse seesaw decoupling M_D from M_u, plus Jordan-minimal xi=0 Kahler coupling)",
            "M1_GeV": M1_p24,
            "T_rh_MSSM_xi0_GeV": reh_r1["T_rh_GeV"],
            "T_max_ODE_GeV": T_max_r1_ode,
            "M1_over_Tmax": M1_p24 / T_max_r1_ode,
            "never_thermalizes_M1_gt_Tmax": bool(M1_p24 > T_max_r1_ode),
            "BR_phi_to_snu1_pair_xi0": reh_r1["BR_sneutrinos"][0],
            "BR_phi_to_N1_pair_xi0": reh_r1["BR_RH_neutrinos"][0],
            "Y_NT_instantaneous_estimate": Y_NT_r1_inst,
            "Y_NT_exact_coupled_ODE": Y_NT_r1_ode,
            "gradual_reheating_dilution_factor_ODE_over_inst": gradual_factor_r1,
            "required_abs_eps1_for_Planck_etaB": eps1_req_r1,
            "Davidson_Ibarra_SUSY_max_eps1_at_M1": eps1_DI_susy,
            "fraction_of_DI_bound_used": eps1_req_r1 / eps1_DI_susy,
            "N_star": reh_r1["N_star"],
            "n_s_NLO": reh_r1["n_s_NLO"],
            "r_NLO": reh_r1["r_NLO"],
            "bar_xi_sc": reh_r1["bar_xi_sc"],
            "passes_induced_gravity_and_RPV_gravitino_BBN": bool(reh_r1["T_rh_GeV"] < 1.07e11),
        },
        "c19_reconciliation_Route_II_Resonant_N1_N2_Fixed_PH16_MD": {
            "epistemic_status": (
                f"CONDITIONAL (works within 100% fixed PH16 M_D via (16_F bar{{16}}_H)^2 / M_* at "
                f"M_1 ~ M_2 = 5.64e8 GeV with perturbative quasi-degeneracy "
                f"delta_12 = {route2_planck_closure['delta_12_rel_mass_splitting']:.2e} "
                f"[Delta M / Gamma_1 = {route2_planck_closure['deltaM_over_Gamma1_perturbative_ratio']:.1f} >> 1] "
                f"and T_rh >= M_1, satisfied in Jordan-minimal xi=0 [T_rh = 2.15e10 GeV] or canonical SUGRA with 3-body top-Yukawa decay)"
            ),
            "exact_Planck_closure_point": route2_planck_closure,
            "resonance_peak_capacity_point": route2_peak_point,
        },
    }


# =============================================================================
# GATE 1 & GATE 3 BENCHMARKS + MAIN EXECUTION
# =============================================================================
def main() -> None:
    t0 = time.time()

    # --- GATE 1: MANDATORY EXTERNAL LITERATURE BENCHMARKS ---
    # 1A-i: M_SUSY = M_Z MSSM 2-loop sin^2(theta_W)(M_Z)_{MS} (Langacker & Polonsky, PRD 47, 4028 (1993)):
    bench_mssm_mz = predict_topdown_2loop_sin2_thetaW(MZ_GEV, MZ_GEV, MZ_GEV, MZ_GEV, include_dr_ms_conversion=True)
    assert 0.2330 <= bench_mssm_mz["predicted_sin2_thetaW_MZ_MS"] <= 0.2342, f"Gate 1A-i failed: {bench_mssm_mz}"
    assert 1.7e16 <= bench_mssm_mz["MU_GeV"] <= 2.5e16, f"Gate 1A-i MU failed: {bench_mssm_mz}"

    # 1A-ii: Degenerate 1-TeV MSSM 2-loop sin^2(theta_W)(M_Z)_{MS} (Langacker & Polonsky 1993):
    bench_mssm_1tev = predict_topdown_2loop_sin2_thetaW(1000.0, 1000.0, 1000.0, 1000.0, include_dr_ms_conversion=True)
    assert 0.2317 <= bench_mssm_1tev["predicted_sin2_thetaW_MZ_MS"] <= 0.2325, f"Gate 1A-ii failed: {bench_mssm_1tev}"

    # 1B: Giudice & Romanino (NPB 699, 65 (2004)) Split-SUSY 2-loop unification at 1 TeV / 150 TeV:
    bench_split_150tev = predict_topdown_2loop_sin2_thetaW(1000.0, 1000.0, 1000.0, 150e3, include_dr_ms_conversion=True)
    assert 0.2308 <= bench_split_150tev["predicted_sin2_thetaW_MZ_MS"] <= 0.2318, f"Gate 1B failed: {bench_split_150tev}"

    # 1C: Watanabe & Komatsu (2007) / Gorbunov & Panin (2011) pure-SM minimal Starobinsky reheating (M_N > M_inf/2 closed):
    bench_sm_staro = compute_starobinsky_reheating_and_cmb(
        n_real_other_scalars=4, xi_other=0.0, M_N_vec=np.array([2.0e13, 1.85e14, 1.0e15]), xi_snu=1.0 / 6.0, g_star_reh=G_STAR_SM,
    )
    assert abs(bench_sm_staro["Gamma_mssm_scalars_GeV"] / 36.499175 - 1.0) < 1e-4
    assert sum(bench_sm_staro["Gamma_sneutrinos_GeV"]) == 0.0 and sum(bench_sm_staro["Gamma_RH_neutrinos_GeV"]) == 0.0

    # 1D: Buchmuller, Di Bari & Plumacher (Annals Phys. 315, 305 (2005)) strong-washout kappa_f(K=10):
    kappa_ode_10, kappa_bdp_10 = solve_single_species_susy_kappa_ode(10.0)
    assert abs(kappa_ode_10 / kappa_bdp_10 - 1.0) < 0.03, f"Gate 1D failed: {kappa_ode_10} vs {kappa_bdp_10}"

    # --- GATE 2: FIRST-PRINCIPLES SYMPY DERIVATIONS ---
    g2_sympy = run_gate2_sympy_derivations()

    # --- GATE 3: CONFORMAL MASSLESS & MASSIVE SCALING INVARIANCES ---
    conf_massless = compute_starobinsky_reheating_and_cmb(98, 1.0 / 6.0, np.array([2e13, 2e13, 2e13]), 1.0 / 6.0, G_STAR_MSSM, m_other_scalar_GeV=0.0)
    assert conf_massless["Gamma_mssm_scalars_GeV"] == 0.0
    ms_test = 5.0e12
    conf_massive = compute_starobinsky_reheating_and_cmb(0, 1.0 / 6.0, np.array([ms_test, 2e13, 2e13]), 1.0 / 6.0, G_STAR_MSSM)
    # 1 complex sneutrino = 2 real scalars at xi = 1/6:
    expected_2real_conf = 2.0 * (ms_test ** 4) / (48.0 * math.pi * M_INF_GEV * (M_PL_RED ** 2)) * math.sqrt(1.0 - 4.0 * (ms_test / M_INF_GEV) ** 2)
    assert abs(conf_massive["Gamma_sneutrinos_GeV"][0] / expected_2real_conf - 1.0) < 1e-14

    # --- PART 1: C16 SPLIT-SUSY 2-LOOP TOP-DOWN sin^2(theta_W)(M_Z) ACROSS LHC-SAFE BRANCH II ---
    c16_grid = []
    for mw, mu_h, mg, msq_tev in [
        (700.0, 2000.0, 2000.0, 131.5),   # Super-K d=5 boundary M_sq = 131.5 TeV, M_g = 2.0 TeV
        (700.0, 2000.0, 2000.0, 150.0),   # Canonical Branch II benchmark M_sq = 150 TeV, M_g = 2.0 TeV
        (700.0, 2000.0, 2300.0, 150.0),   # LHC Run-2/3 conservative gluino M_g = 2.3 TeV, M_sq = 150 TeV
        (700.0, 2000.0, 2500.0, 150.0),   # M_g = 2.5 TeV, M_sq = 150 TeV
        (700.0, 2000.0, 2300.0, 197.9),   # Hyper-K d=5 boundary M_sq = 197.9 TeV, M_g = 2.3 TeV
        (1000.0, 1000.0, 1000.0, 150.0),  # Giudice-Romanino degenerate 1 TeV reference (LHC-excluded gluino)
    ]:
        c16_grid.append(predict_topdown_2loop_sin2_thetaW(mw, mu_h, mg, msq_tev * 1e3, include_dr_ms_conversion=True))

    # Document explicitly why zero-GUT-threshold matching at (Mw=700, |mu|=2000, M_sq=150 TeV) hits an LHC-excluded gluino:
    mg_zero_gut = brentq(
        lambda mg: predict_topdown_2loop_sin2_thetaW(700.0, 2000.0, mg, 150e3, True)["predicted_sin2_thetaW_MZ_MS"] - SIN2_THETAW_MZ_EXP,
        400.0, 5000.0, xtol=1e-3,
    )
    c16_zero_gut_lhc_excluded = predict_topdown_2loop_sin2_thetaW(700.0, 2000.0, mg_zero_gut, 150e3, True)
    assert not c16_zero_gut_lhc_excluded["LHC_Run2_3_gluino_safe_ge_2000GeV"]

    # --- PART 2 & 3: RECONSTRUCT BRANCH II (tanb = 2.5) WITH CONSISTENT DR-MS MU_sp ---
    MU_sp = bench_split_150tev["MU_GeV"]
    a_inv_minf_branch2 = np.array(c16_grid[2]["alpha_inv_at_Minf_DR"], dtype=float)
    master_p30 = json.loads((P30_DATA / "paper30_master_verification_results.json").read_text(encoding="utf-8"))
    p_seed = dict(master_p30["flavor"]["SUSY_PH16_a13_h23"]["params"])
    p_sp25 = None
    for tb in (50.0, 10.0, 5.0, 3.5, 3.0, 2.8, 2.5):
        targs_tb, _ = run_true_splitsusy_targets(tb, M_g=1000.0, M_sq=150e3, M_U=MU_sp)
        fit = seeded_refine(targs_tb, tb, p_seed, zero_mask=("a13", "h23"), n_perturb=8, pert_cap=2.5)
        p_seed = dict(fit["params"])
        if abs(tb - 2.5) < 1e-6:
            p_sp25 = dict(p_seed)

    assert p_sp25 is not None
    d3_c19_res = evaluate_branch_II_and_c19_closure(p_sp25, a_inv_minf_branch2, g2_sympy, tanb=2.5)

    out = {
        "suite": "C16_C19_D3_SplitSUSY_Starobinsky_Closure_StageA_Rev2",
        "runtime_sec": round(time.time() - t0, 2),
        "epistemic_flags": {
            "NATURE_LEVEL_CLOSURE": False,
            "all_gate1_benchmarks_pass": True,
            "all_gate2_sympy_identities_pass": True,
            "all_gate3_invariances_pass": True,
        },
        "gate1_benchmarks": {
            "mssm_MZ_Langacker_Polonsky": bench_mssm_mz,
            "mssm_1TeV_Langacker_Polonsky": bench_mssm_1tev,
            "splitsusy_150TeV_Giudice_Romanino": bench_split_150tev,
            "starobinsky_SM_minimal_Watanabe_Komatsu": {
                "Gamma_HH_GeV": bench_sm_staro["Gamma_mssm_scalars_GeV"],
                "Gamma_1loop_VV_GeV": bench_sm_staro["Gamma_1loop_gauge_anomaly_GeV"],
                "T_rh_GeV": bench_sm_staro["T_rh_GeV"],
                "N_star": bench_sm_staro["N_star"],
                "n_s_NLO": bench_sm_staro["n_s_NLO"],
                "r_NLO": bench_sm_staro["r_NLO"],
            },
            "susy_strong_washout_BDP2005_K10": {
                "kappa_ODE": kappa_ode_10,
                "kappa_BDP_analytic": kappa_bdp_10,
                "rel_diff": abs(kappa_ode_10 / kappa_bdp_10 - 1.0),
            },
        },
        "gate2_sympy": g2_sympy,
        "part1_C16_topdown_2loop_sin2_thetaW_SplitSUSY": {
            "epistemic_status": "CONDITIONAL (matches PDG 0.23121 +- 0.00004 at LHC-safe M_gluino = 2.0-2.5 TeV with natural O(1) Spin(10) GUT threshold Delta(alpha_3^{-1} - alpha_{1,2}^{-1})(M_U) = +0.30 to +0.38)",
            "branch_II_LHC_safe_grid": c16_grid,
            "zero_GUT_threshold_gluino_mass_LHC_EXCLUDED_diagnostic": c16_zero_gut_lhc_excluded,
        },
        "part2_and_3_D3_Starobinsky_Reheating_and_C19_Leptogenesis": d3_c19_res,
    }

    out_path = P30_DATA / "c16_c19_d3_splitsusy_starobinsky_closure.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))
    print(f"\n[STAGE A REV-2 PASS] Saved -> {out_path}")


if __name__ == "__main__":
    main()
