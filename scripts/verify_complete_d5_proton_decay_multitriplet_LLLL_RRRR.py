#!/usr/bin/env python3
r"""Paper 30 (v1.3.1; first released as v1.3.0) Complete Dimension-5 Proton Decay Matrix Audit:
  1. Exact 32x32 4-Simplex Clifford derivation of ALL color-triplet (T, Tbar)
     Clebsch-Gordan ratios (QQ T, QL Tbar, u^c e^c T, u^c d^c Tbar) in
     10_H, 126_bar_H, and 120_H normalized to (H_u, H_d). Magnitudes are exact; since v1.3.1 the relative
     sign of the RRRR and LLLL Clebsches between 126_bar_H(6,1,1) and 10_H (= -1 for T and for Tbar) is also
     extracted and used in the mixed (10,126)/(126,10) channels of the DMM audit (v1.3.0 dropped it with abs()).
       - 10_H:       T_10(6,1,1), Tbar_10(6,1,1)        -> (1, 1, 1, 1)
       - 126_bar_H:  T_126(6,1,1), Tbar_126(6,1,1)      -> (sqrt(3), sqrt(3), sqrt(3), sqrt(3)) [9x rate boost!]
                     T_126(10_bar,1,3)                  -> QQ=0, ue=sqrt(6)
       - 120_H:      T_120(6,1,1), Tbar_120(6,1,1)      -> QQ=0, QL=0, ue=ud=sqrt(2) [pure RRRR!]
                     T_120(10,1,1), Tbar_120(10_bar,1,1)-> QQ=0, ud=0, ue=QL=sqrt(2) [off-diagonal only]
  2. LLLL (wino-dressed) + RRRR (charged-higgsino-dressed, top-squark only) proton decay calculator
     (p -> K^+ nu_bar_{e,mu,tau} and p -> pi^+ nu_bar_{e,mu,tau}), evaluated at two minimal-SU(5)-like
     consistency points. NOTE: no number from Murayama-Pierce (2002) or Goto-Nihei (1999) is reproduced
     (earlier revisions said "benchmarked"); the absolute rate normalisation is OPEN.
  3. Exact simultaneous light-Higgs doublet mixing unitarity audit
     (sum |U_{u,a}|^2 <= 1, sum |V_{d,a}|^2 <= 1) on SUSY PH16_a13_h23 (tan(beta)=50).
  4. Full multi-triplet (T_10 + T_126 + T_120, LLLL + RRRR) audit + 11-channel
     Pati-Salam real-Parity vs. complex Dutta-Mimura-Mohapatra (DMM) cancellation test.

Revision 2026-12-04 (v1.3.1, after hostile audit rounds 10-11 of the C42 follow-up):
  compute_full_d5_proton_decay had two defects in its LLLL (wino-dressed) K+ nu_bar amplitude.
  (a) Only the CHARGED wino was kept. For degenerate sfermions the complete SU(2)_L gaugino dressing of
      C_abcl eps (Q_a Q_b)(Q_c L_l) also contains the NEUTRAL wino, with relative coefficient exactly -1:
        F_ij^l = sum_ab (D_ab0l - D_0abl) V_ai V_bj,  D_abcl = Cs_abcl - Cs_acbl,  Cs = (a,b)-symmetrised C5L
      (derived by brute force from sum_A T^A (x) T^A in derive_wino_dressing; bino and gluino cancel).
  (b) The two tree-level chiral-Lagrangian factors were swapped. Literature (Aoki, Izubuchi, Shintani, Soni,
      Phys. Rev. D 96, 014506 (2017), App. A eqs. (31), (33); JLQCD, Phys. Rev. D 62, 014506 (2000), eqs. (107), (109)):
        <K+|(us)_L d_L|p> = (beta/f) (2D/3) m_N/m_B            ("k_us_d", small, ~0.44)
        <K+|(ud)_L s_L|p> = (beta/f) (1 + (D/3 + F) m_N/m_B)   ("k_ud_s", large, ~1.60)
      F_01 (V_a0 V_b1) multiplies the (u d)(s nu) structure and must carry k_ud_s; F_10 (V_a1 V_b0) multiplies
      (u s)(d nu) and must carry k_us_d. The RRRR part already used this assignment.
  (c) (found by the Gate-4 referee of this revision) v1.3.0 was not invariant under the unphysical rephasing of the
      mass eigenvectors U_fL -> U_fL P_f, U_fR -> U_fR P_f (rates moved by factors 2-15). All callers build the
      holomorphic operator tensors with q = U* q_mass (QQ = UuL^dag Y UuL^*, QL = UuL^dag Y UeL^*, ue = UuR^T Y UeR,
      ud = UuR^T Y UdR) and pass the standard V_CKM = UuL^dag UdL. In that convention the doublet is
      Q_a = (u_a, conj(V)_ai d_i), and the RRRR amplitude multiplies the conjugate operator basis. With
      phase_convention="covariant" (default) the routine uses conj(V_CKM) in all contractions and adds
      conj(A_RRRR) to A_LLLL; rephasing invariance is asserted in Gate 3 (to 1e-12).
  The corrected physics is now the DEFAULT. The published v1.3.0 behaviour is kept, bit for bit, behind
  wino_dressing="charged_only", hadronic_assignment="legacy_swapped", phase_convention="legacy_v1p3p0"
  (= D5_LEGACY_PUBLISHED) for regression only.
  Conventions: degenerate sfermions (one loop function for all LLLL dressings); the relative sign between the two
  hadronic structures and all short-distance/long-distance factors are unchanged from v1.3.0; sign of mu and M_2
  enters through the loop-function sign as before. NOT fixed here (OPEN): the RELATIVE SIGN between the LLLL and
  RRRR amplitudes (the physical meaning of sign(mu) relative to M_2, alpha_H = -beta_H and the dressing signs is not
  asserted in code; a single sign flip of mu changes tau_K(12 TeV) by x62 for the isolated 10_H (accidental
  |A_L| ~ |A_R| cancellation), x2.4-1.4 for other scenarios and x0.08 for the combined one, so BOTH signs are always
  reported and only the shorter lifetime may be quoted. The Gate-4 referee of this revision derived (conventions
  W = ... + mu (H_u^+ H_d^- - H_u^0 H_d^0), L = -1/2 M_2 lambda lambda, positive masses, alpha_H = -beta_H) that the
  physical mu M_2 > 0 corresponds to THIS CODE's branch mu * M_wino < 0 for the 10_H pair; that derivation is not yet
  reproduced as an assert here nor checked against a published formula, and the 126/120 effective triplet-mass
  signs are model dependent); the absolute normalisation (no published full d=5 lifetime is reproduced; leading-order
  chiral matrix elements overshoot the direct lattice values by 17-32%, i.e. rates are too fast by ~1.4-1.75;
  A_S = 2.0 is unsourced); the operator content built by the callers
  (120_H LLLL contribution and the Y = 4/3 RRRR triplet are absent), non-degenerate sfermions, triplet mixing.

Strict `python3 -W error` compliance. Zero hardcoded local paths.
"""

import itertools
import json
import math
import sys
from pathlib import Path
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR.parent / "data"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from verify_4simplex_particles_bosons_yukawa import build_boundary_operators, mm


def mm_rect(A, B):
    """Exact complex matrix product avoiding Apple Accelerate sparse-matmul FP flags."""
    return np.einsum("ij,jk->ik", A, B)


def derive_exact_clifford_triplet_clebsches():
    """Derive exact normalized color-triplet couplings (QQ, ue, QL, ud) relative to
    the SM Higgs doublets (H_u^0, H_d^0) for 10_H, 126_bar_H, and 120_H directly
    from the 32x32 4-simplex Clifford algebra!
    """
    a, ad, N, Gammas, _G11, even_idx = build_boundary_operators()
    I32 = np.eye(32, dtype=complex)
    B10 = I32.copy()
    for k in range(5):
        B10 = mm(B10, Gammas[2 * k + 1])

    def res16(G):
        return G[np.ix_(even_idx, even_idx)]

    Y16 = res16(-(N[0] + N[1] + N[2]) / 3.0 + 0.5 * (N[3] + N[4]))
    T3L16 = res16(0.5 * (N[3] - N[4]))
    Wp16 = res16(mm(ad[3], a[4]))
    Wm16 = res16(mm(ad[4], a[3]))
    T3R16 = res16(0.5 * (N[3] + N[4] - I32))
    BmL16 = res16(I32 - (2.0 / 3.0) * (N[0] + N[1] + N[2]))
    T3c16 = res16(0.5 * (N[0] - N[1]))
    T8c16 = res16((N[0] + N[1] - 2.0 * N[2]) / (2.0 * math.sqrt(3.0)))

    c_gens = [T3c16, T8c16]
    for i in range(3):
        for j in range(i + 1, 3):
            Eij = res16(mm(ad[i], a[j]))
            Eji = res16(mm(ad[j], a[i]))
            c_gens.append(0.5 * (Eij + Eji))
            c_gens.append(-0.5j * (Eij - Eji))

    su4_gens = list(c_gens) + [math.sqrt(3.0 / 8.0) * BmL16]
    for i in range(3):
        for j in range(i + 1, 3):
            Pij = res16(mm(ad[i], ad[j]))
            Mij = res16(mm(a[j], a[i]))
            su4_gens.append(0.5 * (Pij + Mij))
            su4_gens.append(-0.5j * (Pij - Mij))

    def idx_of(bits):
        val = 0
        for b in bits:
            val = (val << 1) | b
        return even_idx.index(val)

    st = dict(
        uL_r=idx_of((1, 0, 0, 1, 0)), dL_r=idx_of((1, 0, 0, 0, 1)),
        uL_g=idx_of((0, 1, 0, 1, 0)), dL_g=idx_of((0, 1, 0, 0, 1)),
        uL_b=idx_of((0, 0, 1, 1, 0)), dL_b=idx_of((0, 0, 1, 0, 1)),
        uc_rb=idx_of((0, 1, 1, 0, 0)), dc_rb=idx_of((0, 1, 1, 1, 1)),
        uc_gb=idx_of((1, 0, 1, 0, 0)), dc_gb=idx_of((1, 0, 1, 1, 1)),
        uc_bb=idx_of((1, 1, 0, 0, 0)), dc_bb=idx_of((1, 1, 0, 1, 1)),
        nuL=idx_of((1, 1, 1, 1, 0)), eL=idx_of((1, 1, 1, 0, 1)),
        ec=idx_of((0, 0, 0, 1, 1)), nuc=idx_of((0, 0, 0, 0, 0)),
    )

    out = {}
    for k_gamma, name in [(1, "10_H"), (3, "120_H"), (5, "126_bar_H")]:
        mats = []
        for comb in itertools.combinations(range(10), k_gamma):
            op = I32.copy()
            for idx in comb:
                op = mm(op, Gammas[idx])
            M16 = mm(B10, op)[np.ix_(even_idx, even_idx)]
            if np.linalg.norm(M16) > 1e-10:
                mats.append(M16)
        V = np.column_stack([m.reshape(-1) for m in mats])
        U, sv, _ = np.linalg.svd(V, full_matrices=False)
        rank = int(np.sum(sv > 1e-10))
        U = U[:, :rank]

        def act_op(G):
            cols = []
            for j in range(rank):
                Mj = U[:, j].reshape(16, 16)
                dM = mm(G.T, Mj) + mm(Mj, G)
                cols.append(dM.reshape(-1))
            return mm_rect(U.conj().T, np.column_stack(cols))

        AY = act_op(Y16)
        AT3L = act_op(T3L16)
        AWp = act_op(Wp16)
        AWm = act_op(Wm16)
        AT3R = act_op(T3R16)
        ABmL = act_op(BmL16)
        AT3c = act_op(T3c16)
        AT8c = act_op(T8c16)
        AC2L = mm(AT3L, AT3L) + 0.5 * (mm(AWp, AWm) + mm(AWm, AWp))
        AC2c = sum(mm(act_op(g), act_op(g)) for g in c_gens)
        AC2_4 = sum(mm(act_op(g), act_op(g)) for g in su4_gens)
        I_r = np.eye(rank, dtype=complex)

        def get_ps_eigenstates(constraints):
            M_st = np.vstack(constraints)
            _, s_c, Vh = np.linalg.svd(M_st)
            null_cols = [Vh[iv].conj() for iv in range(rank) if s_c[iv] < 1e-8]
            if not null_cols:
                return []
            Q = np.column_stack(null_cols)
            H_ps = mm_rect(Q.conj().T, mm_rect(AC2_4 + 0.17 * AT3R + 0.03 * ABmL, Q))
            H_ps = 0.5 * (H_ps + H_ps.conj().T)
            _, vecs = np.linalg.eigh(H_ps)
            res_ops = []
            for k in range(vecs.shape[1]):
                v = mm_rect(Q, vecs[:, k : k + 1])[:, 0]
                c2_4 = float(np.vdot(v, mm_rect(AC2_4, v[:, None])[:, 0]).real)
                t3r = float(np.vdot(v, mm_rect(AT3R, v[:, None])[:, 0]).real)
                bml = float(np.vdot(v, mm_rect(ABmL, v[:, None])[:, 0]).real)
                M_op = mm_rect(U, v[:, None])[:, 0].reshape(16, 16)
                M_op = M_op / np.linalg.norm(M_op)
                res_ops.append(dict(C2_SU4=round(c2_4, 3), T3R=round(t3r, 3), BmL=round(bml, 3), M=M_op))
            return res_ops

        Hu_ops = get_ps_eigenstates([AY + 0.5 * I_r, AT3L - 0.5 * I_r, AC2L - 0.75 * I_r, AC2c])
        Hd_ops = get_ps_eigenstates([AY - 0.5 * I_r, AT3L + 0.5 * I_r, AC2L - 0.75 * I_r, AC2c])
        T_ops = get_ps_eigenstates([
            AY - (1.0 / 3.0) * I_r, AT3L, AWp, AWm,
            AC2c - (4.0 / 3.0) * I_r, AT3c + 0.5 * I_r, AT8c + (1.0 / (2.0 * math.sqrt(3.0))) * I_r,
        ])
        Tbar_ops = get_ps_eigenstates([
            AY + (1.0 / 3.0) * I_r, AT3L, AWp, AWm,
            AC2c - (4.0 / 3.0) * I_r, AT3c - 0.5 * I_r, AT8c - (1.0 / (2.0 * math.sqrt(3.0))) * I_r,
        ])

        def meas_hu(m):
            return dict(u=float(abs(m[st["uL_r"], st["uc_rb"]])), nu=float(abs(m[st["nuL"], st["nuc"]])))

        def meas_hd(m):
            return dict(d=float(abs(m[st["dL_r"], st["dc_rb"]])), e=float(abs(m[st["eL"], st["ec"]])))

        def meas_T(m):
            return dict(
                QQ_c=complex(m[st["uL_g"], st["dL_b"]]), ue_c=complex(m[st["uc_rb"], st["ec"]]),
                QQ=float(abs(m[st["uL_g"], st["dL_b"]])),
                ue=float(abs(m[st["uc_rb"], st["ec"]])),
                dnu=float(abs(m[st["dc_rb"], st["nuc"]])),
            )

        def meas_Tbar(m):
            return dict(
                QL_c=complex(m[st["uL_r"], st["eL"]]), ud_c=complex(m[st["uc_gb"], st["dc_bb"]]),
                QL_ue=float(abs(m[st["uL_r"], st["eL"]])),
                QL_dnu=float(abs(m[st["dL_r"], st["nuL"]])),
                ud=float(abs(m[st["uc_gb"], st["dc_bb"]])),
            )

        out[name] = dict(
            Hu=[{**{k: v for k, v in d.items() if k != "M"}, **meas_hu(d["M"])} for d in Hu_ops],
            Hd=[{**{k: v for k, v in d.items() if k != "M"}, **meas_hd(d["M"])} for d in Hd_ops],
            T=[{**{k: v for k, v in d.items() if k != "M"}, **meas_T(d["M"])} for d in T_ops],
            Tbar=[{**{k: v for k, v in d.items() if k != "M"}, **meas_Tbar(d["M"])} for d in Tbar_ops],
        )

    # Exact algebraic assertions:
    c10_d = out["10_H"]["Hd"][0]["d"]
    c126_d = out["126_bar_H"]["Hd"][0]["d"]
    hd120_1 = [h for h in out["120_H"]["Hd"] if abs(h["C2_SU4"]) < 0.2][0]
    c120_d = hd120_1["d"]
    t126_6 = [t for t in out["126_bar_H"]["T"] if abs(t["C2_SU4"] - 2.5) < 0.2][0]
    t126_10 = [t for t in out["126_bar_H"]["T"] if abs(t["C2_SU4"] - 4.5) < 0.2][0]
    tb126_6 = out["126_bar_H"]["Tbar"][0]
    t120_6 = [t for t in out["120_H"]["T"] if abs(t["C2_SU4"] - 2.5) < 0.2][0]
    tb120_6 = [t for t in out["120_H"]["Tbar"] if abs(t["C2_SU4"] - 2.5) < 0.2][0]
    tb120_10 = [t for t in out["120_H"]["Tbar"] if abs(t["C2_SU4"] - 4.5) < 0.2][0]

    assert abs(out["10_H"]["T"][0]["QQ"] / c10_d - 1.0) < 1e-12
    assert abs(t126_6["QQ"] / c126_d - math.sqrt(3.0)) < 1e-12
    assert abs(tb126_6["QL_ue"] / c126_d - math.sqrt(3.0)) < 1e-12
    assert abs(t126_10["QQ"]) < 1e-12 and abs(t126_10["ue"] / c126_d - math.sqrt(6.0)) < 1e-12
    assert abs(t120_6["QQ"]) < 1e-12 and abs(tb120_6["QL_ue"]) < 1e-12
    assert abs(t120_6["ue"] / c120_d - math.sqrt(2.0)) < 1e-12
    assert abs(tb120_6["ud"] / c120_d - math.sqrt(2.0)) < 1e-12
    assert abs(tb120_10["QL_ue"] / c120_d - math.sqrt(2.0)) < 1e-12 and abs(tb120_10["ud"]) < 1e-12

    # Signed information (v1.3.1). r_T = ue/QQ of one T operator and r_Tbar = ud/QL of one Tbar operator are
    # independent of the operator normalisation; their ratios between 126_bar_H(6,1,1) and 10_H are in addition
    # independent of all matter-state phase conventions. Both equal -1, so a MIXED triplet pair (10,126) or (126,10)
    # has the opposite relative C5R/C5L sign to the diagonal pairs (for which the product is +1).
    t10_, tb10_ = out["10_H"]["T"][0], out["10_H"]["Tbar"][0]
    eta_T = (t126_6["ue_c"] / t126_6["QQ_c"]) / (t10_["ue_c"] / t10_["QQ_c"])
    eta_Tbar = (tb126_6["ud_c"] / tb126_6["QL_c"]) / (tb10_["ud_c"] / tb10_["QL_c"])
    assert abs(eta_T + 1.0) < 1e-10 and abs(eta_Tbar + 1.0) < 1e-10

    ratios = dict(
        signed_126_vs_10=dict(eta_T_ue_over_QQ=round(float(eta_T.real), 6), eta_Tbar_ud_over_QL=round(float(eta_Tbar.real), 6)),
        T10_611=dict(QQ=1.0, QL=1.0, ue=1.0, ud=1.0),
        T126_611=dict(
            QQ=round(t126_6["QQ"] / c126_d, 6), QL=round(tb126_6["QL_ue"] / c126_d, 6),
            ue=round(t126_6["ue"] / c126_d, 6), ud=round(tb126_6["ud"] / c126_d, 6),
            exact_symbolic="sqrt(3) -> 9x decay rate boost vs H_d(15,2,2)",
        ),
        T126_10bar13=dict(QQ=0.0, ue=round(t126_10["ue"] / c126_d, 6), exact_symbolic="sqrt(6)"),
        T120_611=dict(
            QQ=0.0, QL=0.0, ue=round(t120_6["ue"] / c120_d, 6), ud=round(tb120_6["ud"] / c120_d, 6),
            exact_symbolic="QQ==0, QL==0, ue==ud==sqrt(2) (pure RRRR!)",
        ),
        T120_10_10bar=dict(
            QQ=0.0, ud=0.0, QL=round(tb120_10["QL_ue"] / c120_d, 6),
            exact_symbolic="QQ==0, ud==0, QL==sqrt(2) (off-diagonal interference only)",
        ),
    )
    return dict(raw_multiplets=out, exact_clebsch_ratios=ratios)


def loop_I(x: float) -> float:
    if abs(x - 1.0) < 1e-6:
        return 0.5
    if x < 1e-12:
        return 1.0
    return 1.0 / (1.0 - x) + (x * math.log(x)) / ((1.0 - x) ** 2)


def loop_f_general(m_f: float, m1: float, m2: float) -> float:
    if abs(m1 - m2) < 1e-4 * max(m1, m2):
        msq = 0.5 * (m1 + m2)
        return (m_f / (msq ** 2)) * loop_I((m_f / msq) ** 2)

    def g_fn(m):
        r = (m_f / m) ** 2
        return 1.0 if abs(r - 1.0) < 1e-6 else math.log(1.0 / r) / (1.0 - r)

    return (m_f / (m1 ** 2 - m2 ** 2)) * (g_fn(m1) - g_fn(m2))


D5_LEGACY_PUBLISHED = dict(wino_dressing="charged_only", hadronic_assignment="legacy_swapped", phase_convention="legacy_v1p3p0")
"""Keyword pins that reproduce the published v1.3.0 numbers exactly (SUPERSEDED physics; regression use only)."""


def wino_F(C5L, V, i: int, j: int, neutral: bool = True):
    """LLLL flavour contraction for the three neutrino flavours l (derived in derive_wino_dressing):
    F_ij^l = sum_ab (D_ab0l - [neutral] D_0abl) V_ai V_bj,  D_abcl = Cs_abcl - Cs_acbl,  Cs = (a,b)-symmetrised C5L."""
    Cs = 0.5 * (C5L + np.transpose(C5L, (1, 0, 2, 3)))
    D = Cs - np.transpose(Cs, (0, 2, 1, 3))
    K = D[:, :, 0, :] - (D[0, :, :, :] if neutral else 0.0)
    return np.einsum("abl,a,b->l", K, V[:, i], V[:, j])


def chiral_K_factors(m_p: float = 0.938272, m_B: float = 1.15, D_ch: float = 0.80, F_ch: float = 0.46):
    """Tree-level chiral-Lagrangian factors of the K+ matrix elements, in units of beta/f (LL) or alpha/f (RL):
    k_us_d = (2D/3) m_N/m_B  [<K+|(us) d|p>],  k_ud_s = 1 + (D/3 + F) m_N/m_B  [<K+|(ud) s|p>]
    (Aoki et al. 2017, eqs. (30)-(33))."""
    k_us_d = (2.0 * m_p / (3.0 * m_B)) * D_ch
    k_ud_s = 1.0 + (m_p / (3.0 * m_B)) * (D_ch + 3.0 * F_ch)
    return k_us_d, k_ud_s


def d5_amplitudes(
    C5L, C5R, Vckm, yt: float, y_lep, M_sq: float, M_wino: float, mu_higgsino: float,
    M_sl: float = None, A_L: float = 1.25, A_S_L: float = 2.0, A_S_R: float = 2.0,
    alpha_2: float = 1.0 / 29.58, wino_dressing: str = "complete", hadronic_assignment: str = "literature",
    phase_convention: str = "covariant",
):
    """Amplitudes of p -> K+ nu_bar_l and p -> pi+ nu_bar_l (l = e, mu, tau), LLLL (wino) and RRRR (higgsino) parts.
    Input convention: C5L, C5R are the holomorphic tensors built with q = U* q_mass and Vckm = UuL^dag UdL.
    wino_dressing: "complete" (charged + neutral wino, default) or "charged_only" (v1.3.0).
    hadronic_assignment: "literature" (default) or "legacy_swapped" (v1.3.0).
    phase_convention: "covariant" (default; conj(Vckm) in the contractions, amp_*_R returned already conjugated so
    that amp_L + amp_R is rephasing invariant) or "legacy_v1p3p0"."""
    assert wino_dressing in ("complete", "charged_only") and hadronic_assignment in ("literature", "legacy_swapped")
    assert phase_convention in ("covariant", "legacy_v1p3p0")
    covariant = phase_convention == "covariant"
    Vckm = np.conj(Vckm) if covariant else Vckm
    if M_sl is None:
        M_sl = M_sq

    m_p, m_K, m_pi, m_B, f_pi = 0.938272, 0.493677, 0.139570, 1.15, 0.1302
    beta_H, alpha_H, D_ch, F_ch = 0.0144, -0.0144, 0.80, 0.46

    f_wino = loop_f_general(abs(M_wino), M_sq, M_sq) * (1.0 if M_wino >= 0 else -1.0)
    f_higg = loop_f_general(abs(mu_higgsino), M_sq, M_sl) * (1.0 if mu_higgsino >= 0 else -1.0)
    pref_L = (alpha_2 / (2.0 * math.pi)) * f_wino * A_L * A_S_L
    pref_R_base = (1.0 / (16.0 * math.pi ** 2)) * f_higg * yt * A_L * A_S_R

    k_fac1 = (2.0 * m_p / (3.0 * m_B)) * D_ch                       # k_us_d (small)
    k_fac2 = 1.0 + (m_p / (3.0 * m_B)) * (D_ch + 3.0 * F_ch)        # k_ud_s (large)
    # factor multiplying the (u d)(s nu) contraction [index pattern V_a0 V_b1] and the (u s)(d nu) one [V_a1 V_b0]
    k_01, k_10 = (k_fac1, k_fac2) if hadronic_assignment == "legacy_swapped" else (k_fac2, k_fac1)
    pi_fac = 1.0 + D_ch + F_ch
    kin_K = (m_p / (32.0 * math.pi)) * ((1.0 - (m_K / m_p) ** 2) ** 2)
    kin_pi = (m_p / (32.0 * math.pi)) * ((1.0 - (m_pi / m_p) ** 2) ** 2)

    if wino_dressing == "complete":
        F01, F10, F00 = (wino_F(C5L, Vckm, i_, j_, True) for i_, j_ in ((0, 1), (1, 0), (0, 0)))

    amp_K_L, amp_K_R, amp_pi_L, amp_pi_R = [], [], [], []
    for l in range(3):
        if wino_dressing == "complete":
            X01, X10, X00 = F01[l], F10[l], F00[l]
        else:  # v1.3.0 contraction, verbatim (charged wino only, raw C5L)
            S_ab = sum(C5L[a, b, 0, l] * Vckm[a, 0] * Vckm[b, 1] for a in range(3) for b in range(3))
            B_1 = sum(C5L[0, b, c, l] * Vckm[b, 0] * Vckm[c, 1] for b in range(3) for c in range(3))
            B_2 = sum(C5L[0, b, c, l] * Vckm[b, 1] * Vckm[c, 0] for b in range(3) for c in range(3))
            S_pi = sum(C5L[a, b, 0, l] * Vckm[a, 0] * Vckm[b, 0] for a in range(3) for b in range(3))
            B_pi = sum(C5L[0, b, c, l] * Vckm[b, 0] * Vckm[c, 0] for b in range(3) for c in range(3))
            X01, X10, X00 = S_ab - B_1, S_ab - B_2, S_pi - B_pi
        amp_K_L.append((beta_H / f_pi) * (k_01 * pref_L * X01 + k_10 * pref_L * X10))

        pref_R = pref_R_base * y_lep[l]
        C_1l_R = pref_R * np.conj(Vckm[2, 0]) * (C5R[2, l, 0, 1] - C5R[0, l, 2, 1])
        C_2l_R = pref_R * np.conj(Vckm[2, 1]) * (C5R[2, l, 0, 0] - C5R[0, l, 2, 0])
        amp_K_R.append((alpha_H / f_pi) * (k_fac1 * C_1l_R + k_fac2 * C_2l_R))

        amp_pi_L.append((beta_H / f_pi) * pi_fac * pref_L * X00)
        amp_pi_R.append((alpha_H / f_pi) * pi_fac * pref_R * np.conj(Vckm[2, 0]) * (C5R[2, l, 0, 0] - C5R[0, l, 2, 0]))
    if covariant:
        amp_K_R = [np.conj(x) for x in amp_K_R]
        amp_pi_R = [np.conj(x) for x in amp_pi_R]
    return dict(amp_K_L=amp_K_L, amp_K_R=amp_K_R, amp_pi_L=amp_pi_L, amp_pi_R=amp_pi_R, kin_K=kin_K, kin_pi=kin_pi)


def compute_full_d5_proton_decay(
    C5L, C5R, Vckm, yt: float, y_lep, M_sq: float, M_wino: float, mu_higgsino: float,
    M_sl: float = None, A_L: float = 1.25, A_S_L: float = 2.0, A_S_R: float = 2.0,
    alpha_2: float = 1.0 / 29.58, wino_dressing: str = "complete", hadronic_assignment: str = "literature",
    phase_convention: str = "covariant",
):
    """Partial lifetimes (yr) of p -> K+ nu_bar and p -> pi+ nu_bar summed over neutrino flavours.
    Default = corrected physics (see module docstring); pass **D5_LEGACY_PUBLISHED for the v1.3.0 numbers."""
    amp = d5_amplitudes(C5L, C5R, Vckm, yt, y_lep, M_sq, M_wino, mu_higgsino, M_sl, A_L, A_S_L, A_S_R, alpha_2,
                        wino_dressing, hadronic_assignment, phase_convention)
    kin_K, kin_pi = amp["kin_K"], amp["kin_pi"]
    hbar_GeV_s, sec_per_yr = 6.582119569e-25, 3.15576e7

    res_K_L, res_K_R, res_K_tot = {}, {}, {}
    res_pi_L, res_pi_R, res_pi_tot = {}, {}, {}
    for l, lname in enumerate(["nu_e", "nu_mu", "nu_tau"]):
        res_K_L[lname] = float(kin_K * abs(amp["amp_K_L"][l]) ** 2)
        res_K_R[lname] = float(kin_K * abs(amp["amp_K_R"][l]) ** 2)
        res_K_tot[lname] = float(kin_K * abs(amp["amp_K_L"][l] + amp["amp_K_R"][l]) ** 2)
        res_pi_L[lname] = float(kin_pi * abs(amp["amp_pi_L"][l]) ** 2)
        res_pi_R[lname] = float(kin_pi * abs(amp["amp_pi_R"][l]) ** 2)
        res_pi_tot[lname] = float(kin_pi * abs(amp["amp_pi_L"][l] + amp["amp_pi_R"][l]) ** 2)

    def to_tau(gd):
        tot = sum(gd.values())
        return (hbar_GeV_s / tot) / sec_per_yr if tot > 0 else None

    return dict(
        tau_K_LLLL_yr=to_tau(res_K_L),
        tau_K_RRRR_yr=to_tau(res_K_R),
        tau_K_total_yr=to_tau(res_K_tot),
        tau_pi_total_yr=to_tau(res_pi_tot),
        dominant_K_LLLL=max(res_K_L, key=res_K_L.get),
        dominant_K_RRRR=max(res_K_R, key=res_K_R.get),
    )


def compute_full_d5_proton_decay_worse_mu_sign(C5L, C5R, Vckm, yt, y_lep, M_sq, M_wino, mu_higgsino, **kw) -> dict:
    """Evaluate both signs of mu (the relative LLLL/RRRR sign is OPEN, see module docstring) and return the shorter
    K and pi lifetimes together with both individual results. Use this, not a single sign, for any quoted limit."""
    a = compute_full_d5_proton_decay(C5L, C5R, Vckm, yt, y_lep, M_sq, M_wino, abs(mu_higgsino), **kw)
    b = compute_full_d5_proton_decay(C5L, C5R, Vckm, yt, y_lep, M_sq, M_wino, -abs(mu_higgsino), **kw)
    def shorter(x, y):                                  # None = no decay through this channel
        return y if x is None else x if y is None else min(x, y)

    # NOTE: the K and pi minima may come from different signs of mu (each is the conservative value for its channel)
    return dict(tau_K_total_yr=shorter(a["tau_K_total_yr"], b["tau_K_total_yr"]), tau_pi_total_yr=shorter(a["tau_pi_total_yr"], b["tau_pi_total_yr"]),
                mu_times_Mwino_positive=a if M_wino >= 0 else b, mu_times_Mwino_negative=b if M_wino >= 0 else a)


def derive_wino_dressing() -> dict:
    """Gate 2: SU(2)_L gaugino dressing of a general LLLL operator C_abcl eps (Q_a Q_b)(Q_c L_l) for degenerate
    sfermions, by brute force in mass-basis components. Fields: u_a^x, d_i^x (Q_a = (u_a, V_ai d_i)), nu_l, e_l
    (24 components). The superpotential tensor W_IJKL is fully symmetric; a gaugino exchange between the scalars in
    slots (I, J) gives sum_A T^A_Ii T^A_Jj W_IJKL and leaves the spinor structure (psi_i psi_j)(psi_K psi_L). For
    u d s nu_l the three structures are reduced with the Fierz identity (u nu)(d s) = -(u d)(s nu) - (u s)(d nu) to
    X1 ~ (u d)(s nu) and X2 ~ (u s)(d nu). Asserted: charged wino (A = 1, 2) gives alpha * sum_ab D_ab0l V_ai V_bj
    (the v1.3.0 formula on (a,b)-symmetric tensors); neutral wino (A = 3) gives -alpha * sum_ab D_0abl V_ai V_bj with
    the SAME alpha; the flavour-blind dressings (bino, U(1) baryon number, and the SU(3) gluino sum_A lambda^A/2 (x)
    lambda^A/2) cancel identically; wino_F equals the brute-force result. (The relative sign between the two hadronic structures X1, X2
    is the v1.3.0 convention and is not touched.)"""
    rng = np.random.default_rng(99)

    def rnd(shape):
        return rng.normal(size=shape) + 1j * rng.normal(size=shape)

    eps3 = np.zeros((3, 3, 3))
    for perm in itertools.permutations(range(3)):
        eps3[perm] = round(float(np.linalg.det(np.eye(3)[list(perm)])))
    eps2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
    V, _ = np.linalg.qr(rnd((3, 3)))

    def iu(a, x):
        return 3 * a + x

    def idn(i, x):
        return 9 + 3 * i + x

    EQ = np.zeros((3, 3, 2, 24), dtype=complex)
    for a in range(3):
        for x in range(3):
            EQ[a, x, 0, iu(a, x)] = 1.0
            for i in range(3):
                EQ[a, x, 1, idn(i, x)] = V[a, i]
    EL = np.zeros((3, 2, 24), dtype=complex)
    for l in range(3):
        EL[l, 0, 18 + l] = 1.0
        EL[l, 1, 21 + l] = 1.0
    Eq, El = EQ.reshape(18, 24), EL.reshape(6, 24)
    sig = [np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]], dtype=complex),
           np.diag([1.0, -1.0]).astype(complex)]

    def mm3(X, Y, Z):
        return np.einsum("ij,jk,kl->il", X, Y, Z)

    T = [mm3(Eq.conj().T, np.kron(np.eye(9), sg / 2.0), Eq) + mm3(El.conj().T, np.kron(np.eye(3), sg / 2.0), El) for sg in sig]
    comm = np.einsum("ij,jk->ik", T[0], T[1]) - np.einsum("ij,jk->ik", T[1], T[0])
    assert float(np.max(np.abs(comm - 1j * T[2]))) < 1.0e-12                       # su(2) algebra in the mass basis
    bino = np.diag([1.0 / 6.0] * 18 + [-0.5] * 6).astype(complex)
    baryon_number = np.diag([1.0] * 18 + [0.0] * 6).astype(complex)
    gm = np.zeros((8, 3, 3), dtype=complex)                       # Gell-Mann matrices
    gm[0][0, 1] = gm[0][1, 0] = 1.0
    gm[1][0, 1], gm[1][1, 0] = -1j, 1j
    gm[2][0, 0], gm[2][1, 1] = 1.0, -1.0
    gm[3][0, 2] = gm[3][2, 0] = 1.0
    gm[4][0, 2], gm[4][2, 0] = -1j, 1j
    gm[5][1, 2] = gm[5][2, 1] = 1.0
    gm[6][1, 2], gm[6][2, 1] = -1j, 1j
    gm[7] = np.diag([1.0, 1.0, -2.0]) / math.sqrt(3.0)
    gluino = []
    for A in range(8):
        G = np.zeros((24, 24), dtype=complex)
        G[:18, :18] = np.kron(np.eye(6), gm[A] / 2.0)             # colour acts on the 6 quark flavour components
        gluino.append(G)

    def structures(C, gens):
        T0 = np.einsum("abcl,xyz,mn,pq,axmI,bynJ,czpK,lqL->IJKL", C, eps3, eps2, eps2, EQ, EQ, EQ, EL, optimize=True)
        Wt = sum(np.transpose(T0, perm) for perm in itertools.permutations(range(4)))
        Wp = sum(np.einsum("IJKL,Ii,Jj->ijKL", Wt, g, g, optimize=True) for g in gens)
        out_ = []
        for l in range(3):
            u, d, s_, n = iu(0, 0), idn(0, 1), idn(1, 2), 18 + l

            def c(a_, b_, c_, d_):
                return Wp[a_, b_, c_, d_] + Wp[c_, d_, a_, b_]

            c_ud_sn, c_us_dn, c_un_ds = c(u, d, s_, n), c(u, s_, d, n), c(u, n, d, s_)
            out_.append((c_ud_sn - c_un_ds, c_us_dn - c_un_ds))
        return out_

    worst = {"charged": 0.0, "neutral": 0.0, "complete_vs_wino_F": 0.0, "charged_vs_wino_F_neutral_off": 0.0,
             "bino": 0.0, "baryon_number": 0.0, "gluino_SU3": 0.0}
    for _ in range(3):
        C = rnd((3, 3, 3, 3))                               # generic, NOT symmetric in (a, b)
        Cs = 0.5 * (C + np.transpose(C, (1, 0, 2, 3)))
        D = Cs - np.transpose(Cs, (0, 2, 1, 3))
        ch = [(sum(D[a, b, 0, l] * V[a, 0] * V[b, 1] for a in range(3) for b in range(3)),
               sum(D[a, b, 0, l] * V[a, 1] * V[b, 0] for a in range(3) for b in range(3))) for l in range(3)]
        ne = [(sum(D[0, a, b, l] * V[a, 0] * V[b, 1] for a in range(3) for b in range(3)),
               sum(D[0, a, b, l] * V[a, 1] * V[b, 0] for a in range(3) for b in range(3))) for l in range(3)]
        x_ch, x_ne, x_all = structures(C, T[:2]), structures(C, T[2:]), structures(C, T)
        alpha = x_ch[0][0] / ch[0][0]
        scale = max(abs(z) for pair in x_ch for z in pair)
        Ff = [wino_F(C, V, 0, 1, True), wino_F(C, V, 1, 0, True)]
        Fc = [wino_F(C, V, 0, 1, False), wino_F(C, V, 1, 0, False)]
        for l in range(3):
            for k_, sgn in ((0, 1.0), (1, -1.0)):           # the two structures differ by the Fierz sign convention
                worst["charged"] = max(worst["charged"], abs(x_ch[l][k_] - sgn * alpha * ch[l][k_]) / scale)
                worst["neutral"] = max(worst["neutral"], abs(x_ne[l][k_] + sgn * alpha * ne[l][k_]) / scale)
                worst["complete_vs_wino_F"] = max(worst["complete_vs_wino_F"], abs(x_all[l][k_] - sgn * alpha * Ff[k_][l]) / scale)
                worst["charged_vs_wino_F_neutral_off"] = max(worst["charged_vs_wino_F_neutral_off"], abs(x_ch[l][k_] - sgn * alpha * Fc[k_][l]) / scale)
        for nm, gens_ in (("bino", [bino]), ("baryon_number", [baryon_number]), ("gluino_SU3", gluino)):
            worst[nm] = max(worst[nm], max(abs(z) for pair in structures(C, gens_) for z in pair) / scale)
    assert all(v_ < 1.0e-10 for v_ in worst.values()), worst
    return {"neutral_over_charged_wino_coefficient": -1.0,
            "structure_map": "F01 (V_a0 V_b1) multiplies (u d)(s nu) [x1 = c_ud_sn - c_un_ds]; F10 (V_a1 V_b0) multiplies (u s)(d nu)",
            "statement": "complete = sum_ab (D_ab0l - D_0abl) V_ai V_bj, D_abcl = Cs_abcl - Cs_acbl (= wino_F)",
            "max_relative_residuals": worst}


def verify_d5_dressing_gates() -> dict:
    """Gates 1-3 for the corrected LLLL dressing (run before any model number is evaluated)."""
    # ---- Gate 1: literature benchmark, convention-sensitive.
    # Aoki, Izubuchi, Shintani, Soni, PRD 96, 014506 (2017): App. A leading-order BChPT with their inputs
    # (D = 0.80, F = 0.47, f = 0.131 GeV, m_N = 0.94 GeV, m_B = 1.15 GeV, beta = 0.0144 GeV^3) and their Table 4
    # direct lattice results W_0 (GeV^2, MS-bar 2 GeV): <K+|(us)_L d_L|p> = 0.041(2)(5), <K+|(ud)_L s_L|p> = 0.139(4)(15).
    k_us_d_lit, k_ud_s_lit = chiral_K_factors(m_p=0.94, m_B=1.15, D_ch=0.80, F_ch=0.47)
    assert abs(k_us_d_lit - (2.0 * 0.80 / 3.0) * (0.94 / 1.15)) < 1e-15                     # eq. (31)
    assert abs(k_ud_s_lit - (1.0 + (0.80 / 3.0 + 0.47) * (0.94 / 1.15))) < 1e-15            # eq. (33)
    w_us_d_chpt, w_ud_s_chpt = (0.0144 / 0.131) * k_us_d_lit, (0.0144 / 0.131) * k_ud_s_lit
    lat_us_d, lat_ud_s = 0.041, 0.139
    lat_ratio = lat_ud_s / lat_us_d                                    # 3.39
    lat_ratio_rel_err = math.hypot(math.hypot(0.002, 0.005) / lat_us_d, math.hypot(0.004, 0.015) / lat_ud_s)
    chpt_ratio = k_ud_s_lit / k_us_d_lit                               # 3.68
    # the assignment is fixed by which element is the large one: ratio (ud)s / (us)d ~ 3.4-3.7, NOT ~0.27
    assert abs(chpt_ratio / lat_ratio - 1.0) < 0.10 and abs(chpt_ratio / lat_ratio - 1.0) < lat_ratio_rel_err
    assert abs((1.0 / chpt_ratio) / lat_ratio - 1.0) > 0.9             # the swapped assignment is excluded
    # individual LO-BChPT values vs the direct lattice values: the paper states BChPT overestimates by ~25% or more
    # except in the K+ (us) channels; assert the documented size of that mismatch, not agreement.
    assert 0.10 < w_us_d_chpt / lat_us_d - 1.0 < 0.25 and 0.20 < w_ud_s_chpt / lat_ud_s - 1.0 < 0.35
    # colour-ordered Fierz identity (us)d - (ud)s - (ds)u = 0 on the direct lattice values (Table 4: (ds)_L u_L =
    # -0.098(3)(10)) and on the LO formulas eqs. (31), (33), (35): fixes the RELATIVE SIGN of the two K+ structures
    lat_ds_u = -0.098
    assert abs(lat_us_d - lat_ud_s - lat_ds_u) < 0.5 * math.hypot(0.005, 0.015)
    k_ds_u_lit = -(1.0 - (0.80 / 3.0 - 0.47) * (0.94 / 1.15))                                # eq. (35), units beta/f
    assert abs(k_us_d_lit - k_ud_s_lit - k_ds_u_lit) < 1e-12
    # the constants used by this script (m_p = 0.938272, F = 0.46, f = 0.1302) differ from the paper's by < 1.5%
    k_us_d, k_ud_s = chiral_K_factors()
    assert abs(k_us_d / k_us_d_lit - 1.0) < 0.015 and abs(k_ud_s / k_ud_s_lit - 1.0) < 0.015 and k_ud_s > k_us_d

    # ---- Gate 2: brute-force derivation of the complete SU(2)_L dressing
    wino = derive_wino_dressing()

    # ---- Gate 3: invariances, limits, regression
    rng = np.random.default_rng(20261204)

    def rnd(shape):
        return rng.normal(size=shape) + 1j * rng.normal(size=shape)

    V, _ = np.linalg.qr(rnd((3, 3)))
    ylep = [3.0e-6, 6.0e-4, 1.0e-2]
    args = (V, 0.95, ylep, 4.0e5, 1.7e3, 5.0e4)
    CL, CR = rnd((3, 3, 3, 3)) * 1e-18, rnd((3, 3, 3, 3)) * 1e-18
    base = compute_full_d5_proton_decay(CL, CR, *args)
    chk = {}
    # (i) the complete dressing depends on C5L only through D: a tensor totally symmetric in (a, b, c) drops out,
    #     and so does the (a,b)-antisymmetric part (the operator eps (Q_a Q_b) is symmetric in flavour)
    N = rnd((3, 3, 3, 3)) * 1e-18
    Nsym = sum(np.transpose(N, perm + (3,)) for perm in itertools.permutations(range(3))) / 6.0
    Nanti = N - np.transpose(N, (1, 0, 2, 3))
    for nm, dC in (("totally_symmetric_abc", Nsym), ("ab_antisymmetric", Nanti)):
        alt = compute_full_d5_proton_decay(CL + dC, CR, *args)
        chk[nm] = max(abs(alt[k] / base[k] - 1.0) for k in ("tau_K_total_yr", "tau_pi_total_yr"))
    # (ii) the neutral wino drops out of p -> pi+ nu_bar (D_0abl is antisymmetric in (a, b), V_a0 V_b0 symmetric)
    CLs = 0.5 * (CL + np.transpose(CL, (1, 0, 2, 3)))
    ch_only = compute_full_d5_proton_decay(CLs, CR, *args, wino_dressing="charged_only")
    chk["neutral_drops_out_of_pi"] = abs(ch_only["tau_pi_total_yr"] / compute_full_d5_proton_decay(CLs, CR, *args)["tau_pi_total_yr"] - 1.0)
    # (iii) simultaneous sign flip of M_2 and mu leaves all rates invariant; rates scale as |C|^2
    flip = compute_full_d5_proton_decay(CL, CR, V, 0.95, ylep, 4.0e5, -1.7e3, -5.0e4)
    chk["M2_mu_simultaneous_sign_flip"] = max(abs(flip[k] / base[k] - 1.0) for k in ("tau_K_total_yr", "tau_pi_total_yr"))
    dbl = compute_full_d5_proton_decay(2.0 * CL, 2.0 * CR, *args)
    chk["amplitude_scaling"] = max(abs(4.0 * dbl[k] / base[k] - 1.0) for k in ("tau_K_total_yr", "tau_pi_total_yr"))
    # (iv) complex conjugation of all couplings (CP) leaves the rates invariant
    cc = compute_full_d5_proton_decay(CL.conj(), CR.conj(), V.conj(), 0.95, ylep, 4.0e5, 1.7e3, 5.0e4)
    chk["CP_conjugation"] = max(abs(cc[k] / base[k] - 1.0) for k in ("tau_K_total_yr", "tau_pi_total_yr"))
    # (v) rephasing of the mass eigenvectors U_fL -> U_fL P_f, U_fR -> U_fR P_f (f = u, d, e) is unphysical. With the
    #     callers' construction it acts as C5L_abcl -> P_u*_a P_u*_b P_u*_c P_e*_l C5L, C5R_abcl -> P_u_a P_e_b P_u_c
    #     P_d_l C5R, V -> P_u* V P_d. LLLL, RRRR and total rates of both channels must be invariant.
    def all_rates(cl, cr, v):
        am = d5_amplitudes(cl, cr, v, 0.95, ylep, 4.0e5, 1.7e3, 5.0e4)
        o = []
        for la, ra in ((am["amp_K_L"], am["amp_K_R"]), (am["amp_pi_L"], am["amp_pi_R"])):
            o += [sum(abs(x) ** 2 for x in la), sum(abs(x) ** 2 for x in ra), sum(abs(x + y) ** 2 for x, y in zip(la, ra))]
        return np.array(o)

    r0, worst_re, worst_legacy = all_rates(CL, CR, V), 0.0, 0.0
    leg0 = compute_full_d5_proton_decay(CL, CR, *args, **D5_LEGACY_PUBLISHED)["tau_K_total_yr"]
    for _ in range(25):
        pu, pd_, pe = (np.exp(1j * rng.uniform(0.0, 2.0 * math.pi, 3)) for _ in range(3))
        CL2 = np.einsum("abcl,a,b,c,l->abcl", CL, pu.conj(), pu.conj(), pu.conj(), pe.conj())
        CR2 = np.einsum("abcl,a,b,c,l->abcl", CR, pu, pe, pu, pd_)
        V2 = pu.conj()[:, None] * V * pd_[None, :]
        worst_re = max(worst_re, float(np.max(np.abs(all_rates(CL2, CR2, V2) / r0 - 1.0))))
        worst_legacy = max(worst_legacy, abs(compute_full_d5_proton_decay(CL2, CR2, V2, *args[1:], **D5_LEGACY_PUBLISHED)["tau_K_total_yr"] / leg0 - 1.0))
    chk["eigenvector_rephasing"] = worst_re
    assert worst_legacy > 0.1          # documents that the v1.3.0 convention was NOT rephasing invariant
    assert all(v_ < 1.0e-10 for v_ in chk.values()), chk
    # a single sign flip of mu (relative LLLL/RRRR sign) is NOT a symmetry; its size is reported, not asserted away
    mu_flip = compute_full_d5_proton_decay(CL, CR, V, 0.95, ylep, 4.0e5, 1.7e3, -5.0e4)
    single_flip = mu_flip["tau_K_total_yr"] / base["tau_K_total_yr"]
    assert abs(mu_flip["tau_K_LLLL_yr"] / base["tau_K_LLLL_yr"] - 1.0) < 1e-12 and abs(mu_flip["tau_K_RRRR_yr"] / base["tau_K_RRRR_yr"] - 1.0) < 1e-12
    # (vi) the legacy pins reproduce the v1.3.0 contraction; on (a,b)-symmetric tensors "charged_only" equals wino_F(neutral=False)
    leg = d5_amplitudes(CLs, CR, *args, **D5_LEGACY_PUBLISHED)
    k1, k2 = chiral_K_factors()
    pref = leg["amp_K_L"][0] / (k1 * wino_F(CLs, V, 0, 1, False)[0] + k2 * wino_F(CLs, V, 1, 0, False)[0])
    for l in range(3):
        assert abs(leg["amp_K_L"][l] - pref * (k1 * wino_F(CLs, V, 0, 1, False)[l] + k2 * wino_F(CLs, V, 1, 0, False)[l])) < 1e-10 * abs(leg["amp_K_L"][l])
    return dict(
        gate1_literature=dict(
            reference="Aoki, Izubuchi, Shintani, Soni, Phys. Rev. D 96, 014506 (2017), App. A eqs. (31), (33) and Table 4",
            LO_BChPT_K_us_d_GeV2=w_us_d_chpt, LO_BChPT_K_ud_s_GeV2=w_ud_s_chpt,
            lattice_direct_K_us_d_GeV2=lat_us_d, lattice_direct_K_ud_s_GeV2=lat_ud_s,
            ratio_ud_s_over_us_d_BChPT=chpt_ratio, ratio_ud_s_over_us_d_lattice=lat_ratio,
            lattice_ratio_relative_error=lat_ratio_rel_err,
            note="the benchmark fixes WHICH hadronic structure carries the large factor; it does not validate the "
                 "absolute rate normalisation (no published full d=5 lifetime is reproduced here: OPEN)",
        ),
        gate2_wino_dressing=wino,
        gate3_invariances_max_relative_residuals=chk,
        gate3_v1p3p0_convention_max_relative_change_under_rephasing=worst_legacy,
        gate3_tau_K_ratio_under_single_mu_sign_flip_random_tensor=single_flip,
        open_items=[
            "relative sign of the LLLL and RRRR amplitudes (physical sign of mu): both signs must be reported; a referee "
            "derivation (physical mu*M_2 > 0 = this code's mu*M_wino < 0 branch for the 10_H pair) is not yet asserted here",
            "absolute normalisation: no published full d=5 lifetime is reproduced",
            "leading-order chiral matrix elements overshoot the direct lattice values by 17-32% (rates too fast by ~1.4-1.75)",
            "short/long-distance factors A_S = 2.0 (same for LLLL and RRRR) and A_L = 1.25 are unsourced",
            "RRRR dressing keeps the top squark only (for the hierarchical PH16 point charm/up squarks change the RRRR "
            "rate by < 3% according to the Gate-4 referee; not asserted here and not true for non-hierarchical tensors)",
            "degenerate sfermions (one loop function for all LLLL dressings); non-degenerate case not derived",
            "callers use diagonal triplet masses at M_U with one sign choice of each effective M_T^-1; the combined range "
            "covers real signs only, not complex relative phases of the M_T^-1",
            "the DMM real-Parity cancellation fit depends on the sign of mu (both are stored)",
            "the pinned dependents (C36, C42 global search, d=6/unification script) evaluate a single sign of mu",
            "callers omit the 120_H LLLL operator and the Y = 4/3 RRRR triplet operator",
            "sibling routine compute_gen_resolved_d5_pdecay (C37 script) still has the v1.3.0 dressing and conventions",
        ],
    )


def su5_like_consistency_points(**dressing):
    """Two minimal-SU(5)-like points (flavour-symmetric, hierarchical tensors). NOT a literature calibration: no
    published number is compared (the name verify_goto_nihei_su5_calibration is kept below as an alias only)."""
    v = 174.104
    s12, s23, s13, dckm = 0.225, 0.040, 0.0035, 1.144
    c12, c23, c13 = math.sqrt(1 - s12**2), math.sqrt(1 - s23**2), math.sqrt(1 - s13**2)
    V = np.array([
        [c12 * c13, s12 * c13, s13 * np.exp(-1j * dckm)],
        [-s12 * c23 - c12 * s23 * s13 * np.exp(1j * dckm), c12 * c23 - s12 * s23 * s13 * np.exp(1j * dckm), s23 * c13],
        [s12 * s23 - c12 * c23 * s13 * np.exp(1j * dckm), -c12 * s23 - s12 * c23 * s13 * np.exp(1j * dckm), c23 * c13],
    ], dtype=complex)
    out = {}
    for label, tb, msq, mw, mu in [
        ("SU5_tb3_1TeV", 3.0, 1000.0, 200.0, 500.0),
        ("SU5_tb50_10TeV", 50.0, 10000.0, 500.0, 2000.0),
    ]:
        sb, cb = tb / math.sqrt(1.0 + tb**2), 1.0 / math.sqrt(1.0 + tb**2)
        yu_d = np.diag([5.0e-4, 0.25, 90.0]) / (v * sb)
        yd_d = np.diag([1.1e-3, 0.023, 1.1]) / (v * cb)
        M_T = 2.0e16
        C5L = np.zeros((3, 3, 3, 3), dtype=complex)
        C5R = np.zeros((3, 3, 3, 3), dtype=complex)
        Y_QL, Y_ue, Y_ud = V @ yd_d, yu_d @ V.conj(), V @ yd_d
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    for l in range(3):
                        if not (a == b == c):
                            C5L[a, b, c, l] = yu_d[a, b] * Y_QL[c, l] / M_T
                        C5R[a, b, c, l] = Y_ue[a, b] * Y_ud[c, l] / M_T
        ylep = [0.511e-3 / (v * cb), 0.1057 / (v * cb), 1.777 / (v * cb)]
        out[label] = compute_full_d5_proton_decay(C5L, C5R, V, 0.95, ylep, msq, mw, mu, **dressing)
    return out


verify_goto_nihei_su5_calibration = su5_like_consistency_points   # historical name used by dependents


def run_complete_d5_multitriplet_audit(ph16_params=None):
    with open(DATA_DIR / "paper30_master_verification_results.json") as f:
        stored_ps = json.load(f)["flavor"]["SUSY_PH16_a13_h23"]["params"]
    # the published-number regressions apply to the stored PH16 point only (also when it is passed explicitly)
    default_point = ph16_params is None or json.dumps(ph16_params, sort_keys=True) == json.dumps(stored_ps, sort_keys=True)
    gates = verify_d5_dressing_gates()
    clebsch = derive_exact_clifford_triplet_clebsches()
    cal = su5_like_consistency_points()
    cal_legacy = su5_like_consistency_points(**D5_LEGACY_PUBLISHED)
    with open(DATA_DIR / "complete_d5_proton_decay_results_v1p3p0_published_dressing.json") as f:
        published = json.load(f)
    # Gate 3 (regression): the legacy pins reproduce the published v1.3.0 calibration numbers exactly
    for lab, row in published["su5_LLLL_RRRR_calibration"].items():
        for k_, v_ in row.items():
            if isinstance(v_, float):
                assert abs(cal_legacy[lab][k_] / v_ - 1.0) < 1.0e-12, (lab, k_)
    # Gate 3 (limit): at the minimal-SU(5)-like consistency points (flavour-symmetric, hierarchical tensor) the complete
    # dressing changes tau(p -> K+ nu_bar) by less than a factor 2 and leaves tau(p -> pi+ nu_bar) within 1e-9
    for lab in cal:
        assert 0.5 < cal[lab]["tau_K_LLLL_yr"] / cal_legacy[lab]["tau_K_LLLL_yr"] < 2.0, lab

    if ph16_params is None:
        with open(DATA_DIR / "paper30_master_verification_results.json") as f:
            ph16_params = json.load(f)["flavor"]["SUSY_PH16_a13_h23"]["params"]

    ps = ph16_params
    H = np.array(ps["H"], dtype=float)
    F = np.diag(ps["F_diag"]).astype(float)
    a12, a13, a23 = ps["A_12_13_23"]
    A = np.array([[0.0, a12, a13], [-a12, 0.0, a23], [-a13, -a23, 0.0]], dtype=float)
    r, s, c_e, c_u, c_nu = ps["r"], ps["s"], ps["c_e"], ps["c_u"], ps["c_nu"]

    tanb, v = 50.0, 174.104
    sb, cb = tanb / math.sqrt(1.0 + tanb**2), 1.0 / math.sqrt(1.0 + tanb**2)
    vu, vd = v * sb, v * cb

    def exact_lr_diag(M):
        evals, U = np.linalg.eigh(M)
        order = np.argsort(np.abs(evals))
        evals, U = evals[order], U[:, order]
        return np.abs(evals), U.copy(), U * np.where(evals >= 0.0, 1.0, -1.0)[None, :]

    _, UuL, UuR = exact_lr_diag(r * (H + s * F + 1j * c_u * A))
    _, UdL, UdR = exact_lr_diag(H + F + 1j * A)
    _, UeL, UeR = exact_lr_diag(H - 3.0 * F + 1j * c_e * A)
    Vckm = UuL.conj().T @ UdL

    # Exact simultaneous light-Higgs doublet mixing unitarity (sum |U_u|^2 <= 1, sum |V_d|^2 <= 1),
    # including the exact factor of 3 from H_d(15,2,2) Clebsch 1/sqrt(3) vs H_d(1,2,2) Clebsch 1:
    k_d120 = math.sqrt(((3.0 + c_e) / 4.0) ** 2 + 3.0 * ((1.0 - c_e) / 4.0) ** 2)
    k_u120 = math.sqrt(((3.0 * c_u + c_nu) / 4.0) ** 2 + 3.0 * ((c_u - c_nu) / 4.0) ** 2)
    Uu1, Vd2, Vd34 = 0.955, 0.860, 0.380
    Vd1 = Uu1 / (abs(r) / tanb)
    Uu2 = Vd2 * (abs(r * s) / tanb)
    Uu34 = Vd34 * (abs(r) * k_u120) / (tanb * k_d120)
    assert Uu1**2 + Uu2**2 + Uu34**2 <= 1.0 + 1e-9
    assert Vd1**2 + Vd2**2 + Vd34**2 <= 1.0 + 1e-9

    Y10 = H.astype(complex) / (vd * Vd1)
    Y126 = F.astype(complex) / (vd * Vd2)
    Y120 = (1j * A) * (k_d120 / (vd * Vd34))

    def bm(Yg):
        return dict(
            QQ=UuL.conj().T @ Yg @ UuL.conj(),
            QL=UuL.conj().T @ Yg @ UeL.conj(),
            ue=UuR.T @ Yg @ UeR,
            ud=UuR.T @ Yg @ UdR,
        )

    M10, M126, M120 = bm(Y10), bm(Y126), bm(Y120)
    s3, s2, M_U = math.sqrt(3.0), math.sqrt(2.0), 7.97e15
    yt_msusy = 0.95
    ylep = [0.511e-3 / vd, 0.1057 / vd, 1.777 / vd]

    def make_C5(Yqq, Yql, Yue, Yud, cqq, cql, cue, cud):
        C5L = np.zeros((3, 3, 3, 3), dtype=complex)
        C5R = np.zeros((3, 3, 3, 3), dtype=complex)
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    for l in range(3):
                        if not (a == b == c):
                            C5L[a, b, c, l] = (cqq * Yqq[a, b]) * (cql * Yql[c, l]) / M_U
                        C5R[a, b, c, l] = (cue * Yue[a, b]) * (cud * Yud[c, l]) / M_U
        return C5L, C5R

    C5L_10, C5R_10 = make_C5(M10["QQ"], M10["QL"], M10["ue"], M10["ud"], 1.0, 1.0, 1.0, 1.0)
    C5L_126, C5R_126 = make_C5(M126["QQ"], M126["QL"], M126["ue"], M126["ud"], s3, s3, s3, s3)
    C5L_120, C5R_120 = make_C5(np.zeros((3, 3), complex), np.zeros((3, 3), complex), M120["ue"], M120["ud"], 0.0, 0.0, s2, s2)
    C5L_all, C5R_all = C5L_10 + C5L_126 + C5L_120, C5R_10 + C5R_126 + C5R_120

    def find_Msq_SK(cL, cR, mu=2000.0, mw=500.0, dressing=None):
        lo, hi = 2e3, 1e8
        for _ in range(80):
            mid = math.sqrt(lo * hi)
            if compute_full_d5_proton_decay(cL, cR, Vckm, yt_msusy, ylep, mid, mw, mu, **(dressing or {}))["tau_K_total_yr"] < 5.9e33:
                lo = mid
            else:
                hi = mid
        return hi

    dft_fn = lambda m: (6.0 * yt_msusy**2 / (4.0 * math.pi**2)) * ((m / 125.25) ** 2) * math.log(M_U / m)

    def build_scenarios(dressing, both_mu_signs):
        """both_mu_signs=False: v1.3.0 layout (mu > 0 only; used for the legacy regression).
        both_mu_signs=True: every unqualified field is the WORSE sign of mu (larger M_sq^min); both branches are stored."""
        scenarios = {}
        for label, (cL, cR), mu_v in [
            ("Isolated_T10_mu2TeV", (C5L_10, C5R_10), 2000.0),
            ("Isolated_T10_mu500GeV", (C5L_10, C5R_10), 500.0),
            ("DW40x_T10_only_mu2TeV", (C5L_10 / 40.0, C5R_10 / 40.0), 2000.0),
            ("DW40x_T10_only_mu500GeV", (C5L_10 / 40.0, C5R_10 / 40.0), 500.0),
            ("Isolated_T126_611_at_MU", (C5L_126, C5R_126), 2000.0),
            ("Isolated_T120_611_at_MU", (C5L_120, C5R_120), 2000.0),
            ("Combined_T10_T126_T120_at_MU", (C5L_all, C5R_all), 2000.0),
        ]:
            def one(mu_signed):
                r12 = compute_full_d5_proton_decay(cL, cR, Vckm, yt_msusy, ylep, 12000.0, 500.0, mu_signed, **dressing)
                msq_sk = find_Msq_SK(cL, cR, mu=mu_signed, dressing=dressing)
                return dict(
                    tau_12TeV_K_LLLL_yr=r12["tau_K_LLLL_yr"],
                    tau_12TeV_K_RRRR_yr=r12["tau_K_RRRR_yr"],
                    tau_12TeV_K_total_yr=r12["tau_K_total_yr"],
                    tau_12TeV_pi_total_yr=r12["tau_pi_total_yr"],
                    dominant_K_LLLL=r12["dominant_K_LLLL"],
                    dominant_K_RRRR=r12["dominant_K_RRRR"],
                    Msq_min_SK_TeV=round(msq_sk / 1e3, 1),
                    Delta_FT_SK=round(dft_fn(msq_sk), 1),
                )

            pos = one(mu_v)
            if not both_mu_signs:
                scenarios[label] = pos
                continue
            neg = one(-mu_v)
            worse = pos if pos["Msq_min_SK_TeV"] >= neg["Msq_min_SK_TeV"] else neg
            scenarios[label] = dict(
                worse,
                quoted_branch="mu_times_Mwino_positive" if worse is pos else "mu_times_Mwino_negative",
                Msq_min_SK_TeV_worse_mu_sign=worse["Msq_min_SK_TeV"],
                mu_times_Mwino_positive=pos,
                mu_times_Mwino_negative=neg,
            )
        return scenarios

    scenarios = build_scenarios({}, True)
    # the effective signs of the 126 and 120 triplet masses relative to the 10 (and the sign of mu) are not fixed here:
    comb_range = sorted(
        round(find_Msq_SK(C5L_10 + s126 * C5L_126 + s120 * C5L_120, C5R_10 + s126 * C5R_126 + s120 * C5R_120, mu=smu * 2000.0) / 1e3, 1)
        for s126 in (1.0, -1.0) for s120 in (1.0, -1.0) for smu in (1.0, -1.0))
    scenarios["Combined_T10_T126_T120_at_MU"]["Msq_min_SK_TeV_range_over_signs_of_MT126_MT120_mu"] = [comb_range[0], comb_range[-1]]
    scenarios_legacy = build_scenarios(D5_LEGACY_PUBLISHED, False)
    # Gate 3 (regression): the legacy pins reproduce every published v1.3.0 scenario number exactly
    for lab, row in (published["scenarios"].items() if default_point else ()):
        for k_, v_ in row.items():
            if isinstance(v_, float):
                assert abs(scenarios_legacy[lab][k_] / v_ - 1.0) < 1.0e-12, (lab, k_)
            else:
                assert scenarios_legacy[lab][k_] == v_, (lab, k_)

    # 11-channel Pati-Salam real-Parity vs. complex DMM multi-triplet cancellation audit:
    pairs_T = [("10", M10["QQ"], M10["ue"], 1.0, 1.0), ("126_6", M126["QQ"], M126["ue"], s3, s3), ("120_6", np.zeros((3, 3), complex), M120["ue"], 0.0, s2)]
    pairs_Tb = [("10", M10["QL"], M10["ud"], 1.0, 1.0), ("126_6", M126["QL"], M126["ud"], s3, s3), ("120_6", np.zeros((3, 3), complex), M120["ud"], 0.0, s2), ("120_10", M120["QL"], np.zeros((3, 3), complex), s2, 0.0)]

    def get_6_amps(C5L, C5R, msq=12000.0, mw=500.0, mu=2000.0, dressing=None):
        am = d5_amplitudes(C5L, C5R, Vckm, yt_msusy, ylep, msq, mw, mu, **(dressing or {}))
        return np.array([am["amp_K_L"][l] + am["amp_K_R"][l] for l in range(3)]
                        + [am["amp_pi_L"][l] + am["amp_pi_R"][l] for l in range(3)], dtype=complex)

    def dmm_audit(dressing, tau_K_T10_ref, signed_mixed, mu_dmm):
        bnames, bcols, bCL, bCR = [], [], [], []
        for na, yqq, yue, cqq, cue in pairs_T:
            for nb, yql, yud, cql, cud in pairs_Tb:
                cL, cR = make_C5(yqq, yql, yue, yud, cqq, cql, cue, cud)
                if signed_mixed and {na, nb} == {"10", "126_6"}:
                    cR = -cR          # eta_T * eta_Tbar = -1 for exactly one 126 leg (signed Clifford Clebsch, asserted)
                if np.linalg.norm(cL) + np.linalg.norm(cR) > 0:
                    bnames.append(f"({na},{nb})")
                    bCL.append(cL)
                    bCR.append(cR)
                    bcols.append(get_6_amps(cL, cR, 12000.0, 500.0, mu_dmm, dressing))

        A_mat = np.column_stack(bcols)
        a0, Ar = A_mat[:, 0], A_mat[:, 1:]
        xr_real, _, _, _ = np.linalg.lstsq(np.vstack([Ar.real, Ar.imag]), np.concatenate([-a0.real, -a0.imag]), rcond=None)
        xf_real = np.concatenate(([1.0], xr_real))
        res_r12 = compute_full_d5_proton_decay(
            sum(xf_real[k] * bCL[k] for k in range(len(bnames))),
            sum(xf_real[k] * bCR[k] for k in range(len(bnames))),
            Vckm, yt_msusy, ylep, 12000.0, 500.0, mu_dmm, **dressing,
        )
        xr_cmp, _, rk_c, _ = np.linalg.lstsq(Ar, -a0, rcond=None)
        xf_cmp = np.concatenate(([1.0 + 0j], xr_cmp))
        cancel_factor_SK = math.sqrt(5.9e33 / tau_K_T10_ref)
        return dict(
            active_PS_channels=bnames,
            complex_rank=int(rk_c),
            complex_residual_norm_below_1e_30=bool(float(np.linalg.norm(A_mat @ xf_cmp)) < 1.0e-30),
            complex_max_abs_MTinv_MU=round(float(np.max(np.abs(xf_cmp))), 4),
            required_amplitude_cancellation_vs_T10_SK_12TeV=round(cancel_factor_SK, 1),
            real_Parity_max_abs_MTinv_MU=round(float(np.max(np.abs(xf_real))), 2),
            real_Parity_12TeV_tau_K_yr=res_r12["tau_K_total_yr"],
            real_Parity_12TeV_tau_pi_yr=res_r12["tau_pi_total_yr"],
        )

    assert clebsch["exact_clebsch_ratios"]["signed_126_vs_10"] == dict(eta_T_ue_over_QQ=-1.0, eta_Tbar_ud_over_QL=-1.0)
    t10_worse = scenarios["Isolated_T10_mu2TeV"]["tau_12TeV_K_total_yr"]          # worse sign of mu by construction
    assert t10_worse == min(scenarios["Isolated_T10_mu2TeV"][k_]["tau_12TeV_K_total_yr"] for k_ in ("mu_times_Mwino_positive", "mu_times_Mwino_negative"))
    dmm_new = dict(
        note="the real-Parity fit is redone for each sign of mu (a coefficient set fitted at one sign does not cancel at "
             "the other); required_amplitude_cancellation uses the worse-sign isolated-T_10 lifetime in both blocks",
        mu_times_Mwino_positive=dmm_audit({}, t10_worse, True, 2000.0),
        mu_times_Mwino_negative=dmm_audit({}, t10_worse, True, -2000.0),
    )
    dmm_legacy = dmm_audit(D5_LEGACY_PUBLISHED, scenarios_legacy["Isolated_T10_mu2TeV"]["tau_12TeV_K_total_yr"], False, 2000.0)
    for k_, v_ in (published["DMM_11channel_cancellation_12TeV"].items() if default_point else ()):
        if k_ == "complex_residual_norm":
            continue                                   # numerical zero of a least-squares solve
        if isinstance(v_, float):
            assert abs(dmm_legacy[k_] / v_ - 1.0) < 1.0e-9, k_
        else:
            assert dmm_legacy[k_] == v_, k_

    return dict(
        version="v1.3.1",
        clifford_triplet_clebsch_ratios=clebsch["exact_clebsch_ratios"],
        su5_LLLL_RRRR_calibration=cal,
        simultaneous_unitarity_yukawas=dict(
            Uu1=Uu1, Vd1=round(Vd1, 4), Uu2=round(Uu2, 4), Vd2=Vd2, Uu34=round(Uu34, 4), Vd34=Vd34,
            sum_Uu_sq=round(Uu1**2 + Uu2**2 + Uu34**2, 4), sum_Vd_sq=round(Vd1**2 + Vd2**2 + Vd34**2, 4),
            max_Y10=round(float(np.max(np.abs(Y10))), 4),
            max_Y126=round(float(np.max(np.abs(Y126))), 4),
            max_Y120=round(float(np.max(np.abs(Y120))), 4),
            f2_over_f3_vs_h22_over_h33=round(abs(F[1, 1] / F[2, 2]) / abs(H[1, 1] / H[2, 2]), 2),
        ),
        scenarios=scenarios,
        DMM_11channel_cancellation_12TeV=dmm_new,
        d5_dressing_gates=gates,
        legacy_regression_against_published_v1p3p0_checked=bool(default_point),
        superseded_v1p3p0_published_dressing=dict(
            note="charged-wino-only LLLL dressing with swapped chiral factors (D5_LEGACY_PUBLISHED); regression only",
            su5_LLLL_RRRR_calibration=cal_legacy,
            scenarios=scenarios_legacy,
            DMM_11channel_cancellation_12TeV=dmm_legacy,
        ),
        worse_mu_sign_over_v1p3p0_tau_K_12TeV={lab: scenarios[lab]["tau_12TeV_K_total_yr"] / scenarios_legacy[lab]["tau_12TeV_K_total_yr"] for lab in scenarios},
        scenarios_note="every unqualified scenario field is the WORSE sign of mu (see quoted_branch); both branches are stored",
        su5_LLLL_RRRR_calibration_note="two minimal-SU(5)-like consistency points; NOT a literature calibration (historical key name)",
        verdict=(
            "v1.3.1 (complete-wino dressing, literature chiral factors, rephasing-covariant contractions; operator "
            "content as in v1.3.0, i.e. WITHOUT the 120_H LLLL and Y=4/3 RRRR triplet contributions): un-fine-tuned "
            "12-30 TeV Mini-Split SUSY PH16_a13_h23 at tan(beta)=50 remains excluded by d=5 proton decay for both signs "
            "of mu. M_sq^min (TeV), worse sign of mu: "
            f"isolated T_10 (|mu| = 2 TeV) {scenarios['Isolated_T10_mu2TeV']['Msq_min_SK_TeV_worse_mu_sign']}, "
            f"T_126(6,1,1) {scenarios['Isolated_T126_611_at_MU']['Msq_min_SK_TeV_worse_mu_sign']}, "
            f"T_120(6,1,1) {scenarios['Isolated_T120_611_at_MU']['Msq_min_SK_TeV_worse_mu_sign']}; combined uncancelled "
            f"{comb_range[0]}-{comb_range[-1]} over the undetermined signs of the 126/120 triplet masses and of mu "
            f"(v1.3.0 convention: {scenarios_legacy['Combined_T10_T126_T120_at_MU']['Msq_min_SK_TeV']}). "
            "The favourable-sign numbers must not be quoted. Tier: CONDITIONAL on degenerate sfermions, diagonal triplet "
            "masses at M_U, the stated operator content, leading-order chiral matrix elements, A_S = 2.0 and A_L = 1.25; "
            "OPEN: relative LLLL/RRRR sign (physical sign of mu) and absolute normalisation (no published full d=5 "
            "lifetime reproduced). See d5_dressing_gates.open_items."
        ),
    )


if __name__ == "__main__":
    res = run_complete_d5_multitriplet_audit()
    with open(DATA_DIR / "complete_d5_proton_decay_results.json", "w") as f:
        json.dump(res, f, indent=2, allow_nan=False)
    rng_ = res["scenarios"]["Combined_T10_T126_T120_at_MU"]["Msq_min_SK_TeV_range_over_signs_of_MT126_MT120_mu"]
    print(f"[Complete d=5 LLLL+RRRR Audit PASS] Combined uncancelled M_sq^min = {rng_[0]}-{rng_[1]} TeV over undetermined signs")
