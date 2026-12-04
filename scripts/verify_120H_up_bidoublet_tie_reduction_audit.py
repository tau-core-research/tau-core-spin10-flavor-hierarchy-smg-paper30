#!/usr/bin/env python3
r"""
Stage-A 4-Gate verification (revision 8; revisions 1, 3, 4, 5, 6 and 7 were failed by hostile Gate-4 audits):
which restrictions of the PH14-Koide flavor ledger (14 parameters, claim C36) are compatible with the data,
and do the zero walls published in C36 survive a global search?

Model (Paper 30, parity-Hermitian 10_H + 126bar_H + 120_H Yukawa sector):

    M_d     = H + F + i A,              M_e     = H - 3 F + i c_e  A,
    M_u     = r (H + s F + i c_u A),    M_nu_D  = r (H - 3 s F + i c_nu A),   M_R = c_R F,

H, F real symmetric (h23 = 0, F diagonal), A real antisymmetric (a13 = 0). Under SU(4)_C x SU(2)_L x SU(2)_R,
120 = (1,2,2) + (15,2,2) + (6,3,1) + (6,1,3) + (10,1,1) + (10bar,1,1): exactly two bidoublets, hence two
up-type and two down-type doublets. With light-doublet components (k_d1, k_d15), (k_u1, k_u15):

    d : k_d1 + k_d15,   e    : k_d1 - 3 k_d15,     u : k_u1 + k_u15,   nu_D : k_u1 - 3 k_u15

(derived in Gate 2 from an explicit Spin(10) Clifford construction; agrees with Grimus & Kuhbock,
Phys. Lett. B 643 (2006) 182 and Dutta, Mimura & Mohapatra, Phys. Rev. D 72 (2005) 075009). Hence
c_e = (k_d1 - 3 k_d15)/(k_d1 + k_d15), c_nu/c_u = (k_u1 - 3 k_u15)/(k_u1 + k_u15); pure (1,2,2) gives +1,
pure (15,2,2) gives -3, and c_u = c_nu = 0 <=> k_u1 = k_u15 = 0 (the light H_u has no 120_H component).

Restrictions ("atoms") and their status:
    declared before any fit (4):  c_nu = -3 c_u,  c_nu = + c_u,  c_e = -3,  c_e = +1
    post-hoc zero re-tests (11):  c_u, c_nu, c_e, h11, h22, h33, h12, h13, a12, a23, s  set to 0
The post-hoc atoms were added after the archive search found basins the published local fits had missed; every
model carries the flag `declared_before_fitting`. The scan is hierarchical: all 15 single atoms, then every
compatible pair of surviving atoms, then triples whose pairs all survive, and so on. This pruning is a heuristic:
a sub-model has a larger chi^2 minimum, but its Wilks p-value (more removed parameters) is not guaranteed smaller.

Data sets:
    (18)  the 18 observables of the parent PH14-Koide audit (lepton delta_CP not fitted);
    (19)  the same plus delta_CP^lepton from NuFIT 6.0 normal ordering (Esteban et al., JHEP 12 (2024) 216,
          arXiv:2410.05380, Table 1), both published variants:
              IC19 without SK-atm : 177 (+19/-20) deg, 3 sigma 96 -> 422 deg
              IC24 with SK-atm    : 212 (+26/-41) deg, 3 sigma 124 -> 364 deg
          The NuFIT profile is non-Gaussian; it is approximated by a two-sided Gaussian whose widths reproduce the
          published 3 sigma range (sigma_up = (hi - c)/3, sigma_low = (c - lo)/3). For IC19 this gives
          sigma_up = 82 deg against a published 1 sigma of 19 deg, i.e. it under-penalises delta_CP ~ 250 deg; for
          IC24 sigma_low = 29 deg against a published 41 deg, i.e. it over-penalises delta_CP below 212 deg.
          The other oscillation targets are those of the parent audit (NuFIT-5.2-like, sin^2 theta_23 = 0.51 +- 0.06).

Method:
  - Koide-Brannen lepton-ratio constraints by staged penalty continuation (1e2 -> 1e4 -> 1e6 -> 1e7). The delta_CP
    residual uses the unrounded phase. Every converged point carries its nominal Super-K status.
  - Archive-based multi-start search in parallel, Super-K-aware: every pool keeps its best points AND its best
    Super-K-safe points, and both sets seed every model (the restricted quantities are simply set to their
    targets by the fit; no homotopy), plus local perturbations and wide restarts with random sign flips; in addition
    (30% of the number of wide restarts, never screened) restarts in the large-|s| region (|s| in 3..200, |c_u|,
    |c_nu| in 0.1..200, log-uniform, both signs), which the 6th referee showed to host basins that restarts around |s| ~ 0.2 never reach. In every round the pool leaders are polished with
    exact constraints (the penalty fits are only approximately converged), and the two (19) data sets, which differ
    only in the delta_CP term, exchange their pool leaders until no leader improves. A search stops after two rounds
    without improvement or at its round cap (recorded). Every reported minimum is an UPPER BOUND, and every REJECTED
    tier is a search statement.
  - Seed archive (declared input, data/120H_up_bidoublet_tie_reduction_seed_archive.json; sha256 recorded in the
    output): best points of earlier revisions of this search and of the 4th/5th/6th referees' independent searches,
    offered as extra starting points. Some basins are reached by only a fraction of random-restart runs; the models
    whose minima the archive improved are listed in the output. Only starting points are taken from it.
  - Combinations are first pruned with the nominal-Super-K-gated tiers; afterwards every combination that could be
    not rejected on flavour data alone (all sub-combinations below the 5% Wilks threshold of the combination,
    which is conservative by nesting) is scanned as well. That rule is complete only as far as the minima of the
    sub-combinations are true minima; they are search upper bounds, so the flavour-only list is a search statement too.
    The Wilks threshold depends on the number of removed parameters, so a tier is not monotonic along the nesting
    (a sub-model can be 'not rejected' while a super-model is 'rejected'); chi^2 itself is monotonic (asserted).
  - Speed heuristics of the search (not of the reported polish): loose tolerances in the early penalty stages; a fit is
    abandoned ('screened_out') if after the first stage its chi^2 exceeds 4*max(best, best Super-K-safe)+10 of its
    model (first-stage budget 80 evaluations; only once the model has a Super-K-safe point; never for the
    large-|s| restarts); a model that has been
    quiet for two rounds receives a quarter of its own perturbation / wide seeds; a point is polished once per search.
  - Lepton-CP mirror (c_e, c_nu) -> (-c_e, -c_nu): exact symmetry of the 18 observables, delta_CP -> -delta_CP, for
    every model with free c_e and free-or-zero c_nu (FREE included; Gate 3); for c_e = 0 the map c_nu -> -c_nu alone is
    the exact mirror (Gate 3). Mirrors are added as seeds everywhere, and
    the delta_CP profile is symmetrised. Proton decay is not invariant, so gated minima are only approximately paired.
  - Before the final reports, the leaders of every model CARRIED TO THE delta_CP STAGE, of its carried super-models
    (projected) and of its carried sub-models (feasible points), from all four data sets, are re-fitted on every data
    set (consolidation).
  - Every reported point is the result of an SLSQP polish with the two Koide constraints imposed exactly and, for the
    gated minimum, the three nominal Super-K limits imposed as inequality constraints (margin >= 1e-6 dex). The
    ordinary penalty fits are Super-K-blind; where the best point of a pool is unsafe, the gated minimum is searched
    with a Super-K hinge inside the penalty fit (seeded by the pool) before the polish. Gated minima of models whose
    flavour-only optimum is unsafe remain the least certain numbers of this audit. The reported point is polished once more; `reported_point_stationary_under_repolish`
    records whether that gains < 1e-3 (a practical stationarity indicator, not a KKT certificate).
  - Nesting is enforced and asserted ON THE REPORTED (polished) VALUES and by parameter-space inclusion (so
    c_u = c_nu = 0 is nested in both ties c_nu = k c_u): a sub-model optimum is a feasible point of every model that
    contains it; it is entered into that model (with its mirror), re-fitted and polished there, because a sub-model
    optimum is in general not a minimum of the larger model. This is unconditional except for the gate-pruned
    combinations (scanned only for flavour-only completeness), whose optima are handed up only when lower. The nesting assert is therefore a
    consistency check, not a proof that the values are minima.
  - Two minima per model: `sk_safe_best` (nominal Super-K gate) and `flavour_only_best` (no proton-decay gate). A
    model rejected under the gate but not on flavour data alone is labelled
    EXCLUDED_ONLY_BY_NOMINAL_SK_GATE_degenerate_triplet_assumption, not NOT_SUPPORTED_BY_FLAVOUR_DATA.
  - Because FREE minima are only upper bounds, NOT_REJECTED requires the worst-case Wilks p-value computed with
    chi2_FREE = 0 (which bounds Delta chi^2 from above by chi2 of the restricted model).
  - THE PARENT PROTON-DECAY ROUTINE ASSUMES DEGENERATE, UNMIXED COLOUR TRIPLETS WITH FIXED WEIGHTS (10 : 126 = 1 : 3
    in the C5 coefficients). For every reported point the script also stores tau(p -> K nu) for 10_H only,
    126bar_H only, and for the relative 126/10 weight x in {1/4, 1/2, 1, 2, 4} with both relative signs, plus the
    flag `sk_safe_for_all_scanned_triplet_weights`. The scan minimum is an edge value, not a bound.
  - The constraint formulation is a superset of the parent's exact cubic elimination: it does not fix the sign
    pattern of the M_e eigenvalues nor the sign of r.

Tiers written to the JSON (computed, never typed in):
    per data set (three states, under the nominal gate):
                   REJECTED_BY_SEARCH = indicative Wilks p < 0.05 vs the FREE minimum found, OR conservative
                                        goodness-of-fit p <= 0.05, OR non-perturbative, OR |delta_CP pull| >= 3;
                   NOT_REJECTED       = not rejected AND worst-case (chi2_FREE = 0) Wilks p > 0.05;
                   INCONCLUSIVE       = neither (indicative p >= 0.05 but worst-case p <= 0.05);
                   also SEARCH_FAILED / NO_SK_SAFE_POINT_FOUND.
    overall      : CONDITIONAL            = NOT_REJECTED on (18) at 400 TeV, on both (19) variants and on (18) at 420 TeV;
                   CONDITIONAL_IN_TENSION = rejected on at least one of the (19) / 420 TeV sets;
                   INCONCLUSIVE           = no rejection but at least one INCONCLUSIVE;
                   NOT_SUPPORTED_BY_FLAVOUR_DATA / EXCLUDED_ONLY_BY_NOMINAL_SK_GATE_... = rejected on (18), by origin.
    REJECTED_BY_SEARCH is a numerical-search statement, not an exhaustive no-go.
    Nothing is booked in the canonical ledger (booked_in_ledger = false): adopting a restriction is an author decision
    and needs a doublet-mass-matrix realisation of its premise; c_u = c_nu = 0 is two complex conditions on that
    matrix and is not enforced by any symmetry shown here.

Leptogenesis (C19): the surviving points live in a different basin from the published one (different M_D and M_N).
At each reported point the script stores the heavy spectrum M_1,2,3, the Davidson-Ibarra bound
|eps_1| <= 3 M_1 (m_3 - m_1)/(16 pi v^2) (v = 174.10 GeV, SM normalisation; benchmark-asserted), the rigorous product
ceiling M_1 <= sigma_2 sigma_3 / m_2 (singular values of M_D; asserted on random seesaws), and the unflavoured
CP-asymmetry structure Im[(Y^dag Y)_ij^2] (zero for real M_D, M_R, i.e. for c_nu = 0). The parent's "Takagi ceiling"
sigma_2^2 / m_2 is NOT a bound (explicit counterexample asserted) and is stored only under a NOT_A_BOUND key.
Flavoured asymmetries, washout and eta_B are NOT recomputed: the C19 numbers refer to the published basin; their
status in the new basins is OPEN, and AT RISK wherever M_1 < 1e9 GeV.

Statistics: Delta chi^2 and Wilks p-values (1 dof per removed parameter) are indicative only (dof = 4-6, multi-basin
landscape); AIC/BIC are not quoted. Non-rejection of a restriction is not evidence for it. The Koide relations lock
m_e/m_tau and m_mu/m_tau, so the three charged-lepton pulls are one scale pull counted three times; goodness of fit is
quoted for the nominal dof and for the conservative dof - 2. Sum m_nu and sin^2 theta_23 of each point are reported
but not gated.

Conventions (AGENTS.md Gate 2):
  - Spin(10) Clifford algebra {Gamma_i, Gamma_j} = 2 delta_ij (i = 1..10), Jordan-Wigner basis on (C^2)^5; SO(6) ~ SU(4)_C
    on indices 1-6, SO(4) ~ SU(2)_L x SU(2)_R on 7-10; Sigma_ij = -(i/4)[Gamma_i, Gamma_j];
    B - L = (2/3)(Sigma_12 + Sigma_34 + Sigma_56); the 16 is the Gamma_11 = +1 eigenspace; Yukawa bilinears are
    psi^T B Gamma_[...] psi with Sigma^T B + B Sigma = 0.
  - Mixing: V_CKM = U_u^T U_d^*, U_PMNS = U_e^T U_nu, M_nu = -M_D M_R^{-1} M_D^T (as in the parent evaluator).
  - Mass matrices, RG targets, proton-decay inputs and the Koide-Brannen pole -> MSbar conversion are inherited from
    verify_parameter_reduction_pgm_koide_audit.py. The perturbativity cap uses the parent evaluator's Yukawa norms.

Strict `python3 -W error -B` compliance. Zero hardcoded user paths.
"""

from __future__ import annotations

import itertools
import json
import math
import hashlib
import os
import pickle
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import least_squares, minimize
from scipy.stats import chi2 as chi2_dist

SCRIPT_DIR = Path(__file__).resolve().parent
P30_ROOT = SCRIPT_DIR.parent
P30_DATA = P30_ROOT / "data"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import verify_parameter_reduction_pgm_koide_audit as pk  # noqa: E402
from verify_3gen_spin10_120H_parity_and_nogo import diag_hermitian  # noqa: E402
from verify_SUSY_10_126_120_parity_and_proton_decay import eval_parity_hermitian  # noqa: E402
from verify_complete_d5_proton_decay_multitriplet_LLLL_RRRR import compute_full_d5_proton_decay, mm_rect  # noqa: E402

# ---- PINNED TO THE SUPERSEDED v1.3.0 d=5 DRESSING (2026-12-04) ------------------------------------------------
# The stored results and asserts of this script were produced with the v1.3.0 LLLL dressing of
# compute_full_d5_proton_decay (charged wino only, swapped chiral K factors). The parent routine now defaults to
# the corrected physics (complete SU(2)_L wino dressing, literature chiral factors). Until this analysis is
# re-run and re-audited it is pinned to the published behaviour, so that it keeps reproducing its published
# numbers. Its d=5 lifetimes are NOT current: do not quote them without this caveat.
from verify_complete_d5_proton_decay_multitriplet_LLLL_RRRR import (  # noqa: E402
    D5_LEGACY_PUBLISHED as _D5_LEGACY_PUBLISHED,
    compute_full_d5_proton_decay as _compute_full_d5_current,
)


def compute_full_d5_proton_decay(*args, **kwargs):  # noqa: F811
    return _compute_full_d5_current(*args, **{**_D5_LEGACY_PUBLISHED, **kwargs})
# ---------------------------------------------------------------------------------------------------------------

p3f = pk.p3f
p3c = pk.p3c

N_OBS = 18
NAMES = ["f1", "f2", "f3", "h11", "h22", "h33", "h12", "h13", "a12", "a23", "s", "c_e", "c_u", "c_nu"]
PENALTY_STAGES = (1.0e2, 1.0e4, 1.0e6, 1.0e7)
PERT_CAP = 2.0
POOL_CAP = 600
ROUTE_I_M1_GEV = 5.6964442355e12   # C19 Route-I scale
QUICK = bool(os.environ.get("TAU_CORE_AUDIT_QUICK"))   # smoke-test mode ("rounds,per_rep,n_wide"): small search, separate output file
QUICK_SETTINGS = tuple(int(x) for x in os.environ.get("TAU_CORE_AUDIT_QUICK", "2,2,4").split(",")) if QUICK else None
TRIPLET_WEIGHT_SCAN = (0.25, 0.5, 1.0, 2.0, 4.0)
# NuFIT 6.0, normal ordering, Table 1 of arXiv:2410.05380: (best fit, 3 sigma low, 3 sigma high) in degrees
DCP_SPECS = {
    "NuFIT6.0_NO_IC19_noSKatm": (177.0, 96.0, 422.0),
    "NuFIT6.0_NO_IC24_SKatm": (212.0, 124.0, 364.0),
}

# ---- restriction atoms -------------------------------------------------------
ATOMS: dict = {f"{n}=0": ("fix", n, 0.0) for n in ("c_u", "c_nu", "c_e", "h11", "h22", "h33", "h12", "h13", "a12", "a23", "s")}
ATOMS.update({"c_e=+1": ("fix", "c_e", 1.0), "c_e=-3": ("fix", "c_e", -3.0),
              "c_nu=-3c_u": ("tie", -3.0), "c_nu=+c_u": ("tie", 1.0)})
DECLARED = frozenset({"c_e=+1", "c_e=-3", "c_nu=-3c_u", "c_nu=+c_u"})


def implied(atom: str, atoms: frozenset) -> bool:
    """True if every point of the model `atoms` satisfies the restriction `atom` (parameter-space inclusion)."""
    if atom in atoms:
        return True
    return ATOMS[atom][0] == "tie" and {"c_u=0", "c_nu=0"} <= atoms   # c_u = c_nu = 0 lies on every tie c_nu = k c_u


def includes(sub: frozenset, sup: frozenset) -> bool:
    """Model `sub` is a proper sub-model of `sup` in parameter space."""
    return sub != sup and all(implied(a, sub) for a in sup)


def compatible(atoms: frozenset) -> bool:
    if sum(1 for a in atoms if a.startswith("c_e=")) > 1:
        return False
    ties = [a for a in atoms if ATOMS[a][0] == "tie"]
    if len(ties) > 1:
        return False
    if ties and ("c_u=0" in atoms or "c_nu=0" in atoms):
        return False
    return True


def build_model(atoms: frozenset) -> tuple:
    fixed, ties = {}, {}
    for a in atoms:
        spec = ATOMS[a]
        if spec[0] == "fix":
            fixed[spec[1]] = spec[2]
        else:
            ties["c_nu"] = ("c_u", spec[1])
    return fixed, ties


SK_MARGIN_MIN = 1.0e-6     # dex; gated polish keeps log10(tau / limit) >= this, so the end point passes the strict gate


def mirror_point(v: dict, fixed: dict, ties: dict) -> tuple:
    """
    Lepton-CP mirror (c_e, c_nu) -> (-c_e, -c_nu): M_e -> M_e^*, M_nuD -> M_nuD^* (H, F real symmetric, A real
    antisymmetric, M_R = c_R F real), hence U_PMNS -> U_PMNS^*, while M_u, M_d are untouched. It is an EXACT symmetry of
    the 18 fitted observables that maps delta_CP(lepton) -> -delta_CP for every model in which c_e is free and c_nu is
    free or fixed to zero (asserted in Gate 3). If c_nu is tied to c_u the flip of c_e alone is only a search seed.
    For c_e = 0 with free c_nu the flip of c_nu alone is the exact mirror; other fixed c_e have none.
    Proton decay is NOT invariant, so under the Super-K gate the degeneracy is approximate.
    Returns (mirrored point or None, exact_symmetry_flag).
    """
    if "c_e" in fixed:
        # c_e = 0: M_e = H - 3F is real, so c_nu -> -c_nu alone conjugates M_nuD and hence U_PMNS (exact; Gate 3)
        if fixed["c_e"] == 0.0 and "c_nu" not in fixed and "c_nu" not in ties:
            w = dict(v)
            w["c_nu"] = -v["c_nu"]
            return w, True
        return None, False
    w = dict(v)
    w["c_e"] = -v["c_e"]
    if "c_nu" in ties:
        return w, False
    if "c_nu" not in fixed:
        w["c_nu"] = -v["c_nu"]
    return w, True


def model_name(atoms: frozenset) -> str:
    return " & ".join(sorted(atoms)) if atoms else "FREE"


def dcp_pull(dcp_deg: float, spec: tuple) -> float:
    """Two-sided Gaussian approximation matched to the published 3 sigma range; periodic in 360 deg."""
    c, lo, hi = spec
    d_up = (dcp_deg - c) % 360.0
    p_up = d_up / ((hi - c) / 3.0)
    p_lo = (d_up - 360.0) / ((c - lo) / 3.0)
    return p_up if abs(p_up) <= abs(p_lo) else p_lo


def run_dcp_pull_checks() -> dict:
    for c, lo, hi in DCP_SPECS.values():
        sp_ = (c, lo, hi)
        assert dcp_pull(c, sp_) == 0.0
        assert abs(dcp_pull(hi, sp_) - 3.0) < 1e-12 and abs(dcp_pull(lo, sp_) + 3.0) < 1e-12   # published 3 sigma edges
        for x in (10.0, 123.4, 250.0, 359.0):
            assert abs(dcp_pull(x, sp_) - dcp_pull(x + 360.0, sp_)) < 1e-9 and abs(dcp_pull(x, sp_) - dcp_pull(x - 720.0, sp_)) < 1e-9
        assert abs(dcp_pull(c + 1.0, sp_) - 3.0 / (hi - c)) < 1e-12 and abs(dcp_pull(c - 1.0, sp_) + 3.0 / (c - lo)) < 1e-12
    return {"zero_at_best_fit": True, "pm3_at_published_3sigma_edges": True, "periodic_360": True}


def tier_state(chi2: float, chi2_free: float, dk: int, p_gof: float, max_y: float, dcp_pull_fit: float | None) -> dict:
    """Three-state tier. REJECTED needs the indicative p < 0.05; NOT_REJECTED needs the worst-case p > 0.05."""
    p_ind = float(chi2_dist.sf(max(chi2 - chi2_free, 0.0), dk))
    p_wc = float(chi2_dist.sf(chi2, dk))
    hard = p_gof <= 0.05 or max_y > PERT_CAP or (dcp_pull_fit is not None and abs(dcp_pull_fit) >= 3.0)
    state = "REJECTED_BY_SEARCH" if (hard or p_ind < 0.05) else ("NOT_REJECTED" if p_wc > 0.05 else "INCONCLUSIVE")
    return {"removed_parameters": dk, "delta_chi2": round(chi2 - chi2_free, 4), "p_value_wilks_indicative": round(p_ind, 4),
            "p_value_wilks_worst_case_FREE_chi2_zero": round(p_wc, 4), "state": state}


# =============================================================================
# GATE 1 + GATE 2 — explicit Spin(10) Clifford derivation of the Yukawa Clebsch factors
# =============================================================================
def clifford_clebsch() -> dict:
    """
    Builds the 32-dim Spin(10) Clifford algebra, restricts psi^T B Gamma_[...] psi to the 16 and reads off the
    quark : lepton Clebsch factors of the SU(3)_C x U(1)_{B-L}-singlet bidoublet components of 10_H (1-form),
    120_H (3-form: (1,2,2) = three SO(4) indices; (15,2,2) = B-L two-form times one SO(4) index) and 126bar_H
    (5-form (15,2,2)), relative to 10_H. Entries are Gaussian integers; exactness is asserted.
    """
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.diag([1.0, -1.0]).astype(complex)
    one = np.eye(2, dtype=complex)

    def kron(*ms):
        o = np.eye(1, dtype=complex)
        for m in ms:
            o = np.kron(o, m)
        return o

    with np.errstate(all="ignore"):  # some BLAS builds raise spurious FP flags on complex matmul; exactness asserted
        G = []
        for k in range(5):
            G.append(kron(*([s3] * k + [s1] + [one] * (4 - k))))
            G.append(kron(*([s3] * k + [s2] + [one] * (4 - k))))
        for i in range(10):
            for j in range(10):
                assert np.array_equal(G[i] @ G[j] + G[j] @ G[i], 2.0 * (i == j) * np.eye(32))
        G11 = kron(s3, s3, s3, s3, s3)

        def Sig(i, j):
            return (-1j / 4.0) * (G[i] @ G[j] - G[j] @ G[i])

        BL = (2.0 / 3.0) * (Sig(0, 1) + Sig(2, 3) + Sig(4, 5))
        assert np.array_equal(BL, np.diag(np.diag(BL)))
        chi4 = G[6] @ G[7] @ G[8] @ G[9]
        P = np.where(np.diag(G11).real > 0)[0]
        assert len(P) == 16
        bl = np.diag(BL).real[P]
        assert sorted(np.round(np.abs(bl), 9).tolist()) == sorted([round(1 / 3, 9)] * 12 + [1.0] * 4)
        c4 = np.diag(chi4).real[P]

        found = None
        for idx in ([0, 2, 4, 6, 8], [1, 3, 5, 7, 9]):
            B = np.eye(32, dtype=complex)
            for i in idx:
                B = B @ G[i]
            inv = all(np.array_equal(Sig(i, j).T @ B + B @ Sig(i, j), np.zeros((32, 32))) for i in range(10) for j in range(i))
            M10 = (B @ G[6])[np.ix_(P, P)]
            if not inv or not np.any(M10):
                continue
            M1 = (B @ G[7] @ G[8] @ G[9])[np.ix_(P, P)]
            M15 = (B @ (G[0] @ G[1] + G[2] @ G[3] + G[4] @ G[5]) @ G[6])[np.ix_(P, P)]
            M126 = (B @ (G[0] @ G[1] @ G[2] @ G[3] + G[0] @ G[1] @ G[4] @ G[5] + G[2] @ G[3] @ G[4] @ G[5]) @ G[6])[np.ix_(P, P)]
            assert np.array_equal(M10, M10.T) and np.array_equal(M126, M126.T)
            assert np.array_equal(M1, -M1.T) and np.array_equal(M15, -M15.T)
            res = {"quark": set(), "lepton": set()}
            for a in range(16):
                for b in range(16):
                    if M10[a, b] != 0 and c4[a] > 0:
                        typ = "lepton" if abs(abs(bl[a]) - 1.0) < 1e-9 else "quark"
                        res[typ].add((complex(M1[a, b] / M10[a, b]), complex(M15[a, b] / M10[a, b]), complex(M126[a, b] / M10[a, b])))
            assert len(res["quark"]) == 1 and len(res["lepton"]) == 1, res
            found = (next(iter(res["quark"])), next(iter(res["lepton"])))
            break
    assert found is not None
    q, lep = found
    r1, r15, r126 = lep[0] / q[0], lep[1] / q[1], lep[2] / q[2]
    # Gate 1 literature benchmark: Georgi & Jarlskog, Phys. Lett. B 86 (1979) 297: m_lepton : m_quark = -3 (exact)
    assert abs(r126 - (-3.0)) < 1e-12, f"Georgi-Jarlskog benchmark failed: {r126}"
    assert abs(r1 - 1.0) < 1e-12 and abs(r15 - (-3.0)) < 1e-12, (r1, r15)
    rel_phase = q[1] / q[0]
    return {"lepton_over_quark": {"120_(1,2,2)": r1.real, "120_(15,2,2)": r15.real, "126bar_(15,2,2)": r126.real},
            "relative_phase_120_15_vs_1_on_quarks": [rel_phase.real, rel_phase.imag],
            "not_derived_here": "relative normalisation of (15,2,2) vs (1,2,2) in Yukawa norms and all colour-triplet Clebsches (inherited)"}


def run_gate2_symbolic(clebsch: dict) -> dict:
    kd1, kd15, ku1, ku15 = sp.symbols("k_d1 k_d15 k_u1 k_u15", real=True)
    c1 = sp.Integer(round(clebsch["lepton_over_quark"]["120_(1,2,2)"]))
    c15 = sp.Integer(round(clebsch["lepton_over_quark"]["120_(15,2,2)"]))
    cu, cnu = ku1 + ku15, ku1 * c1 + ku15 * c15
    c_e = sp.simplify((kd1 * c1 + kd15 * c15) / (kd1 + kd15))
    ratio = sp.simplify(cnu / cu)
    assert sp.simplify(ratio.subs(ku15, 0)) == 1 and sp.simplify(ratio.subs(ku1, 0)) == -3
    assert sp.simplify(c_e.subs(kd15, 0)) == 1 and sp.simplify(c_e.subs(kd1, 0)) == -3
    # c_u = c_nu = 0 is two independent linear conditions with the unique solution k_u1 = k_u15 = 0:
    sol = sp.solve([cu, cnu], [ku1, ku15], dict=True)
    assert sol == [{ku1: 0, ku15: 0}]
    return {"c_e": str(c_e), "c_nu_over_c_u": str(ratio), "c_u=c_nu=0_solution": "k_u1 = k_u15 = 0"}


# =============================================================================
# Benchmark point, evaluator, staged fit, exact-constraint polish, proton decay
# =============================================================================
class Benchmark:
    def __init__(self, data: dict):
        self.pt = data["pt"]
        self.m32 = data["m32"]
        self.tanb = self.pt["tanb_from_mh_125p25"]
        self.targets = data["targets"]
        self.meta = data["meta"]
        self.keys = list(self.targets.keys())
        self.r_e = data["r_e"]
        self.r_mu = data["r_mu"]

    @staticmethod
    def build(pt: dict, m32_GeV: float, kb: dict) -> dict:
        tanb = pt["tanb_from_mh_125p25"]
        targets, meta = p3f.run_true_splitsusy_targets(tanb, M_g=pt["M3_GeV"], M_sq=m32_GeV, M_U=pt["MU_GeV"])
        assert len(targets) == N_OBS
        r_e = (targets["m_e"][0] / 0.48657e-3) / (targets["m_tau"][0] / 1.7462) * kb["r_e_over_tau_MSbar_MZ"]
        r_mu = (targets["m_mu"][0] / 0.10272) / (targets["m_tau"][0] / 1.7462) * kb["r_mu_over_tau_MSbar_MZ"]
        return {"pt": pt, "m32": m32_GeV, "targets": targets, "meta": meta, "r_e": r_e, "r_mu": r_mu}

    @staticmethod
    def matrices(v: dict):
        F = np.diag([v["f1"], v["f2"], v["f3"]])
        H = np.array([[v["h11"], v["h12"], v["h13"]], [v["h12"], v["h22"], 0.0], [v["h13"], 0.0, v["h33"]]], dtype=float)
        A = np.array([[0.0, v["a12"], 0.0], [-v["a12"], 0.0, v["a23"]], [0.0, -v["a23"], 0.0]], dtype=float)
        return H, F, A

    def evaluate(self, v: dict, rot: np.ndarray | None = None):
        H, F, A = self.matrices(v)
        if rot is not None:
            H, F, A = rot @ H @ rot.T, rot @ F @ rot.T, rot @ A @ rot.T
        try:
            with np.errstate(all="ignore"):
                su, _, _ = diag_hermitian(H + v["s"] * F + 1j * v["c_u"] * A)
                if not np.isfinite(su[2]) or su[2] < 1.0e-12:
                    return None
                ev = eval_parity_hermitian(H, F, A, self.targets["m_t"][0] / float(su[2]), v["s"], v["c_e"], v["c_u"],
                                           v["c_nu"], self.targets, self.tanb, beta_II=0.0)
        except (ArithmeticError, ValueError, np.linalg.LinAlgError):
            return None
        if ev is None or not math.isfinite(ev["chi2"]):
            return None
        return ev

    @staticmethod
    def dcp_deg(ev: dict) -> float:
        return math.degrees(float(ev["preds"]["delta_CP_lepton_rad"])) % 360.0  # unrounded

    def koide_devs(self, ev: dict) -> tuple:
        o = ev["obs"]
        return (o["m_e"] / o["m_tau"] / self.r_e - 1.0, o["m_mu"] / o["m_tau"] / self.r_mu - 1.0)

    def pack(self, v: dict, dcp_spec: tuple | None):
        """Validated result record of a point (None-like string on failure), with its nominal Super-K status."""
        ev = self.evaluate(v)
        if ev is None:
            return "evaluate_none"
        if self.koide_err(ev) > 1.0e-8:
            return "koide_not_met"
        if ev["yukawa_perturbativity"]["max_Y_all"] > PERT_CAP:
            return "nonperturbative"
        try:
            pd = self.proton_decay(ev["params"])
            sk, tk = bool(pd["passes_SuperK_all_channels"]), float(pd["tau_K_over_SK_limit"])
        except (Warning, ArithmeticError, ValueError, np.linalg.LinAlgError):
            sk, tk = False, 0.0
        return {"tot": self.total(ev, dcp_spec), "chi2_18": float(ev["chi2"]), "v": v, "dcp": self.dcp_deg(ev), "sk": sk, "tk": tk}

    def sk_margins(self, v: dict) -> np.ndarray:
        """log10(tau / Super-K limit) for the three gated channels (nominal degenerate-triplet routine)."""
        ev = self.evaluate(v)
        if ev is None:
            return np.full(3, -50.0)
        try:
            pd = self.proton_decay(ev["params"])
        except (Warning, ArithmeticError, ValueError, np.linalg.LinAlgError):
            return np.full(3, -50.0)
        vals = (pd["tau_K_nu_yr"] / pk.SK_TAU_K_MIN_YR, pd["tau_pi_nu_yr"] / pk.SK_TAU_PI_MIN_YR, pd["tau_e_pi0_yr"] / pk.SK_TAU_EPI0_MIN_YR)
        return np.array([math.log10(x) if (math.isfinite(x) and x > 0.0) else -50.0 for x in vals])

    def koide_err(self, ev: dict) -> float:
        return max(abs(x) for x in self.koide_devs(ev))

    def total(self, ev: dict, dcp_spec: tuple | None) -> float:
        return float(ev["chi2"] + (dcp_pull(self.dcp_deg(ev), dcp_spec) ** 2 if dcp_spec else 0.0))

    @staticmethod
    def _free_and_full(fixed: dict, ties: dict):
        free = [n for n in NAMES if n not in fixed and n not in ties]

        def full(x) -> dict:
            v = {n: float(x[i]) for i, n in enumerate(free)}
            v.update(fixed)
            for n, (src, k) in ties.items():
                v[n] = k * v[src]
            return v

        return free, full

    def staged_fit(self, seed: dict, fixed: dict, ties: dict, dcp_spec: tuple | None, cut: float | None = None, hinge: bool = False):
        """Returns a result dict, or a string naming the failure reason.

        Speed (heuristic, search only): the early penalty stages use loose tolerances (only the last stage is tight),
        and a fit whose chi^2 after the first stage exceeds `cut` (set by the caller far above the model's current
        best and best Super-K-safe chi^2) is abandoned as 'screened_out'. Reported optima never rely on this: they
        are re-polished with exact constraints.

        hinge=True adds one-sided residuals (w/100) * min(0, log10(tau/limit) - 1e-4) for the three nominal Super-K
        channels, so the penalty fit itself is pushed into the Super-K-safe region (used for the gated minima)."""
        free, full = self._free_and_full(fixed, ties)
        n_res = N_OBS + 2 + (1 if dcp_spec else 0) + (3 if hinge else 0)
        x = np.array([seed[n] for n in free], dtype=float)
        status = 0
        for i_stage, w in enumerate(PENALTY_STAGES):
            last = i_stage == len(PENALTY_STAGES) - 1
            tol = 1.0e-12 if last else 1.0e-8

            def resid(xv: np.ndarray, w=w) -> np.ndarray:
                ev = self.evaluate(full(xv))
                if ev is None:
                    return np.full(n_res, 1.0e3)
                r = [ev["pulls"][k] for k in self.keys]
                d = self.koide_devs(ev)
                r.append(d[0] * w)
                r.append(d[1] * w)
                if dcp_spec:
                    r.append(dcp_pull(self.dcp_deg(ev), dcp_spec))
                if hinge:
                    r.extend((w / 100.0) * min(0.0, float(m_) - 1.0e-4) for m_ in self.sk_margins(full(xv)))
                return np.array(r, dtype=float)

            try:
                with np.errstate(all="ignore"):
                    res = least_squares(resid, x, method="trf", x_scale="jac", ftol=tol, xtol=tol, gtol=tol, max_nfev=300 if last else (80 if i_stage == 0 and cut is not None else 200))
            except (Warning, ArithmeticError, ValueError, np.linalg.LinAlgError) as exc:
                return "exception:" + type(exc).__name__
            x, status = res.x, res.status
            if i_stage == 0 and cut is not None:
                rr = res.fun
                if float(np.sum(rr[:N_OBS] ** 2) + (rr[N_OBS + 2] ** 2 if dcp_spec else 0.0)) > cut:
                    return "screened_out"
        if status <= 0:
            return "max_nfev"
        return self.pack(full(x), dcp_spec)

    def polish(self, r: dict, fixed: dict, ties: dict, dcp_spec: tuple | None, gate: bool) -> tuple:
        """
        SLSQP with the two Koide constraints imposed exactly and, if gate, the three nominal Super-K limits as
        inequality constraints (so a gated minimum on the Super-K boundary is reached, also from an unsafe start).
        Returns (best valid result or None, info).
        """
        free, full = self._free_and_full(fixed, ties)
        x0 = np.array([r["v"][n] for n in free], dtype=float)
        scale = np.where(np.abs(x0) > 0.0, np.abs(x0), 1.0e-3)

        def fun(u):
            ev = self.evaluate(full(u * scale))
            return 1.0e6 if ev is None else self.total(ev, dcp_spec)

        def con(u):
            ev = self.evaluate(full(u * scale))
            return np.array([1.0, 1.0]) if ev is None else 1.0e3 * np.array(self.koide_devs(ev))

        cons = [{"type": "eq", "fun": con}]
        if gate:
            cons.append({"type": "ineq", "fun": lambda u: self.sk_margins(full(u * scale)) - SK_MARGIN_MIN})

        def once(u_start):
            try:
                with np.errstate(all="ignore"):
                    res = minimize(fun, u_start, method="SLSQP", constraints=cons, options={"ftol": 1.0e-13, "maxiter": 400})
            except (Warning, ArithmeticError, ValueError, np.linalg.LinAlgError):
                return None
            cand = self.pack(full(res.x * scale), dcp_spec)
            if isinstance(cand, dict) and gate and not cand["sk"]:
                # SLSQP satisfies inequality constraints only to its own tolerance: accept an end point within 1e-9 dex of
                # the limit by stepping it back along the last displacement until the strict gate passes
                for lam in (1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3):
                    alt = self.pack(full((res.x + lam * (u_start - res.x)) * scale), dcp_spec)
                    if isinstance(alt, dict) and alt["sk"]:
                        cand = alt
                        break
            if not isinstance(cand, dict) or (gate and not cand["sk"]):
                return None
            return cand, res.x

        best = r if (not gate or r["sk"]) else None
        gains = []
        u = x0 / scale
        for _ in range(4):
            o = once(u)
            if o is None:
                break
            cand, u_new = o
            gains.append(float("inf") if best is None else best["tot"] - cand["tot"])
            if best is None or cand["tot"] < best["tot"]:
                best, u = cand, u_new
            if gains[-1] < 1.0e-3:
                break
        return best, {"start_chi2": round(r["tot"], 4), "start_was_sk_safe": bool(r["sk"]),
                      "polish_gains": [None if not math.isfinite(g) else round(g, 6) for g in gains],
                      "last_gain_below_1e-3": bool(gains and gains[-1] < 1.0e-3)}

    # ---- proton decay --------------------------------------------------------
    def proton_decay(self, params: dict) -> dict:
        pt = self.pt
        with np.errstate(all="ignore"):
            pd5 = pk.evaluate_full_3triplet_d5_pdecay(params, self.tanb, self.m32, pt["M2_GeV"], pt["mu_GeV"], pt["MU_GeV"], self.meta)
            _, _, _, _, _, _, _, _, Mu, Md, Me, Mnu = p3c.build_ph16_matrices(params)
            pd6 = p3c.compute_d6_gauge_proton_decay(Mu, Md, Me, Mnu, pt["MU_GeV"], pt["MU_GeV"], 1.0 / pt["alpha_U_inv_DR"], 2.00, 2.10)
        out = {"tau_K_nu_yr": float(pd5["tau_K_total_yr"]), "tau_pi_nu_yr": float(pd5["tau_pi_total_yr"]),
               "tau_e_pi0_yr": float(pd6["taus_yr"]["e+_pi0"])}
        out["tau_K_over_SK_limit"] = round(out["tau_K_nu_yr"] / pk.SK_TAU_K_MIN_YR, 3)
        out["passes_SuperK_all_channels"] = bool(
            out["tau_K_nu_yr"] >= pk.SK_TAU_K_MIN_YR and out["tau_pi_nu_yr"] >= pk.SK_TAU_PI_MIN_YR
            and out["tau_e_pi0_yr"] >= pk.SK_TAU_EPI0_MIN_YR)
        out["assumption"] = "degenerate-triplet assumption (parent routine)"
        return out

    def d5_weighted(self, params: dict, w10: float, w126: float, w120: float) -> dict:
        """
        Copy of pk.evaluate_full_3triplet_d5_pdecay with the three triplet contributions to the C5 coefficients
        multiplied by (w10, w126, w120). (1, 1, 1) is the parent routine (asserted in Gate 1).
        """
        pt = self.pt
        H_t, F_t, A_t, r_t, s_t, ce_t, cu_t, cnu_t, Mu_t, Md_t, Me_t, _ = p3c.build_ph16_matrices(params)
        tanb = self.tanb
        sb, cb = tanb / math.sqrt(1.0 + tanb ** 2), 1.0 / math.sqrt(1.0 + tanb ** 2)
        vu, vd = pk.V_HIGGS_NORM * sb, pk.V_HIGGS_NORM * cb
        hmax, fmax, amax = float(np.max(np.abs(H_t))), float(np.max(np.abs(F_t))), float(np.max(np.abs(A_t)))
        fac_d120 = math.sqrt(((3.0 + ce_t) ** 2) + 3.0 * ((1.0 - ce_t) ** 2)) / 4.0
        fac_u120 = math.sqrt(((3.0 * cu_t + cnu_t) ** 2) + 3.0 * ((cu_t - cnu_t) ** 2)) / 4.0
        md_arr = np.array([hmax, fmax, amax * fac_d120])
        mu_arr = np.array([abs(r_t) * hmax, abs(r_t * s_t) * fmax, abs(r_t) * amax * fac_u120])
        with np.errstate(all="ignore"):
            y_base = np.maximum(md_arr / vd, mu_arr / vu)
            y_safe = np.where(y_base > 0.0, y_base, 1.0)
            scale = math.sqrt(max(1.0, float(np.sum((mu_arr / (vu * y_safe)) ** 2)) / 0.995, float(np.sum((md_arr / (vd * y_safe)) ** 2)) / 0.995))
            Vd_opt = md_arr / (vd * y_safe * scale)
            Y10_t = H_t.astype(complex) / (vd * Vd_opt[0])
            Y126_t = F_t.astype(complex) / (vd * Vd_opt[1])
            Y120_t = (1j * A_t) * (fac_d120 / (vd * Vd_opt[2])) if Vd_opt[2] > 1.0e-15 else np.zeros((3, 3), complex)

            def lr(M):
                evals, U = np.linalg.eigh(M)
                order = np.argsort(np.abs(evals))
                evals, U = evals[order], U[:, order]
                return U.copy(), U * np.where(evals >= 0.0, 1.0, -1.0)[None, :]

            UuL, UuR = lr(Mu_t)
            UdL, UdR = lr(Md_t)
            UeL, UeR = lr(Me_t)
            Vckm = mm_rect(UuL.conj().T, UdL)

            def bm(Yg):
                return {"QQ": mm_rect(UuL.conj().T, mm_rect(Yg, UuL.conj())), "QL": mm_rect(UuL.conj().T, mm_rect(Yg, UeL.conj())),
                        "ue": mm_rect(UuR.T, mm_rect(Yg, UeR)), "ud": mm_rect(UuR.T, mm_rect(Yg, UdR))}

            M10, M126, M120 = bm(Y10_t), bm(Y126_t), bm(Y120_t)
            s3, s2 = math.sqrt(3.0), math.sqrt(2.0)
            MU = pt["MU_GeV"]

            def make_C5(Y, cL, cR):
                C5L = np.einsum("ab,cl->abcl", cL * Y["QQ"], cL * Y["QL"]) / MU
                for a in range(3):
                    C5L[a, a, a, :] = 0.0
                C5R = np.einsum("ab,cl->abcl", cR * Y["ue"], cR * Y["ud"]) / MU
                return C5L, C5R

            L10, R10 = make_C5(M10, 1.0, 1.0)
            L126, R126 = make_C5(M126, s3, s3)
            _, R120 = make_C5(M120, 0.0, s2)
            C5L = w10 * L10 + w126 * L126
            C5R = w10 * R10 + w126 * R126 + w120 * R120
            ylep = [0.48657e-3 / vd, 0.10272 / vd, 1.7462 / vd]
            return compute_full_d5_proton_decay(C5L, C5R, Vckm, self.meta["yt_Msq"], ylep, self.m32, pt["M2_GeV"], pt["mu_GeV"],
                                                alpha_2=self.meta["alpha2_Msq"])

    def triplet_robustness(self, params: dict) -> dict:
        lim = pk.SK_TAU_K_MIN_YR
        out = {"tau_K_over_SK_10_only": round(float(self.d5_weighted(params, 1.0, 0.0, 0.0)["tau_K_total_yr"]) / lim, 3),
               "tau_K_over_SK_126_only": round(float(self.d5_weighted(params, 0.0, 1.0, 0.0)["tau_K_total_yr"]) / lim, 3)}
        scan, ok = {}, True
        for sign in (1.0, -1.0):
            for x in TRIPLET_WEIGHT_SCAN:
                pd = self.d5_weighted(params, 1.0, sign * x, 1.0)
                ratio = float(pd["tau_K_total_yr"]) / lim
                scan[f"x={'+' if sign > 0 else '-'}{x}"] = round(ratio, 3)
                ok = ok and ratio >= 1.0 and float(pd["tau_pi_total_yr"]) >= pk.SK_TAU_PI_MIN_YR
        out["tau_K_over_SK_vs_126_to_10_weight_x"] = scan
        out["min_tau_K_over_SK_in_scan"] = min(scan.values())
        out["fraction_of_scanned_weights_sk_safe_K_channel"] = round(sum(1 for z in scan.values() if z >= 1.0) / len(scan), 3)
        out["note"] = ("the minimum is the value at an edge of the scanned range, not a lower bound; the nominal x = +1 "
                       "value can sit on a cancellation between the 10_H and 126bar_H triplet amplitudes")
        out["sk_safe_for_all_scanned_triplet_weights"] = bool(ok)
        return out


def davidson_ibarra_eps_max(M1_GeV: float, m3_eV: float, m1_eV: float) -> float:
    """|eps_1| <= 3 M_1 (m_3 - m_1) / (16 pi v^2), v = 174.10 GeV (SM normalisation; Davidson & Ibarra, PLB 535 (2002) 25).
    In the MSSM the bound is larger by about 2 / sin^2(beta); immaterial for the orders-of-magnitude statement made here."""
    return 3.0 * M1_GeV * (m3_eV - m1_eV) * 1.0e-9 / (16.0 * math.pi * 174.10 ** 2)


def run_c19_formula_checks() -> dict:
    # Gate 1: Davidson-Ibarra normalisation, eps_max ~ 1e-6 (M_1 / 1e10 GeV)(m_3 / 0.05 eV)
    eps = davidson_ibarra_eps_max(1.0e10, 0.05, 0.0)
    assert abs(eps / 1.0e-6 - 1.0) < 0.02, eps
    # sigma_2(M_D)^2 / m_2 (the parent's "Takagi ceiling") is NOT an upper bound on M_1; sigma_2 sigma_3 / m_2 is.
    MD = np.diag([10.0, 3.0, 1.0])
    MRinv = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0e-3]])
    M1 = float(np.min(np.abs(np.linalg.eigvalsh(np.linalg.inv(MRinv)))))
    m = np.sort(np.linalg.svd(MD @ MRinv @ MD.T, compute_uv=False))
    sig = np.sort(np.linalg.svd(MD, compute_uv=False))
    assert M1 > sig[1] ** 2 / m[1] * 1.5            # counterexample: M_1 = 1 > 0.3
    assert M1 <= sig[1] * sig[2] / m[1] * (1.0 + 1e-12)   # Weyl-type product bound holds
    rng = np.random.default_rng(7)
    for _ in range(200):                            # random check of the product bound M_1 <= sigma_2 sigma_3 / m_2
        MDr = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        Sr = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        MRi = Sr + Sr.T
        M1r = 1.0 / float(np.max(np.linalg.svd(MRi, compute_uv=False)))
        mr = np.sort(np.linalg.svd(MDr @ MRi @ MDr.T, compute_uv=False))
        sr = np.sort(np.linalg.svd(MDr, compute_uv=False))
        assert M1r <= sr[1] * sr[2] / mr[1] * (1.0 + 1e-9)
    return {"davidson_ibarra_eps_max_at_1e10GeV_0p05eV": eps, "sigma2_squared_over_m2_is_not_a_bound_counterexample": True,
            "product_bound_sigma2_sigma3_over_m2_holds_on_200_random_seesaws": True}


def c19_quantities(params: dict, preds: dict) -> dict:
    """Heavy-neutrino spectrum, Davidson-Ibarra asymmetry bound and the product ceiling on M_1 at a given point."""
    H, F, A, r, s, _, _, cnu, _, _, _, _ = p3c.build_ph16_matrices(params)
    MD = r * (H - 3.0 * s * F + 1j * cnu * A)
    sig = np.sort(np.linalg.svd(MD, compute_uv=False))
    MR = sorted(abs(float(x)) for x in preds["M_R_GeV"])
    mnu = sorted(abs(float(x)) for x in preds["m_nu_eV"])
    m2 = mnu[1] * 1.0e-9                          # the point's own m_2 (GeV), so the product ceiling is rigorous at this point
    sig2sq, weyl = float(sig[1] ** 2 / m2), float(sig[1] * sig[2] / m2)
    f = np.diag(F).astype(float)
    D = np.diag([1.0 if x > 0 else 1j for x in f])  # N -> i N for negative Majorana eigenvalues
    with np.errstate(all="ignore"):
        Y = MD @ D
        h = Y.conj().T @ Y
    im = max(abs((h[i, j] ** 2).imag) / max(abs(h[i, i] * h[j, j]), 1e-300) for i in range(3) for j in range(3) if i != j)
    assert MR[0] <= weyl * (1.0 + 1e-6), (MR[0], weyl)
    eps = davidson_ibarra_eps_max(MR[0], mnu[2], mnu[0])
    return {"M_R_GeV_sorted": MR, "M1_GeV": MR[0], "M1_over_route_I_scale": MR[0] / ROUTE_I_M1_GEV,
            "davidson_ibarra_eps1_max_SM_norm": eps,
            "M1_above_1e9_GeV_davidson_ibarra_threshold_for_thermal_N1": bool(MR[0] >= 1.0e9),
            "sigma_MD_GeV": [float(x) for x in sig],
            "product_ceiling_sigma2_sigma3_over_m2_GeV": weyl,
            "route_I_scale_over_product_ceiling": round(ROUTE_I_M1_GEV / weyl, 3),
            "parent_quantity_sigma2_squared_over_m2_GeV_NOT_A_BOUND": sig2sq,
            "max_rel_Im_hij_squared_unflavoured": float(im),
            "unflavoured_CP_asymmetry_vanishes": bool(im < 1.0e-12),
            "status_of_C19_at_this_point": ("OPEN (flavoured asymmetries, washout and eta_B not recomputed)" if MR[0] >= 1.0e9 else
                                            "OPEN / AT RISK: M_1 is below the Davidson-Ibarra threshold ~1e9 GeV, so thermal N_1 "
                                            "leptogenesis at the Route-I scale is not realised at this point; N_2-dominated or "
                                            "resonant routes are not studied here")}


# ---- parallel workers ------------------------------------------------------
_BENCH: dict = {}


def _stage18_source_hash() -> str:
    """Hash of everything the 18-observable stage depends on: this file up to the checkpoint block, every imported
    verify_* parent module, the parent input JSON, and the numpy / scipy versions."""
    import scipy
    h = hashlib.sha256()
    with open(__file__, encoding="utf-8") as fh:
        src = fh.read()
    h.update(src[:src.rindex("# Optional developer checkpoint")].encode("utf-8"))
    files = sorted({str(m.__file__) for n, m in sys.modules.items()
                    if n.startswith("verify_") and getattr(m, "__file__", None) and Path(m.__file__).resolve() != Path(__file__).resolve()})
    files.append(str(P30_DATA / "parameter_reduction_pgm_koide_audit.json"))
    for fp in files:
        with open(fp, "rb") as fh:
            h.update(fh.read())
    h.update((np.__version__ + "|" + scipy.__version__).encode("utf-8"))
    return h.hexdigest()


STAGE18_SOURCE_SHA256 = _stage18_source_hash()


def _init_worker(bench_data: dict) -> None:
    for name, d in bench_data.items():
        _BENCH[name] = Benchmark(d)


def _fit_task(task: tuple):
    bname, seed, fixed, ties, dcp_spec, cut, hinge = task
    return _BENCH[bname].staged_fit(seed, fixed, ties, dcp_spec, cut, hinge)


def _refit_polish_task(task: tuple):
    """A foreign point (sub-model optimum, mirror, ...) entered into a model: penalty re-fit, then exact polish of both
    the point itself and the re-fit; the better valid result is returned (or None)."""
    bname, v, fixed, ties, dcp_spec, gate = task
    bm = _BENCH[bname]
    best = None
    for r in (bm.pack(v, dcp_spec), bm.staged_fit(v, fixed, ties, dcp_spec, None, gate)):
        if not isinstance(r, dict):
            continue
        x, _ = bm.polish(r, fixed, ties, dcp_spec, gate)
        if x is not None and (best is None or x["tot"] < best["tot"]):
            best = x
    return best


def _polish_task(task: tuple):
    bname, r, fixed, ties, dcp_spec, gate = task
    return _BENCH[bname].polish(r, fixed, ties, dcp_spec, gate)


def merge_pool(pool: list, new: list) -> list:
    """Best POOL_CAP points plus the best POOL_CAP Super-K-safe points (so safe basins are never evicted)."""
    allp = sorted(pool + new, key=lambda z: z["tot"])
    keep = allp[:POOL_CAP]
    ids = {id(r) for r in keep}
    safe = [r for r in allp if r["sk"]][:POOL_CAP]
    return sorted(keep + [r for r in safe if id(r) not in ids], key=lambda z: z["tot"])


def best_safe(pool: list):
    return next((r for r in pool if r["sk"]), None)


def distinct(pool: list, n: int) -> list:
    out, last = [], None
    for r in pool:
        if last is not None and abs(r["tot"] - last) < 1.0e-3:
            continue
        last = r["tot"]
        out.append(r)
        if len(out) >= n:
            break
    return out


class Searcher:
    """Archive-based multi-start search. Every converged point of every model is a seed for every other model."""

    def __init__(self, executor: ProcessPoolExecutor, typical: dict, rng_seed: int = 20261130):
        self.ex = executor
        self.rng = np.random.default_rng(rng_seed)
        self.typical = typical
        self.n_fit = 0
        self.n_ok = 0
        self.fail = Counter()
        self.t_fit = 0.0
        self.t_polish = 0.0
        self.polished: set = set()
        self.rescued: set = set()

    def run(self, bname: str, seeds: list, fixed: dict, ties: dict, dcp_spec: tuple | None, cut: float | None = None,
            hinge: bool = False) -> list:
        tasks = [(bname, s, fixed, ties, dcp_spec, cut, hinge) for s in seeds]
        out = []
        t0 = time.time()
        for r in self.ex.map(_fit_task, tasks, chunksize=4):
            if isinstance(r, dict):
                out.append(r)
            else:
                self.fail[r] += 1
        self.n_fit += len(tasks)
        self.n_ok += len(out)
        self.t_fit += time.time() - t0
        return out

    @staticmethod
    def basin_key(r: dict) -> tuple:
        v = r["v"]
        return (int(r["dcp"] % 360.0 // 45.0), v["s"] > 0.0, v["c_u"] > 0.0, v["c_e"] > 0.0, abs(v["c_u"]) > 0.05, abs(v["h13"]) > 2.0e-3)

    @classmethod
    def representatives(cls, pool: list, keep: int) -> list:
        seen, reps = set(), []
        for r in sorted(pool, key=lambda z: z["tot"]):
            k = cls.basin_key(r)
            if k not in seen:
                seen.add(k)
                reps.append(r)
            if len(reps) >= keep:
                break
        return reps

    def _unzero(self, s: dict) -> dict:
        for n in NAMES:
            if s[n] == 0.0:  # a zero inherited from a restricted model must not stay frozen in a larger model
                s[n] = self.typical[n] * 0.3 * float(self.rng.normal())
        return s

    def perturb(self, v: dict, j: int) -> dict:
        sig = (0.02, 0.06, 0.15, 0.35)[j % 4]
        s = {n: v[n] * math.exp(self.rng.normal(0.0, sig)) for n in NAMES}
        if j % 6 == 5:
            s["a12"], s["a23"] = -s["a12"], -s["a23"]
        if j % 4 == 3:
            s = self._unzero(s)
        return s

    def wide(self, v: dict) -> dict:
        s = self._unzero({n: v[n] * math.exp(self.rng.normal(0.0, 0.7)) for n in NAMES})
        for n in ("c_e", "c_u", "c_nu", "s", "h12", "h13", "f1", "f2", "a12", "a23"):
            if self.rng.random() < 0.35:
                s[n] = -s[n]
        return s

    def far(self, v: dict) -> dict:
        """Wide restart in the large-|s| region (basins found by the 6th referee at |s| ~ 40-60, |c_u| ~ 25, |c_nu| ~ 80)."""
        s = self.wide(v)

        def sgn() -> float:
            return 1.0 if self.rng.random() < 0.5 else -1.0
        s["s"] = sgn() * 10.0 ** self.rng.uniform(0.5, 2.3)
        s["c_u"] = sgn() * 10.0 ** self.rng.uniform(-1.0, 2.3)
        s["c_nu"] = sgn() * 10.0 ** self.rng.uniform(-1.0, 2.3)
        if self.rng.random() < 0.5:
            s["c_e"] = sgn() * 10.0 ** self.rng.uniform(-0.5, 1.2)
        return s

    def global_search(self, bname: str, models: dict, dcp_spec: tuple | None, pools: dict, seed0: list,
                      rounds: int, per_rep: int, n_wide: int, extra_archive: list | None = None) -> dict:
        if QUICK:
            rounds, per_rep, n_wide = QUICK_SETTINGS
        """Super-K-aware: seeds are drawn from the best points AND from the best Super-K-safe points of every pool."""
        history, quiet = [], 0
        mquiet = {name: 0 for name in models}     # per-model rounds without improvement
        for rd in range(rounds):
            improved = False
            olds: dict = {}
            union = [r for p in pools.values() for r in p] + list(extra_archive or [])
            arch = self.representatives(union, 10) + self.representatives([r for r in union if r["sk"]], 6)
            arch_v = [r["v"] for r in arch] if arch else list(seed0)
            for name, (fx, ti) in models.items():
                # a model that has been quiet for two rounds keeps receiving the archive of all other models
                # (projection seeds) but only a quarter of its own perturbation / wide seeds, until it improves again
                calm = mquiet[name] >= 2
                seeds = []
                for r in self.representatives(pools[name], 4) + self.representatives([q for q in pools[name] if q["sk"]], 4):
                    seeds += [self.perturb(r["v"], j) for j in range(max(1, per_rep // 4) if calm else per_rep)]
                for v in arch_v + (list(seed0) if rd == 0 else []):
                    seeds += project_seeds(v, fx, ti, 5)
                for _ in range(max(1, n_wide // 4) if calm else n_wide):
                    seeds.append(self.wide(arch_v[int(self.rng.integers(len(arch_v)))]))
                old = pools[name][0]["tot"] if pools[name] else float("inf")
                bs = best_safe(pools[name])
                old_s = bs["tot"] if bs else float("inf")
                cut = (4.0 * max(old, old_s) + 10.0) if bs else None      # screening only once a Super-K-safe point exists
                pools[name] = merge_pool(pools[name], self.run(bname, seeds, fx, ti, dcp_spec, cut))
                # large-|s| restarts start far from every known basin, so they are NOT screened after the first stage
                n_far = max(1, (3 * (max(1, n_wide // 4) if calm else n_wide)) // 10)
                far = [self.far(arch_v[int(self.rng.integers(len(arch_v)))]) for _ in range(n_far)]
                pools[name] = merge_pool(pools[name], self.run(bname, far, fx, ti, dcp_spec, None))
                olds[name] = (old, old_s)
            # the penalty fits are only approximately converged: polish the pool leaders so the ranking is reliable
            lead = []
            for name, (fx, ti) in models.items():
                lead += [(name, r, fx, ti, False) for r in self.representatives(pools[name], 3)]
                lead += [(name, r, fx, ti, True) for r in self.representatives([q for q in pools[name] if q["sk"]], 3)]
            # a point is polished once per (data set, model, gate); polished points are themselves marked
            def pkey(name, r, g):
                return (bname, dcp_spec, name, g, tuple(sorted(r["v"].items())))
            lead = [t for t in lead if pkey(t[0], t[1], t[4]) not in self.polished]
            t0 = time.time()
            pol = list(self.ex.map(_polish_task, [(bname, r, fx, ti, dcp_spec, g) for _, r, fx, ti, g in lead], chunksize=1))
            self.t_polish += time.time() - t0
            for (name, r, _, _, g), (x, _) in zip(lead, pol):
                self.polished.add(pkey(name, r, g))
                if x is not None:
                    self.polished.add(pkey(name, x, g))
                if x is not None and x is not r and x["tot"] < r["tot"]:
                    pools[name] = merge_pool(pools[name], [x])
            for name in models:
                old, old_s = olds[name]
                bs = best_safe(pools[name])
                if pools[name] and (pools[name][0]["tot"] < old - 1.0e-3 or (bs is not None and bs["tot"] < old_s - 1.0e-3)):
                    improved = True
                    mquiet[name] = 0
                else:
                    mquiet[name] += 1
            history.append({name: [round(p[0]["tot"], 4) if p else None, round(best_safe(p)["tot"], 4) if best_safe(p) else None]
                            for name, p in pools.items() if name in models})
            quiet = 0 if improved else quiet + 1
            if quiet >= 2 and rd >= 3:
                break
        return {"rounds_run": len(history), "rounds_cap": rounds, "stopped_after_two_rounds_without_improvement": quiet >= 2,
                "note": "entries are [best any, best Super-K-safe] before the exact-constraint polish; "
                        "two quiet rounds are not a proof of convergence", "best_by_round": history}


def project_seeds(v: dict, fixed: dict, ties: dict, steps: int) -> list:
    """
    A point of another model as a seed. The fit sets every fixed / tied quantity to its target itself, so interpolating
    those quantities in the seed changes nothing (revisions <= 7 listed such 'continuation' seeds; they were identical
    fits, 6th audit). No homotopy is performed; `steps` is kept for call compatibility.
    """
    return [dict(v)]


def describe(bmk: Benchmark, best: dict, pd: dict, n_par: int, n_obs: int, dcp_spec: tuple | None) -> dict:
    v = best["v"]
    ev = bmk.evaluate(v)
    dof = n_obs - n_par
    out = {
        "chi2": round(best["tot"], 4), "chi2_18_part": round(best["chi2_18"], 4), "n_params": n_par, "n_obs": n_obs, "dof": dof,
        "p_gof_nominal_dof": round(float(chi2_dist.sf(best["tot"], dof)), 4),
        "p_gof_conservative_dof_minus_2": round(float(chi2_dist.sf(best["tot"], max(dof - 2, 1))), 4),
        "max_abs_pull_18": round(ev["max_abs_pull"], 3),
        "worst_pull_observable": max(ev["pulls"], key=lambda k: abs(ev["pulls"][k])),
        "r": round(float(ev["params"]["r"]), 3), "max_yukawa": ev["yukawa_perturbativity"]["max_Y_all"],
        "delta_CP_lepton_deg": round(best["dcp"], 2),
        "delta_CP_pulls_sigma": {k: round(dcp_pull(best["dcp"], sp_), 2) for k, sp_ in DCP_SPECS.items()},
        "sum_m_nu_eV": ev["preds"]["sum_m_nu_eV"], "m_nu_eV": ev["preds"]["m_nu_eV"], "m_beta_beta_meV": ev["preds"]["m_beta_beta_meV"],
        "sin2_th23_lepton": ev["preds"]["sin2_th23_lepton"], "M_R_GeV": ev["preds"]["M_R_GeV"],
        "proton_decay_nominal": pd,
        "proton_decay_triplet_robustness": bmk.triplet_robustness(ev["params"]),
        "c19": c19_quantities(ev["params"], ev["preds"]),
        "v": {k: float(x) for k, x in v.items()},
    }
    if dcp_spec:
        out["delta_CP_pull_in_fit"] = round(dcp_pull(best["dcp"], dcp_spec), 3)
    return out


# =============================================================================
# MAIN AUDIT
# =============================================================================
def run_audit(n_workers: int) -> dict:
    out: dict = {}
    kb = pk.koide_brannen_pole_and_msbar_ratios()
    with open(P30_DATA / "parameter_reduction_pgm_koide_audit.json", encoding="utf-8") as fh:
        parent = json.load(fh)["pillar1_and_pillar2_pgm_koide_closure"]
    pub = parent["flavor_SUSY_PH14_Koide_at_420TeV"]
    F, H, A = pub["params"]["F_diag"], pub["params"]["H"], pub["params"]["A_12_13_23"]
    v_pub = dict(f1=F[0], f2=F[1], f3=F[2], h11=H[0][0], h22=H[1][1], h33=H[2][2], h12=H[0][1], h13=H[0][2],
                 a12=A[0], a23=A[2], s=pub["params"]["s"], c_e=pub["params"]["c_e"], c_u=pub["params"]["c_u"], c_nu=pub["params"]["c_nu"])
    typical = {n: abs(v_pub[n]) for n in NAMES}

    pt420 = pk.solve_self_consistent_pgm_point(420.0e3, d_Hu=-0.010, sign_mu=+1.0)
    pt400 = pk.solve_self_consistent_pgm_point(400.0e3, d_Hu=0.0, sign_mu=+1.0)
    assert pt420 is not None and pt400 is not None
    bench_data = {"NUHM1_420TeV": Benchmark.build(pt420, 420.0e3, kb), "MinK_400TeV": Benchmark.build(pt400, 400.0e3, kb)}
    B = {k: Benchmark(d) for k, d in bench_data.items()}
    b400, b420 = B["MinK_400TeV"], B["NUHM1_420TeV"]

    # ---- Gate 1 (reproduction of published numbers in this code path) ----
    ev_pub = b420.evaluate(v_pub)
    assert ev_pub is not None and abs(ev_pub["chi2"] - pub["chi2"]) < 1.0e-6 * max(1.0, pub["chi2"]), (ev_pub["chi2"], pub["chi2"])
    assert b420.koide_err(ev_pub) < 1.0e-9
    pd_parent = pk.evaluate_full_3triplet_d5_pdecay(ev_pub["params"], b420.tanb, b420.m32, pt420["M2_GeV"], pt420["mu_GeV"], pt420["MU_GeV"], b420.meta)
    pd_copy = b420.d5_weighted(ev_pub["params"], 1.0, 1.0, 1.0)
    for kk in ("tau_K_total_yr", "tau_K_LLLL_yr", "tau_K_RRRR_yr", "tau_pi_total_yr"):
        assert abs(pd_copy[kk] - pd_parent[kk]) <= 1.0e-9 * abs(pd_parent[kk]), kk
    tau_pub = parent["pgm_nuhm1_benchmark_420TeV"]["tau_d5_K_nu_yr"]
    assert abs(pd_parent["tau_K_total_yr"] - tau_pub) < 1.0e-6 * tau_pub
    out["gate1_published_point_reproduction"] = {"chi2_published": pub["chi2"], "chi2_this_evaluator": ev_pub["chi2"],
                                                 "tau_K_published_yr": tau_pub, "tau_K_this_code_yr": float(pd_copy["tau_K_total_yr"])}

    # ---- Gate 3 (structural identities of the model, independent of any fit) ----
    v_t = dict(v_pub)
    v_t["c_u"], v_t["c_nu"] = 0.0, 0.0
    ev_t = b400.evaluate(v_t)
    _, _, _, _, _, _, cu_t, cnu_t, Mu_t, _, _, _ = p3c.build_ph16_matrices(ev_t["params"])
    assert np.max(np.abs(np.imag(Mu_t))) == 0.0 and cu_t == 0.0 and cnu_t == 0.0   # M_u real; M_nuD = r(H - 3sF) real
    assert abs(ev_t["preds"]["J_CP_lepton"]) > 1.0e-6 and abs(math.sin(ev_t["obs"]["q_delta"])) > 1.0e-3  # CP from M_d, M_e
    v_t2 = dict(v_t)
    v_t2["c_e"] = 0.0   # M_e real: lepton CP violation must vanish, quark CP violation must stay
    ev_t2 = b400.evaluate(v_t2)
    assert abs(ev_t2["preds"]["J_CP_lepton"]) < 1.0e-12 and abs(math.sin(ev_t2["obs"]["q_delta"])) > 1.0e-3
    v_t3 = dict(v_t)
    v_t3["a12"], v_t3["a23"] = 0.0, 0.0  # A = 0: everything real, CKM phase in {0, pi}
    ev_t3 = b400.evaluate(v_t3)
    assert abs(math.sin(ev_t3["obs"]["q_delta"])) < 1.0e-9 and abs(ev_t3["preds"]["J_CP_lepton"]) < 1.0e-12
    assert c19_quantities(ev_t["params"], ev_t["preds"])["unflavoured_CP_asymmetry_vanishes"]  # real M_D and M_R
    # h12 = 0 (with a13 = h23 = 0 in this texture): P = diag(1, -i, -1) gives M_f = P R_f P^dagger with R_f real for every
    # sector, so CP is conserved exactly: both Dirac phases are in {0, pi}. Hence chi2(h12=0) >= (q_delta pull)^2 ~ 646.
    v_t4 = dict(v_pub)
    v_t4["h12"] = 0.0
    ev_t4 = b400.evaluate(v_t4)
    assert ev_t4 is not None and abs(math.sin(ev_t4["obs"]["q_delta"])) < 1.0e-9 and abs(ev_t4["preds"]["J_CP_lepton"]) < 1.0e-12
    # c_e = 0: M_e real, so c_nu -> -c_nu alone is an exact lepton-CP mirror (18 observables invariant, delta_CP flips)
    v_t5 = dict(v_pub)
    v_t5["c_e"] = 0.0
    mv5, ex5 = mirror_point(v_t5, {"c_e": 0.0}, {})
    assert ex5 and mv5["c_nu"] == -v_t5["c_nu"] and mv5["c_u"] == v_t5["c_u"]
    ev_5a, ev_5b = b400.evaluate(v_t5), b400.evaluate(mv5)
    for kk in b400.keys:
        assert abs(ev_5a["obs"][kk] - ev_5b["obs"][kk]) <= 1.0e-9 * max(1.0, abs(ev_5a["obs"][kk])), kk
    assert abs(math.sin(ev_5a["preds"]["delta_CP_lepton_rad"])) > 1.0e-6
    assert abs(math.remainder(ev_5a["preds"]["delta_CP_lepton_rad"] + ev_5b["preds"]["delta_CP_lepton_rad"], 2.0 * math.pi)) < 1.0e-8
    assert mirror_point(v_t5, {"c_e": 0.0}, {"c_nu": ("c_u", 1.0)}) == (None, False) and mirror_point(v_pub, {"c_e": 1.0}, {}) == (None, False)
    c19_pub = c19_quantities(ev_pub["params"], ev_pub["preds"])
    assert not c19_pub["unflavoured_CP_asymmetry_vanishes"]  # published point: c_nu != 0
    out["c19_at_published_point"] = c19_pub
    out["gate3_structural_identities"] = {
        "c_u=c_nu=0: M_u and M_nuD real, CKM and PMNS phases nonzero": True,
        "c_e -> 0 at c_u=c_nu=0: J_lepton -> 0, CKM phase stays": True,
        "A -> 0: CKM phase in {0, pi} and J_lepton = 0": True,
        "c_nu = 0: unflavoured leptogenesis asymmetry structure Im[(Y^dag Y)_ij^2] = 0": True,
        "c_e = 0: c_nu -> -c_nu leaves the 18 observables invariant and flips delta_CP(lepton)": True,
        "h12 = 0: CP conserved exactly (CKM phase in {0, pi}, J_lepton = 0); the model is excluded analytically by the CKM phase": True}

    FREE = frozenset()
    built: dict = {}

    def reg(atoms: frozenset) -> str:
        nm = model_name(atoms)
        built[nm] = (atoms, build_model(atoms))
        return nm

    reg(FREE)

    def n_par(nm: str) -> int:
        return 14 - len(built[nm][0])

    # Models scanned only for flavour-only completeness (see "gate-pruned combinations"). Under the nominal gate they are
    # rejected by nesting (they contain an atom rejected under the gate), so their gated minima get no Super-K-hinge rescue
    # and their optima are handed to super-models only when lower (conditional), not re-fitted there unconditionally.
    LIGHT: set = set()

    def finalize(S: "Searcher", bname: str, pools: dict, dcp_spec, names: list, gate: bool, init: dict | None = None) -> tuple:
        """
        Exact-constraint polish (in parallel) of the best candidates of every model, then nesting ON THE REPORTED
        POINTS: a sub-model optimum is a feasible point of every model that contains it in parameter space, so it is
        handed to that model and polished there. Returns ({model: best or None}, {model: [polish infos]}).
        """
        if gate:
            # Super-K-aware rescue (once per data set and model): where the best point of a pool is not Super-K-safe, the
            # gated minimum is searched with the Super-K hinge inside the penalty fit, seeded by the pool's distinct points,
            # their mirrors and perturbations. (The ordinary penalty fits are Super-K-blind.)
            for nm in names:
                key = (bname, dcp_spec, nm)
                if key in S.rescued or nm in LIGHT or not pools[nm] or pools[nm][0]["sk"]:
                    continue
                S.rescued.add(key)
                fx, ti = built[nm][1]
                seeds = []
                for r in distinct(pools[nm], 6 if QUICK else 24):
                    seeds.append(r["v"])
                    mv, _ = mirror_point(r["v"], fx, ti)
                    if mv is not None:
                        seeds.append(mv)
                    seeds += [S.perturb(r["v"], j) for j in range(1 if QUICK else 3)]
                pools[nm] = merge_pool(pools[nm], S.run(bname, seeds, fx, ti, dcp_spec, None, True))
        tasks, owner = [], []
        for nm in names:
            fx, ti = built[nm][1]
            if gate:
                cands = distinct([r for r in pools[nm] if r["sk"]], 5) + distinct([r for r in pools[nm] if not r["sk"]], 2)
            else:
                cands = distinct(pools[nm], 4)
            for c in cands:
                tasks.append((bname, c, fx, ti, dcp_spec, gate))
                owner.append(nm)
        best = {nm: (init or {}).get(nm) for nm in names}   # init: feasible points known from the gated pass
        infos = {nm: [] for nm in names}
        for nm, (pol, info) in zip(owner, S.ex.map(_polish_task, tasks, chunksize=1)):
            infos[nm].append(info)
            if pol is not None and (best[nm] is None or pol["tot"] < best[nm]["tot"]):
                best[nm] = pol
        # UNCONDITIONAL exchange along the nesting, in both useful directions and with mirrors: every model receives the
        # reported optimum of each of its sub-models (a feasible point of the model, generally NOT a minimum of it), its
        # own mirror, and the mirrors of those points; each is re-fitted and polished inside the receiving model.
        for _ in range(2):
            ex_tasks, ex_owner = [], []
            for sup in names:
                fx, ti = built[sup][1]
                srcs = [best[sup]] if best[sup] is not None else []
                srcs += [best[sub] for sub in names if best[sub] is not None and includes(built[sub][0], built[sup][0])
                         and (sub not in LIGHT or best[sup] is None or best[sub]["tot"] < best[sup]["tot"])]
                seen = set()
                for r in srcs:
                    mv, _ = mirror_point(r["v"], fx, ti)
                    for v_ in ([r["v"]] if r is not best[sup] else []) + ([mv] if mv is not None else []):
                        kk = tuple(sorted(v_.items()))
                        if kk not in seen:
                            seen.add(kk)
                            ex_tasks.append((bname, v_, fx, ti, dcp_spec, gate))
                            ex_owner.append(sup)
            changed = False
            for sup, x in zip(ex_owner, S.ex.map(_refit_polish_task, ex_tasks, chunksize=1)):
                if x is not None and (best[sup] is None or x["tot"] < best[sup]["tot"] - 1.0e-9):
                    best[sup] = x
                    changed = True
            if not changed:
                break
        order = sorted(names, key=lambda n: -len(built[n][0]))
        for _ in range(2):
            for sub in order:
                if best[sub] is None:
                    continue
                for sup in names:
                    if includes(built[sub][0], built[sup][0]) and (best[sup] is None or best[sub]["tot"] < best[sup]["tot"] - 1.0e-9):
                        fx, ti = built[sup][1]
                        pol, info = B[bname].polish(best[sub], fx, ti, dcp_spec, gate)
                        info["seeded_from_nested_model"] = sub
                        infos[sup].append(info)
                        best[sup] = pol
        for sub in names:      # nesting asserted on the reported (polished) values, parameter-space inclusion
            for sup in names:
                if best[sub] is not None and includes(built[sub][0], built[sup][0]):
                    assert best[sup] is not None and best[sup]["tot"] <= best[sub]["tot"] + 1.0e-9, (bname, gate, sup, sub)
        for nm in names:       # reported points go back into the pools (seeds for later levels / data sets)
            if best[nm] is not None:
                pools[nm] = merge_pool(pools[nm], [best[nm]])
        return best, infos

    def report(S: "Searcher", bname: str, pools: dict, n_obs: int, dcp_spec, names: list) -> dict:
        bm = B[bname]
        gated, g_infos = finalize(S, bname, pools, dcp_spec, names, True)
        flav, _ = finalize(S, bname, pools, dcp_spec, names, False, init=gated)
        rep: dict = {}
        # stationarity re-polish of every reported gated point, in parallel
        with_g = [n for n in names if gated[n] is not None]
        again_of = dict(zip(with_g, (info for _, info in S.ex.map(
            _polish_task, [(bname, gated[n], built[n][1][0], built[n][1][1], dcp_spec, True) for n in with_g], chunksize=1))))
        for name in names:
            atoms, (fx, ti) = built[name]
            pool = pools[name]
            d = {"n_params": n_par(name), "declared_before_fitting": bool(atoms) and atoms <= DECLARED, "atoms": sorted(atoms),
                 "pool_size": len(pool), "n_basins_in_pool": len({Searcher.basin_key(r) for r in pool}),
                 "status": "upper bounds on the global minima (multi-start archive search + exact-constraint polish)"}
            if flav[name] is not None:
                fo = flav[name]
                d["flavour_only_best"] = {"chi2": round(fo["tot"], 4), "tau_K_over_SK_limit_nominal": fo["tk"], "sk_safe_nominal": fo["sk"],
                                          "delta_CP_lepton_deg": round(fo["dcp"], 2), "v": {k: float(x) for k, x in fo["v"].items()}}
            if gated[name] is not None:
                g = gated[name]
                assert g["sk"]
                assert flav[name] is not None and flav[name]["tot"] <= g["tot"] + 1.0e-9   # gate can only raise the minimum
                again = again_of[name]
                d["polish"] = {"candidates": g_infos[name], "repolish_of_reported_point": again,
                               "repolish_failed": not again["polish_gains"],
                               "reported_point_stationary_under_repolish": bool(again["last_gain_below_1e-3"])}
                d["sk_safe_best"] = describe(bm, g, bm.proton_decay(bm.evaluate(g["v"])["params"]), n_par(name), n_obs, dcp_spec)
                d["sk_gate_changed_the_minimum"] = bool(flav[name] is not None and flav[name]["tot"] < g["tot"] - 1.0e-3)
            rep[name] = d
        free_g = rep["FREE"].get("sk_safe_best")
        free_f = rep["FREE"].get("flavour_only_best")
        for name in names:
            d = rep[name]
            if name == "FREE":
                continue
            dk = 14 - n_par(name)
            dof = n_obs - n_par(name)
            if "flavour_only_best" in d and free_f is not None:
                c = d["flavour_only_best"]["chi2"]
                d["flavour_only_vs_FREE"] = tier_state(c, free_f["chi2"], dk, float(chi2_dist.sf(c, max(dof - 2, 1))), 0.0, None)
            if "sk_safe_best" in d and free_g is not None:
                b = d["sk_safe_best"]
                d["nested_vs_FREE"] = tier_state(b["chi2"], free_g["chi2"], dk, b["p_gof_conservative_dof_minus_2"], b["max_yukawa"],
                                                 b.get("delta_CP_pull_in_fit"))
                d["tier"] = d["nested_vs_FREE"]["state"]
            else:
                d["tier"] = "NO_SK_SAFE_POINT_FOUND" if pools[name] else "SEARCH_FAILED"
            if d["tier"] in ("REJECTED_BY_SEARCH", "NO_SK_SAFE_POINT_FOUND"):
                fs = d.get("flavour_only_vs_FREE", {}).get("state")
                d["rejection_origin"] = ("flavour data (rejected also without any proton-decay gate)" if fs == "REJECTED_BY_SEARCH" else
                                         "ONLY the nominal Super-K gate (degenerate-triplet assumption); flavour data alone: %s" % fs)
        return rep

    def not_rejected_or_inconclusive(d: dict) -> bool:
        return d.get("tier") in ("NOT_REJECTED", "INCONCLUSIVE")

    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(bench_data,)) as ex:
        S = Searcher(ex, typical)
        def stage18() -> tuple:
            pools18: dict = {"FREE": []}
            history = []

            # ---- level 1: FREE + all single atoms ----
            lvl = {"FREE": built["FREE"][1]}
            for a in ATOMS:
                nm = reg(frozenset({a}))
                pools18[nm] = []
                lvl[nm] = built[nm][1]
            history.append({"level": 1, **S.global_search("MinK_400TeV", lvl, None, pools18, [v_pub], rounds=16, per_rep=8, n_wide=50)})
            free_pool = {"FREE": pools18["FREE"]}
            history.append({"level": "FREE_extra_wide", **S.global_search(
                "MinK_400TeV", {"FREE": built["FREE"][1]}, None, free_pool, [v_pub], rounds=8, per_rep=20, n_wide=500,
                extra_archive=[r for n in pools18 for r in Searcher.representatives(pools18[n], 6)])})
            pools18["FREE"] = free_pool["FREE"]
            rep18 = report(S, "MinK_400TeV", pools18, N_OBS, None, list(pools18))
            surv_atoms = sorted(a for a in ATOMS if not_rejected_or_inconclusive(rep18[model_name(frozenset({a}))]))
            surviving = {frozenset({a}) for a in surv_atoms}

            # ---- levels 2, 3, ...: combinations all of whose sub-combinations survive (heuristic pruning) ----
            size = 2
            while size <= 6:
                cands = [frozenset(c) for c in itertools.combinations(surv_atoms, size)
                         if compatible(frozenset(c)) and all(frozenset(sub) in surviving for sub in itertools.combinations(c, size - 1))]
                if not cands:
                    break
                lvl = {}
                for atoms in cands:
                    nm = reg(atoms)
                    pools18[nm] = []
                    lvl[nm] = built[nm][1]
                arch = [r for n in pools18 for r in Searcher.representatives(pools18[n], 4)]
                history.append({"level": size, **S.global_search("MinK_400TeV", lvl, None, pools18, [v_pub], rounds=10, per_rep=8, n_wide=50,
                                                                 extra_archive=arch)})
                # all models are re-finalised, so level-1 entries profit from the points found at this level
                rep18 = report(S, "MinK_400TeV", pools18, N_OBS, None, list(pools18))
                for atoms in cands:
                    if not_rejected_or_inconclusive(rep18[model_name(atoms)]):
                        surviving.add(atoms)
                size += 1
            surviving = {a for a in surviving if not_rejected_or_inconclusive(rep18[model_name(a)])}
            return pools18, history, rep18, surv_atoms, surviving, size

        # Optional developer checkpoint (env TAU_CORE_AUDIT_STAGE18_CHECKPOINT = file): the 18-observable stage is
        # deterministic, so it can be stored once and re-used while only later stages are edited. The checkpoint also
        # restores the random-generator state and the fit counters; its use is recorded in the JSON.
        ck_path = os.environ.get("TAU_CORE_AUDIT_STAGE18_CHECKPOINT")
        ck_used = False
        if ck_path and not QUICK and os.path.exists(ck_path):
            with open(ck_path, "rb") as fh:
                ck = pickle.load(fh)
            assert ck["stage18_source_sha256"] == STAGE18_SOURCE_SHA256, "checkpoint was written by a different search code"
            pools18, history, rep18, surv_atoms, surviving, size = ck["state"]
            built.update(ck["built"])
            S.rng.bit_generator.state = ck["rng_state"]
            S.n_fit, S.n_ok, S.fail, S.t_fit, S.t_polish, S.polished, S.rescued = ck["counters"]
            ck_used = True
        else:
            pools18, history, rep18, surv_atoms, surviving, size = stage18()
            if ck_path and not QUICK:
                with open(ck_path, "wb") as fh:
                    pickle.dump({"stage18_source_sha256": STAGE18_SOURCE_SHA256, "state": (pools18, history, rep18, surv_atoms, surviving, size),
                                 "built": dict(built), "rng_state": S.rng.bit_generator.state,
                                 "counters": (S.n_fit, S.n_ok, S.fail, S.t_fit, S.t_polish, S.polished, S.rescued)}, fh)
        out["stage18_loaded_from_checkpoint"] = ck_used
        out["stage18_checkpoint"] = {"env_set": bool(ck_path), "loaded": ck_used, "guard_sha256": STAGE18_SOURCE_SHA256,
                                     "guard_covers": "this file up to the checkpoint block, imported verify_* modules, parent JSON, numpy/scipy versions"}
        out["obs18_MinK_400TeV"] = rep18
        out["obs18_search_history"] = history
        out["hierarchy"] = {"surviving_single_atoms": surv_atoms, "max_level_reached": size - 1, "n_models_fitted": len(pools18),
                            "pruning": "heuristic: only combinations whose sub-combinations are not rejected under the nominal gate are fitted"}
        alive = [model_name(a) for a in sorted(surviving, key=lambda z: (len(z), sorted(z)))]

        def log(msg: str) -> None:      # progress on stderr (the result table is printed only at the end)
            print(f"[{time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)

        log("18-observable stage done (%s); delta_CP stage starts" % ("loaded from checkpoint" if ck_used else "computed"))
        # Seed archive (data/120H_up_bidoublet_tie_reduction_seed_archive.json, optional): best points of earlier revisions
        # of this search and of the referees' independent searches (a declared input). Some basins (e.g. the flavour-only chi2 = 1.94 basin of h11=0) are hit by only a
        # fraction of the random-restart runs, so the archive is offered as extra starting points to every model, without
        # and with the Super-K hinge. Nothing is taken from it but starting points; all numbers are recomputed here.
        arch_path = P30_DATA / "120H_up_bidoublet_tie_reduction_seed_archive.json"
        arch_info = {"file_present": arch_path.exists(), "sha256": None, "n_seeds": 0, "pool_leader_improved_[before, after]": {}}
        arch_pts = {}
        if arch_path.exists():
            arch_info["sha256"] = hashlib.sha256(arch_path.read_bytes()).hexdigest()
            with open(arch_path, encoding="utf-8") as fh:
                arch_pts = json.load(fh)["points"]

        def _lead2(n_: str) -> list:
            bs_ = best_safe(pools18[n_])
            return [pools18[n_][0]["tot"] if pools18[n_] else float("inf"), bs_["tot"] if bs_ else float("inf")]

        def apply_archive(names_: list) -> None:
            for n in names_:
                fx, ti = built[n][1]
                seeds = []
                for e in arch_pts.get(n, []):
                    v_ = {k_: float(e["v"][k_]) for k_ in NAMES}
                    assert all(v_[k_] == t_ for k_, t_ in fx.items()), ("archive point violates the restriction", n)
                    seeds.append(v_)
                    mv, _ = mirror_point(v_, fx, ti)
                    if mv is not None:
                        seeds.append(mv)
                if not seeds:
                    continue
                arch_info["n_seeds"] += len(seeds)
                b0 = _lead2(n)
                # gate-pruned (LIGHT) models are rejected under the gate by nesting: no Super-K-hinge fits for them
                pools18[n] = merge_pool(pools18[n], S.run("MinK_400TeV", seeds, fx, ti, None)
                                        + ([] if n in LIGHT else S.run("MinK_400TeV", seeds, fx, ti, None, None, True)))
                b1 = _lead2(n)
                if b1[0] < b0[0] - 1.0e-3 or b1[1] < b0[1] - 1.0e-3:
                    arch_info["pool_leader_improved_[before, after]"][n] = [[round(x, 4) if math.isfinite(x) else None for x in b0],
                                                                           [round(x, 4) if math.isfinite(x) else None for x in b1]]

        apply_archive(list(pools18))
        arch_info["note"] = ("declared input. Models listed here have a basin that this run's own random restarts did not reach (for "
                             "combinations scanned after the archive step: did not reach before the archive was applied); their "
                             "tiers therefore depend on the archive. All REJECTED / NOT_SUPPORTED tiers are search upper bounds.")
        out["seed_archive_declared_input"] = arch_info

        # ---- (19) with delta_CP: FREE + surviving models ----
        sub_names = ["FREE"] + alive
        sub_models = {n: built[n][1] for n in sub_names}
        arch18 = [r for n in sub_names for r in Searcher.representatives(pools18[n], 6) + Searcher.representatives([q for q in pools18[n] if q["sk"]], 6)]
        out["obs19_MinK_400TeV"] = {}
        pools19 = {tag: {n: [] for n in sub_names} for tag in DCP_SPECS}
        h19 = {tag: [S.global_search("MinK_400TeV", sub_models, spec, pools19[tag], [v_pub], rounds=8, per_rep=8, n_wide=40, extra_archive=arch18)]
               for tag, spec in DCP_SPECS.items()}
        # delta_CP profile: the (19) chi^2 is min over delta of [profiled 18-observable chi^2 at fixed delta + delta_CP pull^2].
        # The profile is mapped by continuation on a 30 deg grid (pseudo-target with sigma = 3 deg), which reaches the
        # delta_CP region of every basin systematically instead of relying on random restarts; the profile points are then
        # re-fitted with the real delta_CP term of each data set.
        grid = list(range(0, 360, 30))
        pspec = {t: (float(t), float(t) - 9.0, float(t) + 9.0) for t in grid}
        prof = {n: {t: [] for t in grid} for n in sub_names}
        for sweep in range(2):
            for n in sub_names:
                fx, ti = sub_models[n]
                for t in grid:
                    if sweep == 0:
                        src = distinct(pools18[n], 6) + distinct([q for q in pools18[n] if q["sk"]], 4)
                        for tag in DCP_SPECS:
                            src += distinct(pools19[tag][n], 4) + distinct([q for q in pools19[tag][n] if q["sk"]], 3)
                    else:
                        src = []
                        for tn in ((t - 30) % 360, (t + 30) % 360, t):
                            src += distinct(prof[n][tn], 3) + distinct([q for q in prof[n][tn] if q["sk"]], 3)
                    prof[n][t] = merge_pool(prof[n][t], S.run("MinK_400TeV", [r["v"] for r in src], fx, ti, pspec[t]))

        def mirror_step(tag_: str, spec_: tuple) -> None:
            """Mirror seeds (see mirror_point): a continuous local fit cannot cross between a basin and its mirror."""
            for n_ in sub_names:
                fx_, ti_ = sub_models[n_]
                src_ = distinct(pools19[tag_][n_], 8) + distinct([q for q in pools19[tag_][n_] if q["sk"]], 6)
                mv_ = [mirror_point(r["v"], fx_, ti_)[0] for r in src_]
                mv_ = [w for w in mv_ if w is not None]
                if mv_:
                    pools19[tag_][n_] = merge_pool(pools19[tag_][n_], S.run("MinK_400TeV", mv_, fx_, ti_, spec_))

        # the profile must respect the exact mirror symmetry: chi2_18(delta) = chi2_18(-delta) for mirror-exact models
        for n in sub_names:
            fx, ti = sub_models[n]
            if not mirror_point(v_pub, fx, ti)[1]:
                continue
            add = {t: [] for t in grid}
            for t in grid:
                src = distinct(prof[n][t], 2) + distinct([q for q in prof[n][t] if q["sk"]], 2)
                add[(360 - t) % 360] += S.run("MinK_400TeV", [mirror_point(r["v"], fx, ti)[0] for r in src], fx, ti, pspec[(360 - t) % 360])
            for t in grid:
                prof[n][t] = merge_pool(prof[n][t], add[t])
        for tag, spec in DCP_SPECS.items():
            for n in sub_names:
                fx, ti = sub_models[n]
                give = [r for t in grid for r in distinct(prof[n][t], 1) + distinct([q for q in prof[n][t] if q["sk"]], 1)]
                pools19[tag][n] = merge_pool(pools19[tag][n], S.run("MinK_400TeV", [r["v"] for r in give], fx, ti, spec))

        for tag, spec in DCP_SPECS.items():
            mirror_step(tag, spec)
        # The two (19) data sets differ only in the delta_CP term, so every point of one is a candidate for the other:
        # exchange pool leaders between them (and re-inject the 18-observable leaders) until no leader improves.
        for _ in range(4):
            moved = False
            for tag, spec in DCP_SPECS.items():
                before = {n: (pools19[tag][n][0]["tot"] if pools19[tag][n] else float("inf")) for n in sub_names}
                donors = []
                for other in DCP_SPECS:
                    if other != tag:
                        for n in sub_names:
                            give = distinct(pools19[other][n], 20) + distinct([q for q in pools19[other][n] if q["sk"]], 10)
                            donors += give[:6]
                            fx, ti = sub_models[n]
                            pools19[tag][n] = merge_pool(pools19[tag][n], S.run("MinK_400TeV", [r["v"] for r in give], fx, ti, spec))
                h19[tag].append(S.global_search("MinK_400TeV", sub_models, spec, pools19[tag], [v_pub], rounds=3, per_rep=6, n_wide=20,
                                                extra_archive=arch18 + donors))
                mirror_step(tag, spec)
                moved = moved or any(pools19[tag][n] and pools19[tag][n][0]["tot"] < before[n] - 1.0e-3 for n in sub_names)
            if not moved:
                break
        log("delta_CP searches done; 420 TeV search starts")
        # ---- (18) NUHM1 420 TeV cross-check: search ----
        pools420 = {n: [] for n in sub_names}
        h420 = S.global_search("NUHM1_420TeV", sub_models, None, pools420, [v_pub], rounds=6, per_rep=8, n_wide=30, extra_archive=arch18)

        # ---- (18) deepening of the single restrictions rejected under the nominal gate ----
        # Their flavour-only and gated minima decide between NOT_SUPPORTED_BY_FLAVOUR_DATA and EXCLUDED_ONLY_BY_NOMINAL_SK_GATE
        # and are the least stable numbers of the scan, so they get a second, wider search and a larger Super-K-hinge search.
        log("420 TeV search done; deepening of gate-rejected single restrictions starts")
        # ---- combinations pruned by the nominal gate but possibly allowed by flavour data alone ----
        # chi2 is monotonic along the nesting, so a combination of n atoms can be not rejected on flavour data alone
        # (delta chi2 below the 5% Wilks value for n removed parameters) only if each of its sub-combinations is below
        # that same value. Every such combination that the gated hierarchy did not fit is fitted here (0.5 slack because
        # pool leaders are penalty fits).
        log("gate-pruned combinations (flavour-only completeness) start")
        f0_ = pools18["FREE"][0]["tot"]

        def _dl(atoms_) -> float:
            nm_ = model_name(frozenset(atoms_))
            return (pools18[nm_][0]["tot"] - f0_) if pools18.get(nm_) else float("inf")

        gp = {"levels": [], "rule": "all sub-combinations have flavour-only delta chi2 < chi2_{0.95}(n) + 0.5",
              "treatment": "flavour-only minima searched and polished as for every model; gated minima WITHOUT Super-K-hinge rescue "
                           "and without unconditional re-fit in super-models (under the nominal gate these models are rejected by "
                           "nesting), so their gated chi2 are loose upper bounds"}
        gsize = 2
        while gsize <= 5:
            thr_ = float(chi2_dist.ppf(0.95, gsize)) + 0.5
            atoms_ok = sorted(a for a in ATOMS if _dl({a}) < thr_)      # recomputed with the threshold of this level
            cands = [frozenset(c) for c in itertools.combinations(atoms_ok, gsize)
                     if compatible(frozenset(c)) and model_name(frozenset(c)) not in pools18
                     and all(_dl(sub) < thr_ for sub in itertools.combinations(c, gsize - 1))]
            if not cands:
                gp["levels"].append({"n_atoms": gsize, "atoms_below_the_threshold_of_this_level": atoms_ok, "models": [],
                                     "note": "no unfitted candidate at this level; candidates already fitted by the gated hierarchy "
                                             "are not listed"})
                gsize += 1
                continue
            lvl = {}
            for atoms in cands:
                nm = reg(atoms)
                pools18[nm] = []
                lvl[nm] = built[nm][1]
            LIGHT.update(lvl)
            arch_g = [r for n in pools18 for r in Searcher.representatives(pools18[n], 4)]
            hg = S.global_search("MinK_400TeV", lvl, None, pools18, [v_pub], rounds=4, per_rep=6, n_wide=30, extra_archive=arch_g)
            apply_archive(list(lvl))
            gp["levels"].append({"n_atoms": gsize, "atoms_below_the_threshold_of_this_level": atoms_ok, "models": sorted(lvl), "search": hg,
                                 "pool_leaders_[any, sk_safe]": {n: [round(x, 4) if math.isfinite(x) else None for x in _lead2(n)] for n in sorted(lvl)}})
            gsize += 1
        out["hierarchy"]["gate_pruned_combinations_scanned_for_flavour_only_completeness"] = gp
        out["hierarchy"]["n_models_fitted"] = len(pools18)
        deep = [model_name(frozenset({a})) for a in ATOMS
                if rep18[model_name(frozenset({a}))].get("tier") in ("REJECTED_BY_SEARCH", "NO_SK_SAFE_POINT_FOUND")]
        deep_models = {n: built[n][1] for n in deep}
        before_deep = {n: [round(pools18[n][0]["tot"], 4) if pools18[n] else None,
                           round(best_safe(pools18[n])["tot"], 4) if best_safe(pools18[n]) else None] for n in deep}
        arch_all = [r for n in pools18 for r in Searcher.representatives(pools18[n], 4)]
        h_deep = S.global_search("MinK_400TeV", deep_models, None, pools18, [v_pub], rounds=4, per_rep=12, n_wide=150, extra_archive=arch_all)
        for n in deep:
            fx, ti = deep_models[n]
            seeds = []
            for r in distinct(pools18[n], 6 if QUICK else 60):
                seeds.append(r["v"])
                mv, _ = mirror_point(r["v"], fx, ti)
                if mv is not None:
                    seeds.append(mv)
                seeds += [S.perturb(r["v"], j) for j in range(1 if QUICK else 4)]
            pools18[n] = merge_pool(pools18[n], S.run("MinK_400TeV", seeds, fx, ti, None, None, True))
        out["obs18_deepening_of_gate_rejected_single_restrictions"] = {
            "models": deep, "search": h_deep,
            "pool_leaders_[any, sk_safe]_before": before_deep,
            "pool_leaders_[any, sk_safe]_after": {n: [round(pools18[n][0]["tot"], 4) if pools18[n] else None,
                                                     round(best_safe(pools18[n])["tot"], 4) if best_safe(pools18[n]) else None] for n in deep}}
        log("deepening done; consolidation starts")

        # ---- consolidation across data sets and along the nesting ----
        # The four data sets (18 obs at 400 TeV, the two delta_CP variants, 18 obs at 420 TeV) see nearly the same landscape,
        # and every point of a model is a seed for each of its sub-models. The leaders of every model CARRIED TO THE
        # delta_CP STAGE (FREE + alive; not the rejected or gate-pruned models) and of its carried super- and sub-models,
        # from all four data sets, plus their mirrors, are therefore re-fitted on each data set, so that a basin found
        # anywhere is tested everywhere before the final reports.
        dsets = {"obs18_400": ("MinK_400TeV", None, pools18), "obs18_420": ("NUHM1_420TeV", None, pools420)}
        for tag, spec in DCP_SPECS.items():
            dsets[tag] = ("MinK_400TeV", spec, pools19[tag])
        cons_hist = []
        for _ in range(1 if QUICK else 3):
            donors = {n: [] for n in sub_names}
            for _, _, pl in dsets.values():
                for n in sub_names:
                    donors[n] += distinct(pl[n], 2) + distinct([q for q in pl[n] if q["sk"]], 1)
            gained = {}
            for dname, (bn, spec, pl) in dsets.items():
                for n in sub_names:
                    fx, ti = sub_models[n]
                    seeds = []
                    for m_ in sub_names:
                        down = includes(built[n][0], built[m_][0])      # m_ is a super-model of n: projected into n by the fit
                        up = includes(built[m_][0], built[n][0])        # m_ is a sub-model of n: its points are feasible in n
                        if m_ == n or down or up:
                            for r in donors[m_]:
                                seeds.append(r["v"])
                                mv, _ = mirror_point(r["v"], fx, ti)
                                if mv is not None:
                                    seeds.append(mv)
                    before = pl[n][0]["tot"] if pl[n] else float("inf")
                    pl[n] = merge_pool(pl[n], S.run(bn, seeds, fx, ti, spec))
                    if pl[n] and pl[n][0]["tot"] < before - 1.0e-3:
                        gained[dname + " | " + n] = [None if not math.isfinite(before) else round(before, 4), round(pl[n][0]["tot"], 4)]
            cons_hist.append(gained)
            if not gained:
                break
        out["consolidation_history"] = {"passes": cons_hist, "note": "pool leaders before -> after each pass (penalty fits, before the final polish)"}

        # final reports (the 18-observable report is redone because consolidation may have improved its pools; the list of
        # models carried to the delta_CP stage was fixed before consolidation)
        log("consolidation done; final 18-observable report starts")
        rep18 = report(S, "MinK_400TeV", pools18, N_OBS, None, list(pools18))
        out["obs18_MinK_400TeV"] = rep18
        log("final 18-observable report done; delta_CP and 420 TeV reports start")
        out["hierarchy"]["consistency_after_final_report"] = {
            "not_rejected_on_18_but_not_carried_to_delta_CP_stage": sorted(
                n for n in rep18 if n != "FREE" and n not in alive and not_rejected_or_inconclusive(rep18[n])),
            "carried_to_delta_CP_stage_but_now_rejected_on_18": sorted(n for n in alive if not not_rejected_or_inconclusive(rep18[n])),
            "note": "the list of models carried to the delta_CP stage was fixed before consolidation; both lists must be empty for the "
                    "verdict tiers to be complete"}
        for tag, spec in DCP_SPECS.items():
            r19 = report(S, "MinK_400TeV", pools19[tag], N_OBS + 1, spec, sub_names)
            r19["_search_history"] = h19[tag]
            r19["_delta_CP_model"] = "two-sided Gaussian matched to the published 3 sigma range (approximation)"
            out["obs19_MinK_400TeV"][tag] = r19
        out["obs18_NUHM1_420TeV"] = report(S, "NUHM1_420TeV", pools420, N_OBS, None, sub_names)
        out["obs18_NUHM1_420TeV"]["_search_history"] = h420
        # delta_CP profile from everything that has been found (built after ALL reports): for each grid value the lowest 18-observable chi^2 among the
        # profile fits and all pool points of the model whose delta_CP lies within 15 deg of it
        mirror_exact = {}
        for n_ in sub_names:
            mv_, ex_ = mirror_point(v_pub, *sub_models[n_])
            mirror_exact[n_] = bool(mv_ is not None and ex_)

        # every REPORTED point of the three 400 TeV data sets (gated and flavour-only) enters the profile explicitly
        rep_pts = {n_: [] for n_ in sub_names}
        for rep_ in [rep18] + [out["obs19_MinK_400TeV"][tg] for tg in DCP_SPECS]:
            for n_ in sub_names:
                for key_ in ("sk_safe_best", "flavour_only_best"):
                    if key_ in rep_[n_]:
                        pk_ = b400.pack({k_: float(rep_[n_][key_]["v"][k_]) for k_ in NAMES}, None)
                        assert isinstance(pk_, dict), (n_, key_, pk_)
                        rep_pts[n_].append(pk_)

        def _prof_near(n_: str, t_: int) -> list:
            srcs = [prof[n_][g_] for g_ in grid] + [pools18[n_]] + [pools19[tg][n_] for tg in DCP_SPECS] + [rep_pts[n_]]
            return [r for src_ in srcs for r in src_ if abs(math.remainder(r["dcp"] - t_, 360.0)) <= 15.0]

        def _prof_entry(n_: str, t_: int):
            own = _prof_near(n_, t_)
            cand = own + (_prof_near(n_, (360 - t_) % 360) if mirror_exact[n_] else [])   # mirror images are exact for chi2_18
            if not cand:
                return None
            safe_ = [r for r in own if r["sk"]]
            return {"chi2_18": round(min(z["chi2_18"] for z in cand), 4),
                    "chi2_18_sk_safe_nominal_this_side_only": round(min(z["chi2_18"] for z in safe_), 4) if safe_ else None}
        prof_out = {n: {str(t): _prof_entry(n, t) for t in grid} for n in sub_names}
        for n in sub_names:
            if mirror_exact[n]:
                for t in grid:
                    a_, b_ = prof_out[n][str(t)], prof_out[n][str((360 - t) % 360)]
                    assert (a_ is None) == (b_ is None) and (a_ is None or a_["chi2_18"] == b_["chi2_18"]), (n, t)
        for n in sub_names:      # the profile is an upper bound that no reported point undercuts in its own window
            for p_ in rep_pts[n]:
                for t in grid:
                    if abs(math.remainder(p_["dcp"] - t, 360.0)) <= 15.0:
                        e_ = prof_out[n][str(t)]
                        assert e_ is not None and e_["chi2_18"] <= p_["chi2_18"] + 1.0e-4, (n, t)
                        if p_["sk"]:
                            assert e_["chi2_18_sk_safe_nominal_this_side_only"] <= p_["chi2_18"] + 1.0e-4, (n, t)
        out["obs18_delta_CP_profile_MinK_400TeV"] = {
            "_method": "upper bounds on the profiled 18-observable chi^2 versus delta_CP: lowest value among ALL points found (pseudo-target "
                       "profile fits, pool points of the three 400 TeV data sets and every reported point of those data sets; built "
                       "AFTER the final reports, and asserted not to lie above any reported point in its window) whose delta_CP lies within 15 deg of the grid value; for models "
                       "with the exact lepton-CP mirror the mirror images (delta -> 360 - delta) are included, so chi2_18 is exactly "
                       "symmetric (asserted); the Super-K-safe column is not mirrored (proton decay is not invariant); null = no point "
                       "found in the window; coarse, not converged everywhere, a diagnostic only (no tier depends on it)",
            "_mirror_exact_models": sorted(n for n in sub_names if mirror_exact[n]),
            **prof_out}
        log("all reports done")
        out["search_totals"] = {"n_fits": S.n_fit, "n_converged": S.n_ok, "failure_reasons": dict(S.fail), "n_workers": n_workers,
                                "wall_s_in_fits": round(S.t_fit, 1), "wall_s_in_search_polish": round(S.t_polish, 1)}

    # ---- Gate 3 at every reported surviving optimum on every data set ----
    th1, th2 = 0.37, -0.61
    O1 = np.array([[math.cos(th1), -math.sin(th1), 0.0], [math.sin(th1), math.cos(th1), 0.0], [0.0, 0.0, 1.0]])
    O2 = np.array([[1.0, 0.0, 0.0], [0.0, math.cos(th2), -math.sin(th2)], [0.0, math.sin(th2), math.cos(th2)]])
    n_checked, n_mirror, mirror_tk_rel = 0, 0, 0.0
    sets = [(b400, rep18)] + [(b400, out["obs19_MinK_400TeV"][tag]) for tag in DCP_SPECS] + [(b420, out["obs18_NUHM1_420TeV"])]
    for bm_, rep_ in sets:
        for name in ["FREE"] + alive:
            if "sk_safe_best" not in rep_[name]:
                continue
            vt = rep_[name]["sk_safe_best"]["v"]
            for a_ in built[name][0]:      # the reported point really satisfies its restrictions
                spec_ = ATOMS[a_]
                if spec_[0] == "fix":
                    assert vt[spec_[1]] == spec_[2]
                else:
                    assert vt["c_nu"] == spec_[1] * vt["c_u"]
            ev0 = bm_.evaluate(vt)
            assert bm_.koide_err(ev0) < 1.0e-8
            ev_rot = bm_.evaluate(vt, rot=O1 @ O2)
            assert ev_rot is not None and abs(ev_rot["chi2"] - ev0["chi2"]) < 1.0e-7
            v_cp = dict(vt)
            v_cp["a12"], v_cp["a23"] = -vt["a12"], -vt["a23"]
            ev_cp = bm_.evaluate(v_cp)
            assert ev_cp is not None
            for kk in bm_.keys:
                if kk != "q_delta":
                    assert abs(ev_cp["obs"][kk] - ev0["obs"][kk]) <= 1.0e-9 * max(1.0, abs(ev0["obs"][kk]))
            assert abs(math.remainder(ev_cp["obs"]["q_delta"] + ev0["obs"]["q_delta"], 2.0 * math.pi)) < 1.0e-8
            assert abs(math.remainder(ev_cp["preds"]["delta_CP_lepton_rad"] + ev0["preds"]["delta_CP_lepton_rad"], 2.0 * math.pi)) < 1.0e-8
            mv_, exact_ = mirror_point(vt, *built[name][1])
            if exact_:                   # lepton-CP mirror: all 18 observables invariant, delta_CP(lepton) flips
                ev_m = bm_.evaluate(mv_)
                assert ev_m is not None
                for kk in bm_.keys:
                    assert abs(ev_m["obs"][kk] - ev0["obs"][kk]) <= 1.0e-9 * max(1.0, abs(ev0["obs"][kk]))
                assert abs(math.remainder(ev_m["preds"]["delta_CP_lepton_rad"] + ev0["preds"]["delta_CP_lepton_rad"], 2.0 * math.pi)) < 1.0e-8
                tk0 = float(bm_.proton_decay(ev0["params"])["tau_K_over_SK_limit"])
                tk1 = float(bm_.proton_decay(ev_m["params"])["tau_K_over_SK_limit"])
                mirror_tk_rel = max(mirror_tk_rel, abs(tk1 / tk0 - 1.0))
                n_mirror += 1
            n_checked += 1
    out["gate3_at_surviving_optima"] = {
        "n_points": n_checked, "n_points_lepton_CP_mirror": n_mirror,
        "checks": "restrictions exact; Koide exact; SO(3) flavor-basis invariance; CP conjugation flips both Dirac phases; "
                  "(c_e, c_nu) -> (-c_e, -c_nu) leaves the 18 observables invariant and flips delta_CP(lepton) wherever c_e is free "
                  "and c_nu is free or zero",
        "consequence": "no model with free c_e and free-or-zero c_nu (this includes the 14-parameter FREE model) predicts the sign of "
                       "sin(delta_CP) from the 18 observables: every optimum is two-fold degenerate",
        "max_relative_change_of_nominal_tau_K_under_the_mirror": round(mirror_tk_rel, 4),
        "caveat": "proton decay is not invariant under the mirror, so under the Super-K gate the degeneracy is only approximate"}

    # ---- verdict (computed) ----
    verdict = {}
    for name in rep18:
        if name == "FREE":
            continue
        d18 = rep18[name]
        t18 = d18.get("tier")
        entry = {"n_params": n_par(name), "declared_before_fitting": d18["declared_before_fitting"], "obs18": t18,
                 "chi2_obs18": d18.get("sk_safe_best", {}).get("chi2"),
                 "chi2_obs18_flavour_only_no_proton_gate": d18.get("flavour_only_best", {}).get("chi2"),
                 "obs18_flavour_only": d18.get("flavour_only_vs_FREE", {}).get("state"),
                 "sk_gate_changed_the_minimum": bool(d18.get("sk_gate_changed_the_minimum", False))}
        if name in alive:
            per = {tag: out["obs19_MinK_400TeV"][tag][name].get("tier") for tag in DCP_SPECS}
            entry["obs19"] = per
            entry["chi2_obs19"] = {tag: out["obs19_MinK_400TeV"][tag][name].get("sk_safe_best", {}).get("chi2") for tag in DCP_SPECS}
            entry["obs18_NUHM1_420TeV"] = out["obs18_NUHM1_420TeV"][name].get("tier")
            states = [t18] + list(per.values()) + [entry["obs18_NUHM1_420TeV"]]
            if all(x == "NOT_REJECTED" for x in states):
                entry["tier"] = "CONDITIONAL"
            elif any(x not in ("NOT_REJECTED", "INCONCLUSIVE") for x in states):
                entry["tier"] = "CONDITIONAL_IN_TENSION"
            else:
                entry["tier"] = "INCONCLUSIVE"
            pts = [out["obs19_MinK_400TeV"][tag][name].get("sk_safe_best") for tag in DCP_SPECS]
            if all(p is not None for p in pts):
                tr = [p["proton_decay_triplet_robustness"] for p in pts]
                entry["sk_safe_for_all_scanned_triplet_weights_obs19"] = [t["sk_safe_for_all_scanned_triplet_weights"] for t in tr]
                entry["tau_K_over_SK_at_edge_of_triplet_scan_obs19"] = [t["min_tau_K_over_SK_in_scan"] for t in tr]
                entry["tau_K_over_SK_10_only_obs19"] = [t["tau_K_over_SK_10_only"] for t in tr]
                entry["tau_K_over_SK_126_only_obs19"] = [t["tau_K_over_SK_126_only"] for t in tr]
                entry["M1_GeV_obs19"] = [p["c19"]["M1_GeV"] for p in pts]
                entry["davidson_ibarra_eps1_max_obs19"] = [p["c19"]["davidson_ibarra_eps1_max_SM_norm"] for p in pts]
                entry["C19_status_obs19"] = [p["c19"]["status_of_C19_at_this_point"] for p in pts]
                entry["fitted_delta_CP_deg_obs19_NOT_A_PREDICTION"] = [p["delta_CP_lepton_deg"] for p in pts]
                entry["predictions_obs19"] = [{k: p[k] for k in ("sin2_th23_lepton", "sum_m_nu_eV", "m_beta_beta_meV")} for p in pts]
        elif t18 in ("REJECTED_BY_SEARCH", "NO_SK_SAFE_POINT_FOUND"):
            entry["rejection_origin"] = d18.get("rejection_origin")
            entry["tier"] = ("NOT_SUPPORTED_BY_FLAVOUR_DATA" if entry["obs18_flavour_only"] == "REJECTED_BY_SEARCH"
                             else "EXCLUDED_ONLY_BY_NOMINAL_SK_GATE_degenerate_triplet_assumption")
        else:
            entry["tier"] = str(t18)
        verdict[name] = entry
    cond = [n for n, e in verdict.items() if e["tier"] == "CONDITIONAL"]
    k_min = min((verdict[n]["n_params"] for n in cond), default=None)
    smallest = sorted(n for n in cond if verdict[n]["n_params"] == k_min)
    same_k_other = {n: {"tier": e["tier"], "chi2_obs18": e["chi2_obs18"], "chi2_obs19": e.get("chi2_obs19")}
                    for n, e in verdict.items() if k_min is not None and e["n_params"] == k_min and n not in smallest and n in alive}
    z00 = model_name(frozenset({"c_u=0", "c_nu=0"}))
    polished = [d["polish"]["reported_point_stationary_under_repolish"]
                for rep_ in [rep18, out["obs18_NUHM1_420TeV"]] + [out["obs19_MinK_400TeV"][t] for t in DCP_SPECS]
                for n_, d in rep_.items() if not n_.startswith("_") and "polish" in d]
    rep_fail = sorted(f"{lab_} | {n_}" for lab_, rep_ in [("obs18_400", rep18), ("obs18_420", out["obs18_NUHM1_420TeV"])]
                      + [(t, out["obs19_MinK_400TeV"][t]) for t in DCP_SPECS]
                      for n_, d in rep_.items() if not n_.startswith("_") and "polish" in d and d["polish"]["repolish_failed"])
    flav_ok = {n: {"n_params": e["n_params"], "chi2_obs18_flavour_only": e["chi2_obs18_flavour_only_no_proton_gate"],
                   "chi2_obs18_under_nominal_gate": e["chi2_obs18"], "declared_before_fitting": e["declared_before_fitting"]}
               for n, e in verdict.items() if e["tier"].startswith("EXCLUDED_ONLY_BY_NOMINAL_SK_GATE")}
    marginal = sorted(f"{lab_} | {n_}: p = {d['nested_vs_FREE']['p_value_wilks_indicative']}"
                      for lab_, rep_ in [("obs18_400", rep18), ("obs18_420", out["obs18_NUHM1_420TeV"])]
                      + [(t, out["obs19_MinK_400TeV"][t]) for t in DCP_SPECS]
                      for n_, d in rep_.items() if not n_.startswith("_") and n_ in alive and "nested_vs_FREE" in d
                      and d["nested_vs_FREE"]["state"] == "REJECTED_BY_SEARCH" and d["nested_vs_FREE"]["p_value_wilks_indicative"] >= 0.01)
    not_stat = sorted(f"{lab_} | {n_}" for lab_, rep_ in [("obs18_400", rep18), ("obs18_420", out["obs18_NUHM1_420TeV"])]
                      + [(t, out["obs19_MinK_400TeV"][t]) for t in DCP_SPECS]
                      for n_, d in rep_.items() if not n_.startswith("_") and "polish" in d
                      and not d["polish"]["reported_point_stationary_under_repolish"])
    out["verdict"] = {
        "per_model": verdict,
        "smallest_surviving_parameter_count": k_min,
        "smallest_surviving_models": smallest,
        "smallest_surviving_model_is_unique_at_the_5pct_threshold_UNDER_THE_NOMINAL_SK_GATE_within_this_scan": len(smallest) == 1,
        "uniqueness_caveat": "post-hoc scan of %d models. The uniqueness holds only under the nominal (degenerate-triplet) Super-K gate, "
                             "which is itself not robust. Other carried models with the same parameter count: %s. Models that are NOT "
                             "rejected on the 18 flavour observables alone and are excluded only by that gate are listed in "
                             "'not_rejected_on_flavour_data_alone_excluded_only_by_nominal_gate'."
                             % (len(rep18) - 1, json.dumps(same_k_other, default=float)),
        "not_rejected_on_flavour_data_alone_excluded_only_by_nominal_gate": flav_ok,
        "not_rejected_on_flavour_data_alone_caveat": "a SEARCH statement: models are missing from this list whenever the search did not "
                                                     "reach their best flavour-only basin (revision 7 missed c_e=0, whose basin lies at "
                                                     "|s| ~ 50). Models of this list whose flavour-only minimum was reached only from "
                                                     "the seed archive: %s" % json.dumps(sorted(
                                                         n for n in flav_ok if n in out.get("seed_archive_declared_input", {}).get(
                                                             "pool_leader_improved_[before, after]", {}))),
        "same_or_smaller_parameter_count_models_not_rejected_on_flavour_data_alone": sorted(
            n for n, e in flav_ok.items() if k_min is not None and e["n_params"] <= k_min),
        "tier_non_monotonicity_note": "the 5% Wilks threshold depends on the number of removed parameters (3.84, 5.99, 7.81, ...), so a "
                                      "sub-model can in principle be NOT_REJECTED while one of its super-models is REJECTED (a pair at "
                                      "delta chi2 between 3.84 and 5.99); chi2 itself is monotonic along the nesting. No closure rule is applied.",
        "tier_vocabulary_mapping_to_workspace_tiers": {
            "CONDITIONAL": "CONDITIONAL - conditions: nominal degenerate-triplet Super-K gate, two-sided-Gaussian delta_CP approximation, "
                           "post-hoc selection, no doublet-mass-matrix realisation of the restriction, search upper bounds",
            "CONDITIONAL_IN_TENSION": "OPEN (rejected on at least one data set)", "INCONCLUSIVE": "OPEN",
            "EXCLUDED_ONLY_BY_NOMINAL_SK_GATE_degenerate_triplet_assumption": "OPEN (not a no-go)",
            "NOT_SUPPORTED_BY_FLAVOUR_DATA": "OPEN - a SEARCH UPPER BOUND, not a PROVEN NO-GO (exception: h12=0 is excluded analytically "
                                             "by exact CP conservation, see gate3_structural_identities)",
            "note": "models not carried to the delta_CP stage were tested on the 18 observables at 400 TeV only"},
        "marginal_rejections_of_carried_models_0.01_le_p_lt_0.05": marginal,
        "smallest_surviving_models_declared_before_fitting": {n: verdict[n]["declared_before_fitting"] for n in smallest},
        "ledger_if_one_were_adopted": None if k_min is None else {"flavor": f"14 -> {k_min}", "canonical": f"19 -> {19 - (14 - k_min)}"},
        "booked_in_ledger": False,
        "published_C36_chi2_420TeV": pub["chi2"],
        "free_minimum_found_420TeV": out["obs18_NUHM1_420TeV"]["FREE"].get("sk_safe_best", {}).get("chi2"),
        "free_minimum_found_400TeV": rep18["FREE"].get("sk_safe_best", {}).get("chi2"),
        "published_single_zero_walls_retested": {a: verdict[model_name(frozenset({a}))]["tier"] for a in ATOMS if a.endswith("=0")},
        "published_up_higgs_120_decoupling_wall_retested": verdict.get(z00, {}).get("tier", "NOT_FITTED"),
        "reported_points_stationary_under_repolish": {"n": len(polished), "n_stationary": int(sum(polished)), "not_stationary": not_stat,
                                                      "of_which_repolish_failed_to_return_a_point": rep_fail,
                                                      "note": "a failed re-polish is a failure of the SLSQP polish routine restarted "
                                                              "at the reported point (it returns no valid point), not evidence that the "
                                                              "point is not a minimum; the flag is a practical indicator only"},
        "hierarchy_consistency_after_final_report": out.get("hierarchy", {}).get("consistency_after_final_report"),
        "search_heuristics_note": "speed heuristics of the search (not of the reported polish): loose tolerances in the early penalty "
                                  "stages; a fit is abandoned ('screened_out') if after the first stage chi2 > 4*max(best, best "
                                  "Super-K-safe)+10 of its model (first-stage budget 80 evaluations); a model quiet for two rounds gets a "
                                  "quarter of its own perturbation/wide seeds; a point is polished once in the search. All REJECTED "
                                  "tiers are search statements (upper bounds on minima).",
        "q_delta_caveat": "the inherited evaluator's CKM-phase pull is not periodic; at CP-conserving points (e.g. h12=0) chi2 is "
                          "ill-defined up to the 2*pi branch. No surviving model is affected.",
        "oscillation_inputs_caveat": "delta_CP from NuFIT 6.0; the other oscillation targets are the parent's (NuFIT-5.x-like, sin^2 theta_23 = 0.51 +- 0.06)",
        "NATURE_LEVEL_CLOSURE": False,
    }
    return out


def run_self_hygiene_check() -> dict:
    src = Path(__file__).read_text(encoding="utf-8")
    assert ("/" + "Users" + "/") not in src
    return {"zero_hardcoded_user_paths": True}


def main() -> None:
    t0 = time.time()
    clebsch = clifford_clebsch()
    results = {"gate1_gate2_clifford_clebsch": clebsch, "gate2_symbolic": run_gate2_symbolic(clebsch)}
    pk.run_gate1_literature_benchmarks()   # aborts with AssertionError on failure
    results["gate1_inherited_parent_benchmarks_ran"] = True
    results["gate3_delta_CP_pull"] = run_dcp_pull_checks()
    results["gate1_gate3_c19_formulas"] = run_c19_formula_checks()
    n_workers = max(1, min(11, (os.cpu_count() or 2) - 1))
    results["audit"] = run_audit(n_workers)
    results["hygiene"] = run_self_hygiene_check()
    results["runtime_s"] = round(time.time() - t0, 1)
    results["quick_smoke_test_mode"] = QUICK
    out_path = P30_DATA / ("120H_up_bidoublet_tie_reduction_audit_QUICK.json" if QUICK else "120H_up_bidoublet_tie_reduction_audit.json")
    out_path.write_text(json.dumps(results, indent=2, sort_keys=True, default=float), encoding="utf-8")

    a = results["audit"]
    print("=" * 100)
    print("PH14-Koide restriction audit (120_H bidoublet limits + zero re-tests) — Stage A, revision 7")
    print("=" * 100)
    print("  Clifford Clebsch (lepton/quark):", clebsch["lepton_over_quark"])

    def table(label: str, rep: dict) -> None:
        print(f"  [{label}]")
        for name, d in sorted(((n, d) for n, d in rep.items() if not n.startswith("_")), key=lambda z: (-z[1]["n_params"], z[0])):
            b = d.get("sk_safe_best")
            fo = d.get("flavour_only_best", {})
            if b is None:
                print(f"     k={d['n_params']} {name:34s} {d.get('tier')} (flavour-only chi2={fo.get('chi2')}, tauK/SK={fo.get('tau_K_over_SK_limit_nominal')})")
                continue
            nv = d.get("nested_vs_FREE", {})
            tr = b["proton_decay_triplet_robustness"]
            print(f"     k={d['n_params']} {name:34s} chi2={b['chi2']:7.3f} p={nv.get('p_value_wilks_indicative')} pwc={nv.get('p_value_wilks_worst_case_FREE_chi2_zero')} "
                  f"dCP={b['delta_CP_lepton_deg']:5.0f} s23={b['sin2_th23_lepton']} sum={b['sum_m_nu_eV']} "
                  f"tauK/SK={b['proton_decay_nominal']['tau_K_over_SK_limit']} (10:{tr['tau_K_over_SK_10_only']}, 126:{tr['tau_K_over_SK_126_only']}, min {tr['min_tau_K_over_SK_in_scan']}) "
                  f"M1={b['c19']['M1_GeV']:.2e} flav-only={fo.get('chi2')} -> {d.get('tier', '')}")

    table("18 obs, MinK 400 TeV", a["obs18_MinK_400TeV"])
    for tag in DCP_SPECS:
        table(f"19 obs, {tag}", a["obs19_MinK_400TeV"][tag])
    table("18 obs, NUHM1 420 TeV", a["obs18_NUHM1_420TeV"])
    v = a["verdict"]
    print("  Hierarchy:", a["hierarchy"])
    print("  Verdict:", json.dumps({k: v[k] for k in v if k != "per_model"}, default=float))
    print(f"  Fits: {a['search_totals']}; runtime {results['runtime_s']} s; JSON: {out_path.name}")


if __name__ == "__main__":
    main()
