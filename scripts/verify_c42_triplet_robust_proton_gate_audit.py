#!/usr/bin/env python3
r"""
Stage-A 4-Gate verification (revision 6): is the conditional restriction c_u = c_nu = 0 of claim C42 still allowed
when the nominal Super-K gate is replaced by a gate that does not rely on a cancellation between colour-triplet
contributions?

Background. The parent d=5 proton-decay routine (degenerate, unmixed colour triplets of 10_H, 126bar_H, 120_H at M_U)
builds the dimension-5 coefficients as

    C5L = w10 L10 + w126 L126,          C5R = w10 R10 + w126 R126 + w120 R120,       (w10, w126, w120) = (1, 1, 1),

where L_T, R_T are the LLLL / RRRR coefficient tensors of irrep T (Clebsch factors 1, sqrt(3), sqrt(2) of the parent;
in the parent routine 120_H has no LLLL part). The C42 audit showed that the nominal lifetime of the surviving points
sits on a cancellation between the 10_H and 126bar_H terms.

Revision history. Revision 1 used one weight per SO(10) irrep. Revision 2 split the 126bar_H weight into independent
LLLL and RRRR weights. Revision 3 (after the hostile audit of revision 2) adds the two 120_H pieces that the parent
routine does not contain, both DERIVED here (derive_120_triplet_structure, Gate 2) by explicit 32-dimensional Clifford
algebra from W = Y psi^T B Gamma_[ijk] psi Phi_ijk + (M/2) Phi_ijk Phi_ijk, i.e. W_eff = -(1/2M) sum_I J_I J_I:
  (a) LLLL from the SU(2)_L-TRIPLET colour triplets of the (6,3,1) of 120_H (antisymmetric QQ coupling, partner with
      a QL coupling; both in the real 120, so a 120.120 mass term pairs them). In the operator basis of the parent,
      O_abcl = eps (Q_a Q_b)(Q_c L_l), the coefficient is 4 * QQ_ac QL_bl / M relative to the 10_H coefficient
      QQ_ab QL_cl / M (unit-normalised doublets). The parent's CHARGED-wino dressing is only valid for tensors
      symmetric in (a, b) (asserted here: it is invariant under the operator redundancies inside that class and the
      (a, b)-antisymmetric part is a redundancy), so the tensor is  L120 = 2 (QQ_ac QL_bl + QQ_bc QL_al) / M_U;
  (b) RRRR from the hypercharge-4/3 triplets of the (6,1,3), structure (u^c u^c)(d^c e^c); for an antisymmetric 3 x 3
      Yukawa matrix this is the SAME operator as the parent's hypercharge-1/3 term (asserted), with coefficient 4 next
      to the parent's 2 = (sqrt 2)^2 (reproduced). One weight therefore multiplies R120e = 3 R120(parent), which is the
      exact image of two independent weights of modulus <= lam.
Revision 4 (after the hostile audit of revision 3): the parent's LLLL dressing contains the charged wino only. For
degenerate sfermions the complete SU(2) gaugino dressing sum_A T^A x T^A adds the NEUTRAL wino with relative coefficient
exactly -1 (derive_wino_dressing, Gate 2: brute-force component computation, with the bino and gluino cancellations as
controls): with C symmetrised in (a, b) and D_abcl = C_abcl - C_acbl,

    charged only (parent):  sum_ab D_ab0l V_ai V_bj,          complete:  sum_ab (D_ab0l - D_0abl) V_ai V_bj.

The parent's formula (one common S term for both hadronic structures) cannot represent the neutral term for any input
tensor (the charged functional has no (a, 0) component), so d5_complete below is a transcription of the parent routine
with the LLLL contraction replaced by wino_F; with the neutral term off and the parent's hadronic assignment it is
asserted to reproduce the parent. The
neutral term is suppressed by small up-type Yukawas in minimal SU(5) (which is why the parent's SU(5) calibration does
not see it) but is O(1) for the 120_H tensor and for FREE points with large c_u; it does not contribute to p -> pi nu.
The robust gate uses the complete dressing. The C42 nominal gate (parent dressing, nominal weights) is KEPT as an
additional requirement so that the result stays nested in the audited C42 search; this is conservative (it can only
raise the robust minimum) and the JSON records at every optimum whether it is the binding clause.

Revision 5 (after the hostile audit of revision 4): in the parent's LLLL K amplitude the two chiral-Lagrangian factors
are attached to the wrong structures. With F01 ~ (u d)(s nu) and F10 ~ (u s)(d nu) (identified in derive_wino_dressing),
the literature assignment is

    <K+|(u s) d|p> ~ (2 m_p / 3 m_B) D = k_us_d  (~0.44),      <K+|(u d) s|p> ~ 1 + (m_p / 3 m_B)(D + 3F) = k_ud_s  (~1.60)

(e.g. Nath, Fileviez Perez, Phys. Rept. 441 (2007) 191; Aoki et al., Phys. Rev. D 96 (2017) 014506, App. A), which is
also what the parent's own RRRR part uses ((u^c d^c)(s nu) carries the large factor). The parent has
k_us_d F01 + k_ud_s F10; d5_complete uses k_ud_s F01 + k_us_d F10. For (a, b)-symmetric SU(5)-like tensors with the
charged wino only, F01 and F10 share their dominant term, so the parent's SU(5) calibration changes by < 2% and does
not detect the swap; with the neutral wino and the antisymmetric 120_H tensor it is an O(1) effect. The parent routine
itself is NOT modified here: its published lifetimes inherit both defects (see gate1 in the JSON for the size at the
published 420 TeV point) and must be corrected separately.

Revision 6 (2026-12-04, after the correction of the parent routine to v1.3.1): the hostile audit of the parent found
that the v1.3.0 rates (and the revision-5 transcription d5_complete) were not invariant under rephasing of the mass
eigenvectors. The parent's corrected routine (phase_convention="covariant": conj(V) in the contractions and the RRRR
amplitude complex-conjugated, because the higgsino-dressed RRRR operator enters the four-fermion Lagrangian through
the hermitian conjugate, i.e. with conj(C5R)) is now the ONLY implementation of the robust gate: d5_complete delegates
to d5mod.compute_full_d5_proton_decay / d5mod.d5_amplitudes, and wino_F is d5mod.wino_F. Consequences:
  (a) the amplitude is LINEAR in C5L and ANTILINEAR in C5R, so with a common holomorphic weight w10 multiplying both
      L10 and R10 the rate is no longer a Hermitian form in w (the common phase of the weights, equivalently the phase
      of mu M_2, is physical). It is a Hermitian form in the SIX-vector
          u = (w10, wL126, conj(wR126), conj(wR120), wL120, conj(w10)),
      and it is invariant under u -> e^{i phi} u. Any point of the six-torus can be rotated by such a phase to
      u_5 = conj(u_0), so the maximum over the six-torus equals the maximum over the five complex weights w on the
      polydisc; it contains both signs of mu (mu -> -mu is u_2, u_3, u_5 -> -u_2, -u_3, -u_5; asserted against a
      direct evaluation with the sign of mu flipped) and any relative phase between the wino and higgsino dressings.
      The unresolved relative LLLL/RRRR sign of the parent (its open item) is therefore covered by the worst case;
  (b) the nominal point is quoted for BOTH signs of mu, u = (1, 1, +-1, +-1/3, 0, +-1), and the shorter lifetime is
      reported (asserted equal to d5mod.compute_full_d5_proton_decay_worse_mu_sign);
  (c) the forms are built from the amplitudes of the six unit weights (d5mod.d5_amplitudes) and are asserted to
      reproduce directly evaluated rates on random complex u;
  (d) the legacy (v1.3.0, charged wino, swapped factors, old phase convention) routine is still called through the
      pinned C42 audit module, for the regression checks and for the C42 nominal clause only. That clause is kept so
      that the search stays nested in the audited C42 search ("robust-safe C42 optimum = robust optimum"); it uses
      superseded physics, can only raise the minima, and the JSON records where it binds.

The gate uses FIVE effective complex weights (six torus phases, see revision 6 above),

    C5L = w10 L10 + wL126 L126 + wL120 L120,      C5R = w10 R10 + wR126 R126 + wR120 R120e,
    w = (w10, wL126, wR126, wR120, wL120);   the parent's nominal point is w = (1, 1, 1, 1/3, 0), mu of either sign.

Statement proved and used here (Gates 2/3). Every channel rate Gamma = 1 / tau is a sum of |amplitude|^2 with
amplitudes linear in (C5L, conj(C5R)), hence an exact Hermitian positive-semidefinite quadratic form  Gamma_c(u) =
u^dagger Q_c u,  u in C^6. A convex function attains its maximum over the polydisc |u_a| <= lam on the torus, so

    Gamma_c^worst(lam) = lam^2 * max over five relative phases of  u^dagger Q_c u,   |u_a| = 1.

ROBUST GATE (lam): tau_c^worst(lam) >= Super-K limit for c = (p -> K+ nubar), (p -> pi+ nubar) with the complete wino
dressing, plus the C42 nominal gate (parent dressing; includes the d=6 limit on p -> e+ pi0, independent of the triplets). SCOPE: lam bounds the modulus of the five EFFECTIVE weights
(each is M_U times an inverse-mass combination of the triplets feeding that structure, in units of the Clebsch
normalisation stated above). For a single triplet per structure lam = 1 means "at or above M_U"; with several triplets
per structure it is a bound on their summed contribution, NOT on each mass. The 126bar_H weights are themselves
mixing entries (the mass partners of its triplets sit in 126_H, which does not couple to matter). The robust gate
implies the nominal one by construction, so robust minima can only be higher than the C42 minima. The revision-1,
revision-2 and revision-3 worst cases (all with the parent's charged-wino dressing) are still reported for the C42
points.

What this does NOT cover (stated limits of the result):
  - triplet MIXING between different irreps: off-diagonal entries of M_T^{-1} generate cross terms (Y_a QQ)(Y_b QL),
    a != b (for example the QQ triplet of 120_H with the QL triplet of the (10bar,3,1) of 126bar_H, and RRRR cross
    terms such as (A u^c u^c)(F d^c e^c) or (H u^c e^c)(F u^c d^c)), which are not in the parent routine and are not
    derived here. The doublet mixing needed by the fit generically implies O(1) triplet
    mixing, so "robust" means robust against the DIAGONAL weights only. This stays OPEN;
  - the sfermion spectrum (degenerate, which is what makes the neutral-wino coefficient -1 and cancels bino and
    gluino), loop functions, hadronic matrix elements and long/short-distance factors are those of the parent; the
    C42 nominal lifetimes themselves (parent dressing) are NOT corrected here: the complete dressing with the
    literature hadronic assignment changes them by factors up to ~10-100 (the parent's published 420 TeV benchmark
    drops below the Super-K K+ nu limit, see gate1 in the JSON), which must be propagated to the parent separately;
  - d=5 charged-lepton channels (K0 mu+, pi0 mu+) are not gated (the audit of revision 4 estimated tau / limit >= 3e3
    at the restricted optima and ~2-3 at one FREE optimum from LLLL alone);
  - all minima are search upper bounds: where the C42 nominal-gate optimum is already robust-safe it is the robust
    optimum (robust => nominal; conditional on the C42 minimum being global); otherwise SLSQP with exact Koide
    constraints and the robust inequality constraints is started from every reported C42 point of the model and of its
    sub-models (all four data sets), the seed archive, their lepton-CP mirrors (the 24 best after a cheap pre-ranking),
    and perturbations of the four leaders; in addition a continuation in lam (12 steps from the largest lam at which
    the start is safe) is run from the reported gated points, from the best point so far and from the optimum of the
    previous lam (failed continuation steps are counted in the JSON). The problem is stiff: in revision 1 the seed
    polish alone missed an optimum that the continuation found, so both values are stored. Models: FREE, c_u=c_nu=0,
    c_nu=0, c_u=0 at lam = 1; FREE and c_u=c_nu=0 at lam = 2.

Tiers: the three-state rule of the C42 audit (aud.tier_state) against the robust FREE minimum of the same data set:
NOT_REJECTED needs the worst-case p (FREE chi^2 = 0) > 0.05 and is constructive (a robust-safe point is exhibited);
where tier_state would say REJECTED_BY_SEARCH (indicative Wilks p < 0.05 or a hard criterion) this script reports
NO_ACCEPTABLE_POINT_FOUND_BY_SEARCH, because its minima are upper bounds of a stiff search and an upper bound cannot
establish a rejection (in particular at lam = 2, where the first-stage search is visibly loose); otherwise
INCONCLUSIVE. Decisions use unrounded p-values and unrounded delta_CP pulls. After the per-data-set search, a
multi-round cross-seeding stage (including same-model cross-data-set seeds, lepton-CP mirrors, and Koide-restoring
continuation across benchmarks) starts every model from the optima of the model itself and of its sub-models in all
data sets, followed by unconditional per-data-set nesting.

Conventions: identical to verify_120H_up_bidoublet_tie_reduction_audit.py (parity-Hermitian texture, 14 fit
variables, two exact Koide-Brannen constraints, 18 observables, NuFIT 6.0 delta_CP as two-sided Gaussian, benchmarks
PGM-MinK 400 TeV and PGM-NUHM1 420 TeV). Gamma is in 1/yr, limits are pk.SK_TAU_*_MIN_YR. Clifford conventions of the
derivation: Gamma_{2k} = a_k + a_k^dagger, Gamma_{2k+1} = -i (a_k - a_k^dagger) (Jordan-Wigner, k = 0..4; 0-2 colour,
3-4 weak), B = product of the odd Gammas, 16 = even-occupation states, Y = -(N0+N1+N2)/3 + (N3+N4)/2; 120_H components
Phi_ijk (i<j<k) are unit-normalised real fields; Yukawas are normalised to the unit-normalised H_d of 10_H and of the
(1,2,2) of 120_H on d_L d^c (the parent's convention: its fac_d120 requires the (15,2,2) element to be 1/sqrt(3) of the
(1,2,2) one, asserted). Operator components: O_L = eps_{abc}^{colour} eps_{mn} eps_{pq} Q^{am} Q^{bn} Q^{cp} L^q and
O_R = eps^{colour} u^c e^c u^c d^c; polynomials are compared after full symmetrisation over the four commuting
superfield slots.

Gate 1: (i) exact literature identity: in minimal SU(5) the LLLL coefficient is 1/2 of the RRRR one in these operator
        normalisations, W_5 = (1/2M) Y10 Y5 (QQ)(QL) + (1/M) Y10 Y5 (u^c e^c)(u^c d^c) (Hisano, Murayama, Yanagida,
        Nucl. Phys. B402 (1993) 46; Goto, Nihei, Phys. Rev. D59 (1999) 115009) - reproduced by the Clifford derivation
        for 10_H; (ii) exact Georgi-Jarlskog -3 (inherited, re-executed); (iii) regressions: the parent's published
        tau(p -> K nu), the parent's SU(5) calibration run, the C42 audit's chi^2 and triplet-scan numbers at its
        reported points, and the audited three-weight routine at w = LOCK3 w3.
(Revision 6: items below that mention the parent dressing refer to the pinned legacy v1.3.0 routine; the quadratic
form of the robust gate is the 6 x 6 form in u.)
Gate 2: derive_120_triplet_structure (coefficients 2, 4, 4; zero fit residuals; redundancy checks of the dressing);
        derive_wino_dressing (charged and neutral wino from sum_A T^A x T^A on a random non-symmetric tensor; bino and
        gluino cancel; the complete dressing is invariant under ALL 57 operator redundancies, the parent's is not);
        Q_c extracted from 25 evaluations per channel; exactness of the quadratic form on random complex weights;
        the coefficient tensors of the transcribed Yukawa block reproduce the captured L10 and R120 of the parent.
Gate 3: Q_c Hermitian PSD; overall-phase invariance; lam^2 scaling; the worst case bounds every scanned real weight of
        the C42 audit with |x| <= 1 and both signs, a random torus sample and an offset brute-force phase grid, and
        carries a dual certificate of global optimality (diag(d) - Q >= 0 with d_a = Re(conj(w_a) (Q w)_a)); five-weight
        worst case >= revision-2 worst case >= revision-1 worst case >= nominal (within each dressing); with the
        parent routine is called for all parent-dressing quantities, and d5_complete(neutral=False,
        parent_hadronic=True) reproduces it on a random symmetric tensor and at every C42 point (asserted); robust
        minimum >= nominal minimum of the C42 audit (asserted).

Output: data/c42_triplet_robust_proton_gate_audit.json.  NATURE_LEVEL_CLOSURE = false.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist

SCRIPT_DIR = Path(__file__).resolve().parent
P30_DATA = SCRIPT_DIR.parent / "data"
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import verify_120H_up_bidoublet_tie_reduction_audit as aud  # noqa: E402
import verify_complete_d5_proton_decay_multitriplet_LLLL_RRRR as d5mod  # noqa: E402

pk = aud.pk
NAMES = aud.NAMES
N_OBS = aud.N_OBS
CHANNELS = (("tau_K_total_yr", "K"), ("tau_pi_total_yr", "pi"))
MARGIN_MIN = 1.0e-6          # dex; polished points keep log10(tau_worst / limit) >= this
N_W = 6                      # robust gate: u = (w10, wL126, conj wR126, conj wR120, wL120, conj w10) (revision 6)
N_WL = 5                     # legacy (v1.3.0 routine) holomorphic weights (w10, wL126, wR126, wR120, wL120)
C_L120 = 4.0                 # LLLL coefficient of the (6,3,1) triplets of 120_H relative to 10_H (derived and asserted in Gate 2)
R120_SUM_OVER_PARENT = 3.0   # (2 [Y=1/3, parent] + 4 [Y=4/3]) / 2: RRRR of 120_H with both triplet species (Gate 2)
PHASE_GRID = {3: 24, 4: 24, 5: 12, 6: 8}     # phase-grid points per relative phase for n weights, followed by exact coordinate ascent
N_ASCENT_STARTS = 8          # best grid points refined
_GRIDS: dict = {}


def _grid(n: int) -> np.ndarray:
    if n not in _GRIDS:
        ph = np.linspace(0.0, 2.0 * math.pi, PHASE_GRID[n], endpoint=False)
        mesh = np.stack(np.meshgrid(*([ph] * (n - 1)), indexing="ij"), axis=-1).reshape(-1, n - 1)
        _GRIDS[n] = np.concatenate([np.ones((mesh.shape[0], 1), dtype=complex), np.exp(1j * mesh)], axis=1)
    return _GRIDS[n]


# audited three-weight routine (w10, w126, w120) and the revision-2 gate (w10, wL126, wR126, w120) as sub-cases
LOCK3 = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0 / R120_SUM_OVER_PARENT], [0.0, 0.0, 0.0]])
LOCK4 = np.array([[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0 / R120_SUM_OVER_PARENT],
                  [0.0, 0.0, 0.0, 0.0]])
W_NOMINAL = LOCK3 @ np.ones(3)          # the parent's point (1, 1, 1, 1/3, 0) (legacy five-weight space)
# robust six-vector u: nominal point for mu M_wino of the benchmark sign (+1) and for the opposite sign of mu (-1)
U_NOMINAL = {+1: np.array([1.0, 1.0, 1.0, 1.0 / R120_SUM_OVER_PARENT, 0.0, 1.0]),
             -1: np.array([1.0, 1.0, -1.0, -1.0 / R120_SUM_OVER_PARENT, 0.0, -1.0])}
U_ALL_ONE = {+1: np.array([1.0, 1.0, 1.0, 1.0, 1.0, 1.0]), -1: np.array([1.0, 1.0, -1.0, -1.0, 1.0, -1.0])}
MU_FLIP = np.array([1.0, 1.0, -1.0, -1.0, 1.0, -1.0])       # action of mu -> -mu on u
# parent operator content only (no LLLL of 120_H, RRRR of 120_H at the parent's weight 1/3), all phases free
SUB_PARENT_CONTENT = np.zeros((N_W, 5))
for _k, (_i, _c) in enumerate(((0, 1.0), (1, 1.0), (2, 1.0), (3, 1.0 / R120_SUM_OVER_PARENT), (5, 1.0))):
    SUB_PARENT_CONTENT[_i, _k] = _c
HBAR_GEV_S, SEC_PER_YR = 6.582119569e-25, 3.15576e7
D5_MODE_KEYS = ("wino_dressing", "hadronic_assignment", "phase_convention", "neutral", "parent_hadronic", "covariant")
MODELS = {                   # name -> atoms of the C42 audit
    "FREE": frozenset(),
    "c_nu=0 & c_u=0": frozenset({"c_u=0", "c_nu=0"}),
    "c_nu=0": frozenset({"c_nu=0"}),
    "c_u=0": frozenset({"c_u=0"}),
}
LAMBDAS = (1.0, 2.0)
LAM2_MODELS = ("FREE", "c_nu=0 & c_u=0")     # lam = 2 is run for these two models only
N_POLISH_SEEDS = 24                             # seeds polished per model after a cheap pre-ranking


def derive_120_triplet_structure() -> dict:
    """Gate 1/2: explicit Clifford derivation of the d=5 operators generated by a degenerate 10_H and a degenerate 120_H
    (conventions in the module docstring). Returns the coefficients relative to 10_H and asserts
      - the SU(5) literature identity LLLL : RRRR = 1/2 for 10_H,
      - the parent's RRRR Clebsch (sqrt 2)^2 = 2 of 120_H for the hypercharge-1/3 exchange,
      - the two pieces missing in the parent: RRRR coefficient 4 from hypercharge 4/3 (same operator) and LLLL
        coefficient 4 with the structure QQ_ac QL_bl (the structure QQ_ab QL_cl vanishes identically),
      - (15,2,2) : (1,2,2) doublet element = 1/sqrt(3) on quarks (the parent's fac_d120),
      - the redundancy properties of the parent's dressing used to feed the LLLL tensor."""
    I2, sz = np.eye(2, dtype=complex), np.diag([1.0, -1.0]).astype(complex)
    dn = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=complex)

    def kr(ms):
        r = ms[0]
        for m_ in ms[1:]:
            r = np.kron(r, m_)
        return r

    def mm(X, Y):
        return np.einsum("ij,jk->ik", X, Y)

    a = [kr([sz] * k + [dn] + [I2] * (4 - k)) for k in range(5)]
    ad = [kr([sz] * k + [dn.T] + [I2] * (4 - k)) for k in range(5)]
    G = []
    for k in range(5):
        G += [a[k] + ad[k], -1j * (a[k] - ad[k])]
    for i in range(10):
        for j in range(10):
            assert np.array_equal(mm(G[i], G[j]) + mm(G[j], G[i]), 2.0 * (i == j) * np.eye(32))
    P = [i for i in range(32) if bin(i).count("1") % 2 == 0]            # the 16: even occupation

    def idx(bits):
        return P.index(sum(v << (4 - k) for k, v in enumerate(bits)))

    B = np.eye(32, dtype=complex)
    for k in (1, 3, 5, 7, 9):
        B = mm(B, G[k])
    for i in range(10):                                                  # B Sigma_ij + Sigma_ij^T B = 0: psi^T B psi invariant
        for j in range(i):
            Sg = 0.25 * (mm(G[i], G[j]) - mm(G[j], G[i]))
            assert np.array_equal(mm(Sg.T, B) + mm(B, Sg), np.zeros((32, 32)))
    col, acol = [(1, 0, 0), (0, 1, 0), (0, 0, 1)], [(0, 1, 1), (1, 0, 1), (1, 1, 0)]
    Q = [[idx(c + w) for w in ((1, 0), (0, 1))] for c in col]            # Q[colour][u, d]
    L = [idx((1, 1, 1) + w) for w in ((1, 0), (0, 1))]
    uc, dc, ec = [idx(c + (0, 0)) for c in acol], [idx(c + (1, 1)) for c in acol], idx((0, 0, 0, 1, 1))

    def forms(k):
        out_ = {}
        for c in itertools.combinations(range(10), k):
            M = B
            for i in c:
                M = mm(M, G[i])
            out_[c] = M[np.ix_(P, P)]
        return out_

    F10, F120 = forms(1), forms(3)
    assert all(np.array_equal(M, M.T) for M in F10.values()) and all(np.array_equal(M, -M.T) for M in F120.values())
    d_el = (Q[0][1], dc[0])                                              # d_L d^c element of one colour
    k10 = math.sqrt(sum(abs(F10[(m_,)][d_el]) ** 2 for m_ in range(6, 10)))
    k1 = math.sqrt(sum(abs(M[d_el]) ** 2 for c, M in F120.items() if min(c) >= 6))
    k15 = math.sqrt(sum(abs(sum(F120[(2 * p, 2 * p + 1, m_)][d_el] for p in range(3)) / math.sqrt(3.0)) ** 2 for m_ in range(6, 10)))
    assert abs(k1 / k10 - 1.0) < 1.0e-12 and abs(k15 / k1 - 1.0 / math.sqrt(3.0)) < 1.0e-12, (k10, k1, k15)

    eps3 = np.zeros((3, 3, 3))
    for p in itertools.permutations(range(3)):
        eps3[p] = round(float(np.linalg.det(np.eye(3)[list(p)])))
    eps2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
    compL = [Q[c][m_] for c in range(3) for m_ in range(2)] + L         # 6 quark-doublet states + 2 lepton-doublet states
    oL = np.zeros((8,) * 4)
    for al, be, ga in itertools.permutations(range(3)):
        for m_, n_, p_, q_ in itertools.product(range(2), repeat=4):
            oL[2 * al + m_, 2 * be + n_, 2 * ga + p_, 6 + q_] += eps3[al, be, ga] * eps2[m_, n_] * eps2[p_, q_]
    compR = uc + dc + [ec]
    oR = np.zeros((7,) * 4)                                              # slots u^c_a e^c_b u^c_c d^c_d
    for al, be, ga in itertools.permutations(range(3)):
        oR[al, 6, be, 3 + ga] += eps3[al, be, ga]

    def symm(X):
        return sum(np.transpose(X, p) for p in itertools.permutations(range(4)))

    def sector(kinds, want):                                             # monomials with the wanted multiset of field kinds
        kind = np.repeat(np.array(kinds), 3)
        n = kind.size
        it = np.indices((n,) * 4).reshape(4, -1)
        return np.all(np.sort(kind[it], axis=0) == np.sort(np.array(want))[:, None], axis=0).reshape((n,) * 4)

    maskL, maskR = sector([0] * 6 + [1] * 2, [0, 0, 0, 1]), sector([0] * 3 + [1] * 3 + [2], [0, 0, 1, 2])
    rng = np.random.default_rng(7)
    S = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    S = S + S.T
    A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    A = A - A.T

    def quartic(Fm, comps, pair_kinds=None, kind_of=None):
        T4 = np.zeros((len(comps),) * 4, dtype=complex)
        for M in Fm.values():
            Ms = M[np.ix_(comps, comps)]
            T4 += np.einsum("ij,kl->ijkl", Ms, Ms)
        if pair_kinds is not None:                                       # keep one exchange channel (unordered pair kinds)
            keep = np.zeros(T4.shape, dtype=bool)
            for i, j, k, l in itertools.product(range(len(comps)), repeat=4):
                p1, p2 = "".join(sorted(kind_of[i] + kind_of[j])), "".join(sorted(kind_of[k] + kind_of[l]))
                keep[i, j, k, l] = {p1, p2} == set(pair_kinds)
            T4 = T4 * keep
        return T4

    def coefficient(T4, Y, o, C, mask, knorm):
        n = T4.shape[0]
        W = symm(np.einsum("ijkl,ab,cd->iajbkcld", T4, Y, Y).reshape((3 * n,) * 4)) * mask
        T = symm(np.einsum("ijkl,abcd->iajbkcld", o, C).reshape((3 * n,) * 4)) * mask
        nW, nT = float(np.linalg.norm(W)), float(np.linalg.norm(T))
        if nT < 1.0e-12:
            return None, nW
        kappa = np.vdot(T, W) / np.vdot(T, T)
        return complex(kappa) / knorm ** 2, float(np.linalg.norm(W - kappa * T)) / max(nW, 1.0e-300)

    kindR = ["u"] * 3 + ["d"] * 3 + ["e"]
    ab_cl, ac_bl = "ab,cl->abcl", "ac,bl->abcl"
    c10L, r10L = coefficient(quartic(F10, compL), S, oL, np.einsum(ab_cl, S, S), maskL, k10)
    c10R, r10R = coefficient(quartic(F10, compR), S, oR, np.einsum(ab_cl, S, S), maskR, k10)
    c120R13, rR13 = coefficient(quartic(F120, compR, ("eu", "du"), kindR), A, oR, np.einsum(ab_cl, A, A), maskR, k1)
    c120R43, rR43 = coefficient(quartic(F120, compR, ("uu", "de"), kindR), A, oR, np.einsum(ab_cl, A, A), maskR, k1)
    c120Rall, rRall = coefficient(quartic(F120, compR), A, oR, np.einsum(ab_cl, A, A), maskR, k1)
    c120L, rL = coefficient(quartic(F120, compL), A, oL, np.einsum(ac_bl, A, A), maskL, k1)
    none_ab, norm_w = coefficient(quartic(F120, compL), A, oL, np.einsum(ab_cl, A, A), maskL, k1)
    c10R43, _ = coefficient(quartic(F10, compR, ("uu", "de"), kindR), S, oR, np.einsum(ab_cl, S, S), maskR, k10)
    resid = max(r10L, r10R, rR13, rR43, rRall, rL)
    assert resid < 1.0e-12, resid
    assert none_ab is None and norm_w > 1.0                              # QQ_ab QL_cl with antisymmetric QQ is the zero operator
    assert abs(c10R43) < 1.0e-12                                         # 10_H has no hypercharge-4/3 exchange
    # Gate 1 (literature): minimal SU(5), LLLL coefficient = 1/2 of the RRRR coefficient
    su5 = c10L / c10R
    assert abs(su5 - 0.5) < 1.0e-12, su5
    rat_R13, rat_R43, rat_Rall, rat_L = abs(c120R13 / c10R), abs(c120R43 / c10R), abs(c120Rall / c10R), abs(c120L / c10L)
    assert abs(rat_R13 - 2.0) < 1.0e-12, rat_R13                         # the parent's (sqrt 2)^2
    assert abs(rat_R43 - 4.0) < 1.0e-12 and abs(rat_Rall - 6.0) < 1.0e-12, (rat_R43, rat_Rall)
    assert abs(c120R13 / c10R - 2.0 * (c120R43 / c10R) / 4.0) < 1.0e-12  # same sign: the two RRRR pieces add
    assert abs(rat_Rall / rat_R13 - R120_SUM_OVER_PARENT) < 1.0e-12
    assert abs(rat_L - C_L120) < 1.0e-12, rat_L

    # redundancies of the LLLL operator basis and the parent's dressing
    cols = []
    for ix in itertools.product(range(3), repeat=4):
        C = np.zeros((3,) * 4)
        C[ix] = 1.0
        cols.append((symm(np.einsum("ijkl,abcd->iajbkcld", oL, C).reshape((24,) * 4)) * maskL).reshape(-1))
    Mmap = np.array(cols).T
    gram = np.einsum("ni,nj->ij", Mmap, Mmap)
    w_, V_ = np.linalg.eigh(gram)
    null = V_[:, w_ < 1.0e-9 * w_[-1]]
    assert null.shape[1] == 81 - 24                                      # 24 = 8 (mixed flavour symmetry of QQQ) x 3 leptons

    def outside_null(T):
        t = T.reshape(-1)
        return float(np.linalg.norm(t - np.einsum("ij,j->i", null, np.einsum("ji,j->i", null, t))))

    T_as = rng.normal(size=(3,) * 4)
    T_as = T_as - np.transpose(T_as, (1, 0, 2, 3))
    T_aaa = np.zeros((3,) * 4)
    T_aaa[1, 1, 1, 2] = 1.0
    assert outside_null(T_as) < 1.0e-10 * float(np.linalg.norm(T_as)) and outside_null(T_aaa) < 1.0e-10
    fam = []                                                             # tensors the parent dressing is used on
    for a_, b_, c_, l_ in itertools.product(range(3), repeat=4):
        if a_ <= b_ and not a_ == b_ == c_:
            T = np.zeros((3,) * 4)
            T[a_, b_, c_, l_] = T[b_, a_, c_, l_] = 1.0
            fam.append(T.reshape(-1) / np.linalg.norm(T))
    Fam = np.array(fam).T
    _, sv, vh = np.linalg.svd(np.concatenate([Fam, -null], axis=1))
    ker = vh[int(np.sum(sv > 1.0e-10)):].T
    inter = np.einsum("ij,jk->ik", Fam, ker[:Fam.shape[1]])
    inter = inter[:, np.linalg.norm(inter, axis=0) > 1.0e-8]
    assert Fam.shape[1] - np.linalg.matrix_rank(inter, tol=1.0e-8) == 24  # the family spans all 24 physical operators
    S2 = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    CL = np.einsum(ab_cl, S, S2)
    for a_ in range(3):
        CL[a_, a_, a_, :] = 0.0
    Uq, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    args = (Uq, 0.9, [1.0e-3, 2.0e-2, 0.5], 4.0e5, 1.0e3, 2.0e3)
    zero = np.zeros((3,) * 4, dtype=complex)
    with np.errstate(all="ignore"):
        base = aud.compute_full_d5_proton_decay(CL, zero, *args)
        dress = 0.0
        for k in range(inter.shape[1]):                                  # invariant under redundancies inside the family
            N = inter[:, k].reshape((3,) * 4) / np.linalg.norm(inter[:, k]) * np.linalg.norm(CL)
            alt = aud.compute_full_d5_proton_decay(CL + N, zero, *args)
            dress = max(dress, max(abs(alt[key] / base[key] - 1.0) for key, _ in CHANNELS))
        CR = np.einsum(ab_cl, S, S2)
        base_r = aud.compute_full_d5_proton_decay(zero, CR, *args)
        nullR_gap = 0.0
        colsR = []
        for ix in itertools.product(range(3), repeat=4):
            C = np.zeros((3,) * 4)
            C[ix] = 1.0
            colsR.append((symm(np.einsum("ijkl,abcd->iajbkcld", oR, C).reshape((21,) * 4)) * maskR).reshape(-1))
        MR = np.array(colsR).T
        wr_, Vr_ = np.linalg.eigh(np.einsum("ni,nj->ij", MR, MR))
        nullR = Vr_[:, wr_ < 1.0e-9 * wr_[-1]]
        for k in range(nullR.shape[1]):                                  # the RRRR dressing is invariant under ALL redundancies
            N = nullR[:, k].reshape((3,) * 4) * np.linalg.norm(CR)
            alt = aud.compute_full_d5_proton_decay(zero, CR + N, *args)
            nullR_gap = max(nullR_gap, max(abs(alt[key] / base_r[key] - 1.0) for key, _ in CHANNELS))
    assert dress < 1.0e-9 and nullR_gap < 1.0e-9, (dress, nullR_gap)
    with np.errstate(all="ignore"):                                      # complete wino dressing: invariant under ALL redundancies
        CLg = rng.normal(size=(3,) * 4) + 1j * rng.normal(size=(3,) * 4)
        base_f = d5_complete(CLg, zero, *args)
        base_c = aud.compute_full_d5_proton_decay(CLg, zero, *args)
        full_gap, parent_gap = 0.0, 0.0
        for k in range(null.shape[1]):
            N = null[:, k].reshape((3,) * 4) * np.linalg.norm(CLg)
            alt = d5_complete(CLg + N, zero, *args)
            full_gap = max(full_gap, max(abs(alt[key] / base_f[key] - 1.0) for key, _ in CHANNELS))
            alt_c = aud.compute_full_d5_proton_decay(CLg + N, zero, *args)
            parent_gap = max(parent_gap, max(abs(alt_c[key] / base_c[key] - 1.0) for key, _ in CHANNELS))
        par_s = aud.compute_full_d5_proton_decay(CL, CR, *args)          # transcription = parent on (a, b)-symmetric tensors
        own_s = d5_complete(CL, CR, *args, neutral=False, parent_hadronic=True, covariant=False)
        transcr = max(abs(own_s[key] / par_s[key] - 1.0) for key, _ in CHANNELS)
        # (revision 6: the parent's "charged_only" branch is the verbatim v1.3.0 contraction, valid for (a, b)-symmetric
        # tensors only, so the charged-only comparison uses the (a, b)-symmetrised tensor; the antisymmetric part is a redundancy)
        CLg_s = 0.5 * (CLg + np.transpose(CLg, (1, 0, 2, 3)))
        own_pi = d5_complete(CLg, CR, *args)["tau_pi_total_yr"] / d5_complete(CLg_s, CR, *args, neutral=False)["tau_pi_total_yr"]
        su5_cal = {}
        for nt_, ph_, lab_ in ((False, False, "hadronic_fix_only"), (True, True, "neutral_wino_only"), (True, False, "both")):
            su5_cal[lab_] = float(d5_complete(CL, CR, *args, neutral=nt_, parent_hadronic=ph_, covariant=False)["tau_K_total_yr"] / par_s["tau_K_total_yr"])
        su5_cal["both_and_covariant_phase_convention_v1p3p1"] = float(d5_complete(CL, CR, *args)["tau_K_total_yr"] / par_s["tau_K_total_yr"])
    assert full_gap < 1.0e-9 and parent_gap > 1.0e-3, (full_gap, parent_gap)
    assert transcr < 1.0e-12 and abs(own_pi - 1.0) < 1.0e-12, (transcr, own_pi)   # and the neutral wino drops out of p -> pi nu
    return {"conventions": "see module docstring",
            "gate1_literature_SU5_LLLL_over_RRRR_coefficient_of_10H": su5.real,
            "doublet_element_15_2_2_over_1_2_2_on_quarks": k15 / k1,
            "RRRR_120H_over_10H_hypercharge_1_3_exchange_parent_sqrt2_squared": rat_R13,
            "RRRR_120H_over_10H_hypercharge_4_3_exchange_NOT_IN_PARENT": rat_R43,
            "RRRR_120H_over_10H_degenerate_sum": rat_Rall,
            "LLLL_120H_over_10H_SU2L_triplet_exchange_structure_QQ_ac_QL_bl_NOT_IN_PARENT": rat_L,
            "LLLL_120H_structure_QQ_ab_QL_cl_is_the_zero_operator": True,
            "max_relative_fit_residual": resid,
            "n_independent_LLLL_operators": 24, "n_independent_RRRR_operators": int(81 - nullR.shape[1]),
            "ab_antisymmetric_and_aaa_components_are_redundant": True,
            "parent_LLLL_dressing_invariant_under_redundancies_within_ab_symmetric_tensors_max_rel_change": dress,
            "parent_RRRR_dressing_invariant_under_all_redundancies_max_rel_change": nullR_gap,
            "complete_wino_dressing_invariant_under_all_57_LLLL_redundancies_max_rel_change": full_gap,
            "d5_complete_with_neutral_off_and_parent_hadronic_assignment_vs_parent_routine_max_rel_difference": transcr,
            "tau_K_ratio_to_parent_on_a_random_symmetric_product_tensor": su5_cal,
            "parent_charged_wino_dressing_is_NOT_invariant_on_general_tensors_max_rel_change": parent_gap}


wino_F = d5mod.wino_F      # revision 6: the parent's (v1.3.1) contraction; F_ij^l = sum_ab (D_ab0l - [neutral] D_0abl) V_ai V_bj


def d5_complete(C5L, C5R, Vckm, yt: float, y_lep, M_sq: float, M_wino: float, mu_higgsino: float, M_sl: float = None,
                A_L: float = 1.25, A_S_L: float = 2.0, A_S_R: float = 2.0, alpha_2: float = 1.0 / 29.58, neutral: bool = True,
                parent_hadronic: bool = False, covariant: bool = True) -> dict:
    """Revision 6: thin wrapper of the parent's corrected routine d5mod.compute_full_d5_proton_decay (v1.3.1). Defaults =
    corrected physics: complete wino dressing, literature hadronic assignment (F01 ~ (u d)(s nu) carries k_ud_s, F10 ~
    (u s)(d nu) carries k_us_d), rephasing-covariant phase convention (conj(Vckm) in the contractions, RRRR amplitude
    conjugated). Input convention as in the parent: holomorphic tensors built with q = U* q_mass, Vckm = UuL^dag UdL.
    neutral=False, parent_hadronic=True, covariant=False is the published v1.3.0 routine (D5_LEGACY_PUBLISHED)."""
    pd = d5mod.compute_full_d5_proton_decay(
        C5L, C5R, Vckm, yt, y_lep, M_sq, M_wino, mu_higgsino, M_sl, A_L, A_S_L, A_S_R, alpha_2,
        wino_dressing="complete" if neutral else "charged_only",
        hadronic_assignment="legacy_swapped" if parent_hadronic else "literature",
        phase_convention="covariant" if covariant else "legacy_v1p3p0")
    return {"tau_K_total_yr": pd["tau_K_total_yr"], "tau_pi_total_yr": pd["tau_pi_total_yr"]}


def derive_wino_dressing() -> dict:
    """Gate 2: SU(2)_L gaugino dressing of a general LLLL operator C_abcl eps (Q_a Q_b)(Q_c L_l) for degenerate sfermions,
    by brute force in mass-basis components. Fields: u_a^x, d_i^x (Q_a = (u_a, V_ai d_i)), nu_l, e_l (24 components).
    The superpotential tensor W_IJKL is fully symmetric; a gaugino exchange between the scalars in slots (I, J) gives
    sum_A T^A_Ii T^A_Jj W_IJKL and leaves the spinor structure (psi_i psi_j)(psi_K psi_L). For u d s nu_l the three
    structures are reduced with the Fierz identity (u nu)(d s) = -(u d)(s nu) - (u s)(d nu) to the two used by the
    parent, X1 ~ (u d)(s nu) and X2 ~ (u s)(d nu). Asserted: charged wino (A = 1, 2) gives alpha * sum_ab D_ab0l V_ai V_bj
    (the parent's formula on (a, b)-symmetric tensors); neutral wino (A = 3) gives -alpha * sum_ab D_0abl V_ai V_bj with the
    SAME alpha; flavour-blind U(1) dressings (bino; gluino-like: equal weight on all quark pairs) cancel identically; the
    function wino_F used by d5_complete equals the brute-force result. (The relative sign between the two hadronic
    structures X1, X2 is the parent's convention and is not touched.)"""
    rng = np.random.default_rng(99)

    def rnd(shape):
        return rng.normal(size=shape) + 1j * rng.normal(size=shape)

    eps3 = np.zeros((3, 3, 3))
    for p in itertools.permutations(range(3)):
        eps3[p] = round(float(np.linalg.det(np.eye(3)[list(p)])))
    eps2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
    V, _ = np.linalg.qr(rnd((3, 3)))

    def iu(a, x):
        return 3 * a + x

    def idn(i, x):
        return 9 + 3 * i + x

    EQ = np.zeros((3, 3, 2, 24), dtype=complex)            # Q_a^{x m} in mass components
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
    sig = [np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]], dtype=complex), np.diag([1.0, -1.0]).astype(complex)]

    def mm3(X, Y, Z):
        return np.einsum("ij,jk,kl->il", X, Y, Z)

    T = [mm3(Eq.conj().T, np.kron(np.eye(9), sg / 2.0), Eq) + mm3(El.conj().T, np.kron(np.eye(3), sg / 2.0), El) for sg in sig]
    comm = np.einsum("ij,jk->ik", T[0], T[1]) - np.einsum("ij,jk->ik", T[1], T[0])
    assert float(np.max(np.abs(comm - 1j * T[2]))) < 1.0e-12                       # su(2) algebra in the mass basis
    bino = np.diag([1.0 / 6.0] * 18 + [-0.5] * 6).astype(complex)
    gluino_like = np.diag([1.0] * 18 + [0.0] * 6).astype(complex)

    def structures(C, gens):
        T0 = np.einsum("abcl,xyz,mn,pq,axmI,bynJ,czpK,lqL->IJKL", C, eps3, eps2, eps2, EQ, EQ, EQ, EL, optimize=True)
        W = sum(np.transpose(T0, p) for p in itertools.permutations(range(4)))
        Wp = sum(np.einsum("IJKL,Ii,Jj->ijKL", W, g, g, optimize=True) for g in gens)
        out_ = []
        for l in range(3):
            u, d, s_, n = iu(0, 0), idn(0, 1), idn(1, 2), 18 + l

            def c(a_, b_, c_, d_):
                return Wp[a_, b_, c_, d_] + Wp[c_, d_, a_, b_]

            c_ud_sn, c_us_dn, c_un_ds = c(u, d, s_, n), c(u, s_, d, n), c(u, n, d, s_)
            out_.append((c_ud_sn - c_un_ds, c_us_dn - c_un_ds))
        return out_

    worst = {"charged": 0.0, "neutral": 0.0, "complete_vs_wino_F": 0.0, "charged_vs_wino_F_neutral_off": 0.0, "bino": 0.0, "gluino_like": 0.0}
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
        for nm, g in (("bino", bino), ("gluino_like", gluino_like)):
            worst[nm] = max(worst[nm], max(abs(z) for pair in structures(C, [g]) for z in pair) / scale)
    assert all(v_ < 1.0e-10 for v_ in worst.values()), worst
    return {"neutral_over_charged_wino_coefficient": -1.0,
            "structure_map": "F01 (V_a0 V_b1) multiplies (u d)(s nu) [x1 = c_ud_sn - c_un_ds]; F10 (V_a1 V_b0) multiplies (u s)(d nu)",
            "statement": "complete = sum_ab (D_ab0l - D_0abl) V_ai V_bj, D_abcl = Cs_abcl - Cs_acbl (= wino_F, used by d5_complete)",
            "max_relative_residuals": worst}


class Robust(aud.Benchmark):
    """C42 benchmark with the triplet-robust proton-decay gate."""

    def y120_tensors(self, params: dict, L10: np.ndarray, R120: np.ndarray) -> np.ndarray:
        """LLLL tensor of 120_H (docstring item (a)): 2 (QQ_ac QL_bl + QQ_bc QL_al) / M_U with QQ, QL the 120_H Yukawa in the
        parent's bases. The Yukawa block below is transcribed from aud.Benchmark.d5_weighted (the parent builds these
        matrices but discards QQ, QL of 120_H); the transcription is asserted to reproduce the captured L10 and R120."""
        pt = self.pt
        H_t, F_t, A_t, r_t, s_t, ce_t, cu_t, cnu_t, Mu_t, Md_t, Me_t, _ = aud.p3c.build_ph16_matrices(params)
        tanb = self.tanb
        sb, cb = tanb / math.sqrt(1.0 + tanb ** 2), 1.0 / math.sqrt(1.0 + tanb ** 2)
        vu, vd = pk.V_HIGGS_NORM * sb, pk.V_HIGGS_NORM * cb
        hmax, fmax, amax = float(np.max(np.abs(H_t))), float(np.max(np.abs(F_t))), float(np.max(np.abs(A_t)))
        fac_d120 = math.sqrt(((3.0 + ce_t) ** 2) + 3.0 * ((1.0 - ce_t) ** 2)) / 4.0
        fac_u120 = math.sqrt(((3.0 * cu_t + cnu_t) ** 2) + 3.0 * ((cu_t - cnu_t) ** 2)) / 4.0
        md_arr = np.array([hmax, fmax, amax * fac_d120])
        mu_arr = np.array([abs(r_t) * hmax, abs(r_t * s_t) * fmax, abs(r_t) * amax * fac_u120])
        mmr = aud.mm_rect
        with np.errstate(all="ignore"):
            y_base = np.maximum(md_arr / vd, mu_arr / vu)
            y_safe = np.where(y_base > 0.0, y_base, 1.0)
            scale = math.sqrt(max(1.0, float(np.sum((mu_arr / (vu * y_safe)) ** 2)) / 0.995, float(np.sum((md_arr / (vd * y_safe)) ** 2)) / 0.995))
            Vd_opt = md_arr / (vd * y_safe * scale)
            Y10_t = H_t.astype(complex) / (vd * Vd_opt[0])
            Y120_t = (1j * A_t) * (fac_d120 / (vd * Vd_opt[2])) if Vd_opt[2] > 1.0e-15 else np.zeros((3, 3), complex)

            def lr(M):
                evals, U = np.linalg.eigh(M)
                order = np.argsort(np.abs(evals))
                evals, U = evals[order], U[:, order]
                return U.copy(), U * np.where(evals >= 0.0, 1.0, -1.0)[None, :]

            UuL, UuR = lr(Mu_t)
            _, UdR = lr(Md_t)
            UeL, UeR = lr(Me_t)

            def qq(Yg):
                return mmr(UuL.conj().T, mmr(Yg, UuL.conj()))

            def ql(Yg):
                return mmr(UuL.conj().T, mmr(Yg, UeL.conj()))

            MU = pt["MU_GeV"]
            chk_L10 = np.einsum("ab,cl->abcl", qq(Y10_t), ql(Y10_t)) / MU
            for a_ in range(3):
                chk_L10[a_, a_, a_, :] = 0.0
            chk_R120 = 2.0 * np.einsum("ab,cl->abcl", mmr(UuR.T, mmr(Y120_t, UeR)), mmr(UuR.T, mmr(Y120_t, UdR))) / MU
            QQ, QL = qq(Y120_t), ql(Y120_t)
            L120 = 0.5 * C_L120 * (np.einsum("ac,bl->abcl", QQ, QL) + np.einsum("bc,al->abcl", QQ, QL)) / MU
        tol = 1.0e-10
        assert float(np.max(np.abs(chk_L10 - L10))) <= tol * float(np.max(np.abs(L10))), "transcribed Yukawa block != parent (L10)"
        assert float(np.max(np.abs(chk_R120 - R120))) <= tol * max(float(np.max(np.abs(R120))), 1.0e-300), "transcribed block != parent (R120)"
        top = float(np.max(np.abs(L120)))
        for a_ in range(3):                                # QQ of 120_H is antisymmetric, so these vanish up to rounding
            assert float(np.max(np.abs(L120[a_, a_, a_, :]))) <= 1.0e-12 * max(top, 1.0e-300)
            L120[a_, a_, a_, :] = 0.0
        return L120

    def captured_tensors(self, params: dict) -> tuple:
        """Coefficient tensors (L10, R10), (L126, R126), (-, R120) captured from the AUDITED routine aud.Benchmark.d5_weighted
        (called with unit weights, its final call to compute_full_d5_proton_decay intercepted), plus the LLLL tensor of 120_H
        from y120_tensors and R120e = R120_SUM_OVER_PARENT * R120 (both derived in derive_120_triplet_structure).
        Returns (L10, L126, L120, R10, R126, R120e, args, kwargs, legacy_routine); args = (Vckm, yt, y_lep, M_sq, M_wino, mu)."""
        captured = []
        orig = aud.compute_full_d5_proton_decay

        def capture(C5L, C5R, *args, **kwargs):
            captured.append((np.array(C5L, dtype=complex), np.array(C5R, dtype=complex), args, kwargs))
            return {}

        aud.compute_full_d5_proton_decay = capture
        try:
            for e in np.eye(3):
                self.d5_weighted(params, e[0], e[1], e[2])
        finally:
            aud.compute_full_d5_proton_decay = orig
        assert len(captured) == 3
        (L10, R10, args, kwargs), (L126, R126, _, _), (L120_parent, R120, _, _) = captured
        assert float(np.max(np.abs(L120_parent))) == 0.0   # the parent routine has no LLLL part of 120_H
        assert len(args) == 6 and not any(k_ in kwargs for k_ in D5_MODE_KEYS)
        L120 = self.y120_tensors(params, L10, R120)
        return L10, L126, L120, R10, R126, R120_SUM_OVER_PARENT * R120, args, kwargs, orig

    @staticmethod
    def _c5(u, T) -> tuple:
        """(C5L, C5R) of the robust six-vector u = (w10, wL126, conj wR126, conj wR120, wL120, conj w10)."""
        L10, L126, L120, R10, R126, R120e = T
        return u[0] * L10 + u[1] * L126 + u[4] * L120, np.conj(u[5]) * R10 + np.conj(u[2]) * R126 + np.conj(u[3]) * R120e

    def split_rates(self, params: dict, mode: str = "robust", mu_sign: float = 1.0):
        """Returns rates(x) -> {channel: Gamma in 1/yr}.
        mode "robust" (corrected v1.3.1 routine) and "covariant_charged" (same, charged wino only): x = u in C^6,
            C5L = u0 L10 + u1 L126 + u4 L120,  C5R = conj(u5) R10 + conj(u2) R126 + conj(u3) R120e;
        mode "legacy" (the pinned v1.3.0 routine of the C42 audit) and "legacy_copy" (d5_complete with the three legacy
            switches): x = w in C^5 = (w10, wL126, wR126, wR120, wL120), C5R = w0 R10 + w2 R126 + w3 R120e.
        mu_sign = -1 flips the sign of the higgsino mass argument (robust modes; Gate 3)."""
        assert mode in ("robust", "covariant_charged", "legacy", "legacy_copy")
        *T, args, kwargs, orig = self.captured_tensors(params)
        L10, L126, L120, R10, R126, R120e = T
        args = tuple(args[:5]) + (mu_sign * args[5],)

        def rates(x) -> dict:
            with np.errstate(all="ignore"):
                if mode in ("robust", "covariant_charged"):
                    assert len(x) == N_W
                    C5L, C5R = self._c5(x, T)
                    pd = d5_complete(C5L, C5R, *args, **dict(kwargs, neutral=(mode == "robust")))
                else:
                    assert len(x) == N_WL and mu_sign == 1.0
                    C5L, C5R = x[0] * L10 + x[1] * L126 + x[4] * L120, x[0] * R10 + x[2] * R126 + x[3] * R120e
                    if mode == "legacy_copy":
                        pd = d5_complete(C5L, C5R, *args, **dict(kwargs, neutral=False, parent_hadronic=True, covariant=False))
                    else:
                        pd = orig(C5L, C5R, *args, **kwargs)
            return {tag: (0.0 if pd[key] is None else 1.0 / float(pd[key])) for key, tag in CHANNELS}

        return rates

    def rate_forms(self, params: dict, neutral: bool = True) -> dict:
        """Hermitian forms Q_c (1/yr). neutral=True (robust gate, revision 6): 6 x 6 forms in u, Gamma_c = u^dagger Q_c u,
        built from the amplitudes of the six unit vectors: A_l(u) = sum_j u_j a_{j,l} (LLLL linear in C5L, RRRR returned
        conjugated by the parent and C5R = conj(u) R, hence linear in u), Q_ij = kin * sum_l conj(a_il) a_jl; asserted in
        main() to reproduce directly evaluated rates. neutral=False: 5 x 5 forms of the legacy routine in w, from 25 rate
        evaluations (regression and revision-1/2/3 comparisons only)."""
        if neutral:
            *T, args, kwargs, _ = self.captured_tensors(params)
            aK, aP, kin = np.zeros((N_W, 3), dtype=complex), np.zeros((N_W, 3), dtype=complex), None
            with np.errstate(all="ignore"):
                for i, e_i in enumerate(np.eye(N_W)):
                    C5L, C5R = self._c5(e_i, T)
                    amp = d5mod.d5_amplitudes(C5L, C5R, *args, **kwargs)
                    aK[i] = np.array(amp["amp_K_L"]) + np.array(amp["amp_K_R"])
                    aP[i] = np.array(amp["amp_pi_L"]) + np.array(amp["amp_pi_R"])
                    kin = (amp["kin_K"], amp["kin_pi"])
                unit = SEC_PER_YR / HBAR_GEV_S
                out = {}
                for tag, a_, k_ in (("K", aK, kin[0]), ("pi", aP, kin[1])):
                    Q = unit * k_ * np.einsum("il,jl->ij", a_.conj(), a_)
                    out[tag] = 0.5 * (Q + Q.conj().T)
            for Q in out.values():
                if not np.all(np.isfinite(Q)):
                    raise ArithmeticError("non-finite rate form")
            return out
        e = np.eye(N_WL)
        rates = self.split_rates(params, "legacy")
        diag = [rates(e[i]) for i in range(N_WL)]
        out = {tag: np.zeros((N_WL, N_WL), dtype=complex) for _, tag in CHANNELS}
        for tag in out:
            for i in range(N_WL):
                out[tag][i, i] = diag[i][tag]
        for i in range(N_WL):
            for j in range(i + 1, N_WL):
                g_re = rates(e[i] + e[j])
                g_im = rates(e[i] + 1j * e[j])
                for tag in out:
                    re = 0.5 * (g_re[tag] - diag[i][tag] - diag[j][tag])
                    im = -0.5 * (g_im[tag] - diag[i][tag] - diag[j][tag])
                    out[tag][i, j] = re + 1j * im
                    out[tag][j, i] = re - 1j * im
        return out

    @staticmethod
    def worst_rate(Q: np.ndarray) -> tuple:
        """max over the torus |w_a| = 1 of w^dagger Q w for a Hermitian n x n form (n = 3, 4, 5, 6); returns (value, w).
        Grid maximum, then exact coordinate ascent from the best grid points: with the other phases fixed the optimum of
        one phase is w_a = c_a / |c_a|, c_a = sum_{b != a} Q_ab w_b, so every update is non-decreasing."""
        n = Q.shape[0]
        grid = _grid(n)
        vals = np.einsum("ki,ij,kj->k", grid.conj(), Q, grid).real
        order = np.argsort(vals)[::-1][:N_ASCENT_STARTS]
        off = Q - np.diag(np.diag(Q))
        best, best_w = -1.0, None
        for k in order:
            w = grid[k].copy()
            val = float(vals[k])
            for _ in range(500):
                for a_ in range(1, n):
                    c = off[a_] @ w
                    if abs(c) > 0.0:
                        w[a_] = c / abs(c)
                new = float((w.conj() @ Q @ w).real)
                done = new - val <= 1.0e-15 * abs(new)
                val = max(val, new)
                if done:
                    break
            if val > best:
                best, best_w = val, w
        return best, best_w

    @staticmethod
    def certificate(Q: np.ndarray, w: np.ndarray) -> float:
        """Dual certificate of global optimality of a torus point w: with d_a = Re(conj(w_a) (Q w)_a), diag(d) - Q >= 0
        implies z^dagger Q z <= sum_a d_a |z_a|^2 = sum_a d_a = w^dagger Q w on the whole torus. Returns the smallest
        eigenvalue of diag(d) - Q divided by trace(Q) (>= 0 up to rounding means certified)."""
        d = (w.conj() * np.einsum("ij,j->i", Q, w)).real
        return float(np.linalg.eigvalsh(np.diag(d) - Q)[0] / np.trace(Q).real)

    def robust_margins(self, v: dict, lam: float) -> np.ndarray:
        """[min(worst-case, nominal) log10(tau_K / limit), the same for pi, nominal log10(tau_{e pi0} / limit)]: worst case
        with the complete wino dressing; nominal = the C42 gate (parent dressing, nominal weights), kept as a clause."""
        ev = self.evaluate(v)
        if ev is None:
            return np.full(3, -50.0)
        try:
            forms = self.rate_forms(ev["params"])
            nominal = self.sk_margins(v)
        except (Warning, ArithmeticError, ValueError, np.linalg.LinAlgError):
            return np.full(3, -50.0)
        out = []
        for (_, tag), lim in zip(CHANNELS, (pk.SK_TAU_K_MIN_YR, pk.SK_TAU_PI_MIN_YR)):
            g = self.worst_rate(forms[tag])[0] * lam ** 2      # worst case over the six-torus (five weights, both signs of mu)
            if not math.isfinite(g) or g < 0.0:
                out.append(-50.0)
            elif g == 0.0:
                out.append(50.0)
            else:
                out.append(-math.log10(g * lim))
        return np.array([min(out[0], float(nominal[0])), min(out[1], float(nominal[1])), float(nominal[2])])

    def robust_pack(self, v: dict, dcp_spec, lam: float):
        r = self.pack(v, dcp_spec)
        if not isinstance(r, dict):
            return r
        m = self.robust_margins(v, lam)
        r["rm"] = [float(x) for x in m]
        r["rsafe"] = bool(np.all(m >= 0.0))
        return r

    def robust_polish(self, r: dict, fixed: dict, ties: dict, dcp_spec, lam: float):
        """SLSQP with the two Koide constraints exact and the three robust margins as inequality constraints."""
        free, full = self._free_and_full(fixed, ties)
        x0 = np.array([r["v"][n] for n in free], dtype=float)
        scale = np.where(np.abs(x0) > 0.0, np.abs(x0), 1.0e-3)

        def fun(u):
            ev = self.evaluate(full(u * scale))
            return 1.0e6 if ev is None else self.total(ev, dcp_spec)

        def con(u):
            ev = self.evaluate(full(u * scale))
            return np.array([1.0, 1.0]) if ev is None else 1.0e3 * np.array(self.koide_devs(ev))

        def attempt(margin: float):
            cons = [{"type": "eq", "fun": con},
                    {"type": "ineq", "fun": lambda u_: self.robust_margins(full(u_ * scale), lam) - margin}]
            # (evaluate() costs ~0.3 ms and robust_margins() a few ms, so the three callbacks are not cached)
            best = r if r.get("rsafe") else None
            u = x0 / scale
            for _ in range(4):
                try:
                    with np.errstate(all="ignore"):
                        res = minimize(fun, u, method="SLSQP", constraints=cons, options={"ftol": 1.0e-12, "maxiter": 200})
                except (Warning, ArithmeticError, ValueError, np.linalg.LinAlgError):
                    break
                cand = self.robust_pack(full(res.x * scale), dcp_spec, lam)
                if isinstance(cand, dict) and not cand["rsafe"]:
                    for step in (1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3):     # SLSQP meets inequalities only to its own tolerance
                        alt = self.robust_pack(full((res.x + step * (u - res.x)) * scale), dcp_spec, lam)
                        if isinstance(alt, dict) and alt["rsafe"]:
                            cand = alt
                            break
                if not isinstance(cand, dict) or not cand["rsafe"]:
                    break
                gain = float("inf") if best is None else best["tot"] - cand["tot"]
                if best is None or cand["tot"] < best["tot"]:
                    best, u = cand, res.x
                if gain < 1.0e-3:
                    break
            return best

        for margin in (MARGIN_MIN, 1.0e-4, 1.0e-3):                  # a marginally unsafe SLSQP end point is retried with a
            got = attempt(margin)                                     # slightly larger margin target (audit of revision 2)
            if got is not None:
                return got
        return None


_B: dict = {}


def _init(bench_data: dict) -> None:
    for name, d in bench_data.items():
        _B[name] = Robust(d)


def _task(task: tuple):
    bname, seed, fixed, ties, dcp_spec, lam = task
    bm = _B[bname]
    r = bm.robust_pack(seed, dcp_spec, lam)
    if not isinstance(r, dict):
        r = bm.staged_fit(seed, fixed, ties, dcp_spec)      # C42 penalty fit (gate-blind) to restore the Koide constraints
        if not isinstance(r, dict):
            return None, 0, 0
        r = bm.robust_pack(r["v"], dcp_spec, lam)
        if not isinstance(r, dict):
            return None, 0, 0
    return bm.robust_polish(r, fixed, ties, dcp_spec, lam), 1, 0


def _cont_task(task: tuple):
    """Continuation in the gate strength: from the largest lam at which the start point is robust-safe up to the target lam
    in 12 steps, polishing at every step (a failed step keeps the previous point). Cross-benchmark starts (400 TeV <-> 420 TeV)
    shift the Koide ratios by ~6.6e-6, so Koide feasibility is first restored locally inside the lam0-safe region. Returns
    (point_or_None, n_polish_calls, n_failed_continuation_steps)."""
    bname, v, fixed, ties, dcp_spec, lam = task
    bm = _B[bname]
    full_v = dict(v)
    for k_, t_ in fixed.items():
        full_v[k_] = t_
    if "c_nu" in ties:
        full_v["c_nu"] = ties["c_nu"][1] * full_v["c_u"]
    mm = bm.robust_margins(full_v, 1.0)
    if not np.all(np.isfinite(mm)) or mm[2] < 0.0:
        return None, 0, 1
    lam0 = min(lam, 0.999 * 10.0 ** (0.5 * float(min(mm[0], mm[1]))))
    if not math.isfinite(lam0) or lam0 <= 0.0:
        return None, 0, 1
    n_calls, n_fail = 0, 0
    cur = bm.robust_pack(full_v, dcp_spec, lam0)
    if not isinstance(cur, dict):
        n_calls += 1
        cur = bm.robust_polish({"v": full_v, "rsafe": False}, fixed, ties, dcp_spec, lam0)
        if not isinstance(cur, dict):
            return None, n_calls, 1
    res_fin = None
    if lam0 >= 0.98 * lam:
        fin = bm.robust_pack(cur["v"], dcp_spec, lam)
        if isinstance(fin, dict):
            n_calls += 1
            res_fin = bm.robust_polish(fin, fixed, ties, dcp_spec, lam)
    if res_fin is None:
        for lam_k in np.linspace(lam0, lam, 13)[1:]:
            start = bm.robust_pack(cur["v"], dcp_spec, float(lam_k))
            if not isinstance(start, dict):
                n_fail += 1
                continue
            n_calls += 1
            nxt = bm.robust_polish(start, fixed, ties, dcp_spec, float(lam_k))
            if nxt is not None:
                cur = nxt
            else:
                n_fail += 1
        fin = bm.robust_pack(cur["v"], dcp_spec, lam)
        if not isinstance(fin, dict):
            return None, n_calls, n_fail + 1
        n_calls += 1
        res_fin = bm.robust_polish(fin, fixed, ties, dcp_spec, lam)
    return res_fin, n_calls, n_fail + (1 if res_fin is None else 0)


def _cross_task(task: tuple):
    same_benchmark, inner = task
    return _task(inner) if same_benchmark else _cont_task(inner)


def main() -> None:
    t0 = time.time()
    out: dict = {"suite": "C42_triplet_robust_proton_gate_StageA_rev6", "NATURE_LEVEL_CLOSURE": False}
    kb = pk.koide_brannen_pole_and_msbar_ratios()
    with open(P30_DATA / "parameter_reduction_pgm_koide_audit.json", encoding="utf-8") as fh:
        parent = json.load(fh)["pillar1_and_pillar2_pgm_koide_closure"]
    with open(P30_DATA / "120H_up_bidoublet_tie_reduction_audit.json", encoding="utf-8") as fh:
        c42 = json.load(fh)["audit"]
    pt420 = pk.solve_self_consistent_pgm_point(420.0e3, d_Hu=-0.010, sign_mu=+1.0)
    pt400 = pk.solve_self_consistent_pgm_point(400.0e3, d_Hu=0.0, sign_mu=+1.0)
    assert pt420 is not None and pt400 is not None
    bench_data = {"NUHM1_420TeV": aud.Benchmark.build(pt420, 420.0e3, kb), "MinK_400TeV": aud.Benchmark.build(pt400, 400.0e3, kb)}
    B = {k: Robust(d) for k, d in bench_data.items()}
    b400, b420 = B["MinK_400TeV"], B["NUHM1_420TeV"]

    # ------------------------------------------------------------------ Gate 1
    dwino = derive_wino_dressing()                 # Gate 2: charged + neutral wino, bino/gluino cancellation (asserted)
    d120 = derive_120_triplet_structure()          # Gate 1 (SU(5) literature identity) and Gate 2 (120_H structure), asserted
    cl = aud.clifford_clebsch()
    g2 = aud.run_gate2_symbolic(cl)
    with open(P30_DATA / "complete_d5_proton_decay_results.json", encoding="utf-8") as fh:
        cal_ref = json.load(fh)["su5_LLLL_RRRR_calibration"]
    with np.errstate(all="ignore"):
        cal_now = d5mod.verify_goto_nihei_su5_calibration()      # regression: the parent's minimal-SU(5) calibration run
    for lab_, ref_ in cal_ref.items():
        for key_ in ("tau_K_LLLL_yr", "tau_K_RRRR_yr", "tau_K_total_yr", "tau_pi_total_yr"):
            assert abs(cal_now[lab_][key_] / ref_[key_] - 1.0) < 1.0e-9, (lab_, key_)
    pub = parent["flavor_SUSY_PH14_Koide_at_420TeV"]
    F, H, A = pub["params"]["F_diag"], pub["params"]["H"], pub["params"]["A_12_13_23"]
    v_pub = dict(f1=F[0], f2=F[1], f3=F[2], h11=H[0][0], h22=H[1][1], h33=H[2][2], h12=H[0][1], h13=H[0][2],
                 a12=A[0], a23=A[2], s=pub["params"]["s"], c_e=pub["params"]["c_e"], c_u=pub["params"]["c_u"], c_nu=pub["params"]["c_nu"])
    ev_pub = b420.evaluate(v_pub)
    assert ev_pub is not None and abs(ev_pub["chi2"] - pub["chi2"]) < 1.0e-6 * max(1.0, pub["chi2"])
    tau_pub = parent["pgm_nuhm1_benchmark_420TeV"]["tau_d5_K_nu_yr"]
    tau_here = float(b420.d5_weighted(ev_pub["params"], 1.0, 1.0, 1.0)["tau_K_total_yr"])
    assert abs(tau_here - tau_pub) < 1.0e-6 * tau_pub, (tau_here, tau_pub)
    with np.errstate(all="ignore"):
        r_pub = b420.split_rates(ev_pub["params"])
        tau_pub_by_sign = {sg_: 1.0 / r_pub(U_NOMINAL[sg_])["K"] for sg_ in (+1, -1)}
        tau_pub_parent_content = min(tau_pub_by_sign.values())            # parent operator content, corrected routine, worse sign of mu
        tau_pub_all_degenerate = min(1.0 / r_pub(U_ALL_ONE[sg_])["K"] for sg_ in (+1, -1))   # plus the two 120_H pieces at unit weight
    datasets = {
        "obs18_MinK_400TeV": ("MinK_400TeV", None, c42["obs18_MinK_400TeV"]),
        "obs19_IC19_MinK_400TeV": ("MinK_400TeV", aud.DCP_SPECS["NuFIT6.0_NO_IC19_noSKatm"], c42["obs19_MinK_400TeV"]["NuFIT6.0_NO_IC19_noSKatm"]),
        "obs19_IC24_MinK_400TeV": ("MinK_400TeV", aud.DCP_SPECS["NuFIT6.0_NO_IC24_SKatm"], c42["obs19_MinK_400TeV"]["NuFIT6.0_NO_IC24_SKatm"]),
        "obs18_NUHM1_420TeV": ("NUHM1_420TeV", None, c42["obs18_NUHM1_420TeV"]),
    }
    n_reg = 0
    for dname, (bname, spec, rep) in datasets.items():      # regression against the audited C42 output
        for m in MODELS:
            g = rep[m]["sk_safe_best"]
            v = {k: float(g["v"][k]) for k in NAMES}
            r = B[bname].pack(v, spec)
            assert isinstance(r, dict) and r["sk"] and abs(r["tot"] - g["chi2"]) < 6.0e-5, (dname, m)
            tr = B[bname].triplet_robustness(B[bname].evaluate(v)["params"])
            assert abs(tr["min_tau_K_over_SK_in_scan"] - g["proton_decay_triplet_robustness"]["min_tau_K_over_SK_in_scan"]) < 2.0e-3
            n_reg += 1
    out["gate1"] = {"literature_SU5_LLLL_over_RRRR_coefficient_one_half_reproduced": d120["gate1_literature_SU5_LLLL_over_RRRR_coefficient_of_10H"],
                    "parent_minimal_SU5_calibration_run_reproduced_REGRESSION": True,
                    "georgi_jarlskog_and_clifford_checks_reexecuted": True, "gate2_symbolic_of_parent_audit_reexecuted": bool(g2 is not None),
                    "published_tau_K_yr": tau_pub, "tau_K_this_code_yr": tau_here,
                    "CAVEAT_published_point": "the published value is reproduced as a REGRESSION of the legacy v1.3.0 routine (charged wino "
                                              "only, swapped hadronic factors, non-covariant phases); with the corrected v1.3.1 routine the same "
                                              "point has the lifetimes below (shorter of the two signs of mu), to be compared with the Super-K limit",
                    "published_point_tau_K_yr_corrected_parent_operator_content_mu_benchmark_sign_and_flipped": [tau_pub_by_sign[+1], tau_pub_by_sign[-1]],
                    "published_point_tau_K_yr_corrected_dressing_parent_operator_content": tau_pub_parent_content,
                    "published_point_tau_K_yr_corrected_dressing_all_five_weights_one": tau_pub_all_degenerate,
                    "SK_tau_K_limit_yr": pk.SK_TAU_K_MIN_YR,
                    "published_point_passes_K_nu_limit_with_corrected_dressing": bool(tau_pub_parent_content >= pk.SK_TAU_K_MIN_YR),
                    "c42_reported_points_reproduced_chi2_and_triplet_scan": n_reg}

    out["gate2_120H_triplet_structure"] = d120
    out["gate2_wino_dressing"] = dwino

    # ------------------------------------------------------------------ Gates 2 and 3 on the quadratic form
    rng = np.random.default_rng(20261202)
    worst_err, n_forms, min_eig, split_err, brute_gap, cert_min, l120_share, neutral_shift = 0.0, 0, float("inf"), 0.0, 0.0, float("inf"), 0.0, 0.0
    scan_ok = True
    transcr_pts = 0.0
    bf_ph = np.linspace(0.0, 2.0 * math.pi, 11, endpoint=False) + 0.0123       # brute-force grid, not aligned with the search grid
    bf_w = np.concatenate([np.ones((11 ** 5, 1), dtype=complex),
                           np.exp(1j * np.stack(np.meshgrid(*([bf_ph] * 5), indexing="ij"), axis=-1).reshape(-1, 5))], axis=1)
    mu_flip_err, nominal_helper_err, pi_neutral_err = 0.0, 0.0, 0.0
    for dname, (bname, spec, rep) in datasets.items():
        bm = B[bname]
        for m in MODELS:
            v = {k: float(rep[m]["sk_safe_best"]["v"][k]) for k in NAMES}
            p = bm.evaluate(v)["params"]
            forms = bm.rate_forms(p)
            rates = bm.split_rates(p)
            forms_c = bm.rate_forms(p, False)              # legacy v1.3.0 routine: regression checks only
            rates_c = bm.split_rates(p, "legacy")
            rates_t = bm.split_rates(p, "legacy_copy")     # d5_complete with the three legacy switches
            rates_m = bm.split_rates(p, "robust", -1.0)    # corrected routine with the sign of mu flipped
            rates_cc = bm.split_rates(p, "covariant_charged")
            *T_, args_, kwargs_, _ = bm.captured_tensors(p)
            with np.errstate(all="ignore"):                # nominal point, shorter lifetime of the two signs of mu = parent's helper
                wm_ = d5mod.compute_full_d5_proton_decay_worse_mu_sign(*bm._c5(U_NOMINAL[+1], T_), *args_, **kwargs_)
            for key_, tag_ in CHANNELS:
                own_ = max(float((U_NOMINAL[sg_] @ forms[tag_] @ U_NOMINAL[sg_]).real) for sg_ in (+1, -1))
                nominal_helper_err = max(nominal_helper_err, abs(own_ * float(wm_[key_]) - 1.0))
            for _ in range(4):
                um_ = rng.normal(size=N_W) + 1j * rng.normal(size=N_W)
                ra_, rb_, rc2_ = rates_m(um_), rates(MU_FLIP * um_), rates_cc(um_)
                mu_flip_err = max(mu_flip_err, max(abs(ra_[tg_] / rb_[tg_] - 1.0) for _, tg_ in CHANNELS))
                pi_neutral_err = max(pi_neutral_err, abs(rc2_["pi"] / rates(um_)["pi"] - 1.0))
                wt_ = rng.normal(size=N_WL) + 1j * rng.normal(size=N_WL)
                rc_, rt_ = rates_c(wt_), rates_t(wt_)
                transcr_pts = max(transcr_pts, max(abs(rt_[tg_] / rc_[tg_] - 1.0) for _, tg_ in CHANNELS))
            for (key, tag), lim in zip(CHANNELS, (pk.SK_TAU_K_MIN_YR, pk.SK_TAU_PI_MIN_YR)):
                Q = forms[tag]
                assert Q.shape == (N_W, N_W) and np.max(np.abs(Q - Q.conj().T)) == 0.0
                ev_q = np.linalg.eigvalsh(Q)
                min_eig = min(min_eig, float(ev_q[0] / ev_q[-1]))
                assert ev_q[0] >= -1.0e-9 * ev_q[-1], (dname, m, tag)                     # positive semidefinite
                gw, w_star = bm.worst_rate(Q)
                assert abs(rates(w_star)[tag] / gw - 1.0) < 1.0e-9                        # direct rate at the returned phases
                cert = bm.certificate(Q, w_star)
                cert_min = min(cert_min, cert)
                assert cert >= -1.0e-9, (dname, m, tag, cert)                             # dual certificate: global torus maximum
                bf = float(np.max(np.einsum("ki,ij,kj->k", bf_w.conj(), Q, bf_w).real))
                brute_gap = max(brute_gap, bf / gw - 1.0)
                assert bf <= gw * (1.0 + 1.0e-9), (dname, m, tag, bf, gw)                 # never below the brute-force grid
                for _ in range(12):
                    w3 = rng.normal(size=3) + 1j * rng.normal(size=3)                     # five-weight routine = audited routine
                    direct3 = 1.0 / float(bm.d5_weighted(p, w3[0], w3[1], w3[2])[key])
                    split_err = max(split_err, abs(rates_c(LOCK3 @ w3)[tag] / direct3 - 1.0))
                    w = rng.normal(size=N_W) + 1j * rng.normal(size=N_W)                  # exact quadratic form
                    worst_err = max(worst_err, abs(float((w.conj() @ Q @ w).real) / rates(w)[tag] - 1.0))
                    ph = np.exp(1j * rng.uniform(0.0, 2.0 * math.pi, size=N_W))
                    assert float((ph.conj() @ Q @ ph).real) <= gw * (1.0 + 1.0e-9)        # worst case bounds the torus
                w1 = W_NOMINAL
                g1 = 1.0 / float(bm.d5_weighted(p, 1.0, 1.0, 1.0)[key])
                e_ph = np.exp(0.83j)
                assert abs(rates_c(e_ph * w1)[tag] / g1 - 1.0) < 1.0e-10                  # overall phase (parent dressing)
                assert abs(rates_c(2.0 * w1)[tag] / (4.0 * g1) - 1.0) < 1.0e-10           # lam^2 scaling (parent dressing)
                wr = rng.normal(size=N_W) + 1j * rng.normal(size=N_W)
                assert abs(rates(e_ph * wr)[tag] / rates(wr)[tag] - 1.0) < 1.0e-10 and abs(rates(2.0 * wr)[tag] / (4.0 * rates(wr)[tag]) - 1.0) < 1.0e-10
                g_nom = max(float((U_NOMINAL[sg_] @ Q @ U_NOMINAL[sg_]).real) for sg_ in (+1, -1))   # nominal weights, worse sign of mu
                g_rev2 = bm.worst_rate(SUB_PARENT_CONTENT.T @ Q @ SUB_PARENT_CONTENT)[0]  # parent operator content, all phases free
                assert g_nom <= g_rev2 * (1.0 + 1.0e-9) and g_rev2 <= gw * (1.0 + 1.0e-9)  # robust => parent content => nominal (both mu signs)
                assert float(((MU_FLIP * w_star).conj() @ Q @ (MU_FLIP * w_star)).real) <= gw * (1.0 + 1.0e-9)   # mu flip stays on the torus
                Qc = forms_c[tag]
                g_lock_c = bm.worst_rate(LOCK3.T @ Qc @ LOCK3)[0]
                gw_c = bm.worst_rate(Qc)[0]
                assert float((w1 @ Qc @ w1).real) <= g_lock_c * (1.0 + 1.0e-12) and g_lock_c <= gw_c * (1.0 + 1.0e-9)
                assert abs(float((w1 @ Qc @ w1).real) / g1 - 1.0) < 1.0e-9                 # parent nominal rate
                if tag == "K":
                    l120_share = max(l120_share, gw / g_rev2 - 1.0)
                    neutral_shift = max(neutral_shift, abs(gw / gw_c - 1.0))
                g_lock = g_lock_c
                if tag == "K":                                                             # bounds the audit's real scan, |x| <= 1
                    scan = rep[m]["sk_safe_best"]["proton_decay_triplet_robustness"]["tau_K_over_SK_vs_126_to_10_weight_x"]
                    for lab, ratio in scan.items():
                        if abs(float(lab[2:])) <= 1.0:
                            scan_ok = scan_ok and (1.0 / (g_lock * lim) <= ratio * (1.0 + 2.0e-3) + 1.0e-3)
                n_forms += 1
    assert worst_err < 1.0e-9 and split_err < 1.0e-9, (worst_err, split_err)
    assert transcr_pts < 1.0e-10, transcr_pts
    assert mu_flip_err < 1.0e-9 and nominal_helper_err < 1.0e-9 and pi_neutral_err < 1.0e-9, (mu_flip_err, nominal_helper_err, pi_neutral_err)
    assert scan_ok
    out["gate2_gate3_quadratic_form"] = {
        "n_forms_checked": n_forms, "max_relative_error_of_quadratic_form_on_random_complex_weights": worst_err,
        "max_relative_error_five_weight_routine_vs_audited_three_weight_routine": split_err,
        "max_excess_of_brute_force_11to5_offset_phase_grid_over_worst_rate": brute_gap,
        "mu_sign_flip_equals_u2_u3_u5_sign_flip_max_rel_error": mu_flip_err,
        "nominal_worse_mu_sign_vs_parent_helper_max_rel_error": nominal_helper_err,
        "neutral_wino_does_not_enter_p_to_pi_nu_max_rel_error": pi_neutral_err,
        "weight_space": "u = (w10, wL126, conj wR126, conj wR120, wL120, conj w10) in C^6; the six-torus contains both signs of mu",
        "min_dual_certificate_eigenvalue_over_trace_GLOBAL_OPTIMALITY_OF_WORST_CASE": cert_min,
        "max_relative_increase_of_worst_case_K_rate_all_weights_vs_parent_operator_content": l120_share,
        "max_relative_change_of_worst_case_K_rate_corrected_v1p3p1_routine_vs_legacy_v1p3p0_routine": neutral_shift,
        "neutral_wino_does_not_enter_p_to_pi_nu": True, "parent_dressing_routine_reproduces_audited_three_weight_routine": True,
        "d5_complete_neutral_off_parent_hadronic_vs_parent_at_all_C42_points_five_random_weights_max_rel_difference": transcr_pts,
        "min_eigenvalue_over_max": min_eig, "hermitian_positive_semidefinite": True, "overall_phase_invariance": True,
        "lambda_squared_scaling": True, "worst_ge_parent_operator_content_worst_ge_nominal_of_both_mu_signs": True, "legacy_five_weight_worst_ge_locked_worst_ge_nominal": True,
        "worst_case_bounds_random_torus_points_and_the_c42_real_scan_for_abs_x_le_1": True}

    # ------------------------------------------------------------------ status of the C42 points under the robust gate
    status = {}
    for dname, (bname, spec, rep) in datasets.items():
        bm = B[bname]
        status[dname] = {}
        for m in MODELS:
            g = rep[m]["sk_safe_best"]
            v = {k: float(g["v"][k]) for k in NAMES}
            mm = bm.robust_margins(v, 1.0)
            p_ = bm.evaluate(v)["params"]
            forms, forms_c = bm.rate_forms(p_), bm.rate_forms(p_, False)
            limK, limP = pk.SK_TAU_K_MIN_YR, pk.SK_TAU_PI_MIN_YR

            def ratio(g_, lim_):
                return round(1.0 / (g_ * lim_), 4)

            status[dname][m] = {
                "chi2_nominal_gate": g["chi2"],
                "tau_K_over_SK_nominal": g["proton_decay_nominal"]["tau_K_over_SK_limit"],
                "tau_K_over_SK_nominal_weights_corrected_routine_worse_mu_sign": ratio(max(float((U_NOMINAL[sg_] @ forms["K"] @ U_NOMINAL[sg_]).real) for sg_ in (+1, -1)), limK),
                "tau_K_over_SK_nominal_weights_corrected_routine_mu_benchmark_sign_and_flipped": [ratio(float((U_NOMINAL[sg_] @ forms["K"] @ U_NOMINAL[sg_]).real), limK) for sg_ in (+1, -1)],
                "tau_pi_over_SK_nominal_weights_corrected_routine_worse_mu_sign": ratio(max(float((U_NOMINAL[sg_] @ forms["pi"] @ U_NOMINAL[sg_]).real) for sg_ in (+1, -1)), limP),
                "tau_K_over_SK_worst_case_lam1": ratio(bm.worst_rate(forms["K"])[0], limK),
                "tau_K_over_SK_worst_case_lam1_charged_wino_only_rev3": ratio(bm.worst_rate(forms_c["K"])[0], limK),
                "tau_K_over_SK_worst_case_lam1_four_weights_rev2": ratio(bm.worst_rate(LOCK4.T @ forms_c["K"] @ LOCK4)[0], limK),
                "tau_K_over_SK_worst_case_lam1_locked_L_R_126_rev1": ratio(bm.worst_rate(LOCK3.T @ forms_c["K"] @ LOCK3)[0], limK),
                "tau_pi_over_SK_worst_case_lam1": ratio(bm.worst_rate(forms["pi"])[0], limP),
                "tau_K_over_SK_single_weight_L10_L126_R126_R120e_L120_R10": [float("%.4g" % (1.0 / (forms["K"][i, i].real * limK))) if forms["K"][i, i].real > 0.0 else None
                                                                        for i in range(N_W)],
                "robust_safe_lam1": bool(np.all(mm >= 0.0)),
                "lam_max_tolerated": round(10.0 ** (0.5 * min(mm[0], mm[1])), 4)}
    out["c42_points_under_robust_gate"] = {
        "_note": "lam_max_tolerated: the point stays safe for all effective weights (w10, wL126, wR126, wR120, wL120) of modulus <= lam_max, "
                 "arbitrary phases and both signs of mu (K and pi channels, corrected v1.3.1 routine; capped by the C42 nominal-gate margin "
                 "of the legacy routine); for one triplet per structure this is M_T >= M_U / lam_max. Keys ending in rev1/rev2/rev3 and "
                 "tau_K_over_SK_nominal use the legacy v1.3.0 routine (superseded physics, regression only)", **status}

    # ------------------------------------------------------------------ robust re-fit
    with open(P30_DATA / "120H_up_bidoublet_tie_reduction_seed_archive.json", encoding="utf-8") as fh:
        archive = json.load(fh)["points"]
    built = {m: aud.build_model(a) for m, a in MODELS.items()}
    n_workers = max(1, min(11, (os.cpu_count() or 2) - 1))
    results: dict = {}
    n_pol, n_fail_cont, n_cont_runs = 0, 0, 0
    prev_best: dict = {}      # (data set, model) -> robust optimum at the previous lam

    def key_of(v: dict) -> tuple:
        return tuple(round(float(v[n]), 12) for n in NAMES)

    def nest_dataset(bm: Robust, best: dict, info: dict, spec, lam: float) -> int:
        calls = 0
        for _ in range(2):
            for sup, atoms_sup in MODELS.items():
                if sup not in info:
                    continue
                fx, ti = built[sup]
                for sub, atoms_sub in MODELS.items():
                    if sub in best and aud.includes(atoms_sub, atoms_sup):
                        calls += 1
                        cand = bm.robust_polish(best[sub], fx, ti, spec, lam)
                        if cand is not None and (sup not in best or cand["tot"] < best[sup]["tot"]):
                            best[sup] = cand
        return calls

    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init, initargs=(bench_data,)) as ex:
        for lam in LAMBDAS:
            results[f"lam={lam:g}"] = {}
            stage: dict = {}
            for dname, (bname, spec, rep) in datasets.items():
                bm = B[bname]
                best: dict = {}
                info: dict = {}
                for m, atoms in MODELS.items():
                    if lam != 1.0 and m not in LAM2_MODELS:
                        continue
                    fx, ti = built[m]
                    print(f"[{time.strftime('%H:%M:%S')}] lam={lam:g} {dname} {m}", file=sys.stderr, flush=True)
                    nominal_pt = bm.robust_pack({k: float(rep[m]["sk_safe_best"]["v"][k]) for k in NAMES}, spec, lam)
                    assert isinstance(nominal_pt, dict)
                    info[m] = {"c42_nominal_point_is_robust_safe": bool(nominal_pt["rsafe"]), "n_seeds": 0, "n_robust_safe_polished": 0}
                    if nominal_pt["rsafe"]:
                        # robust gate => nominal gate, so the nominal-gate minimum, being robust-safe, is the robust minimum
                        best[m] = nominal_pt
                        continue
                    base, seen = [], set()
                    for d2 in datasets.values():                  # reported points of the model and of its sub-models
                        for m2, atoms2 in MODELS.items():
                            if atoms2 == atoms or aud.includes(atoms2, atoms):
                                for key in ("sk_safe_best", "flavour_only_best"):
                                    base.append({k: float(d2[2][m2][key]["v"][k]) for k in NAMES})
                    base += [{k: float(e["v"][k]) for k in NAMES} for e in archive.get(m, [])]
                    seeds = []
                    for v in base:
                        mv, _ = aud.mirror_point(v, fx, ti)
                        for w in (v, mv):
                            if w is not None and key_of(w) not in seen:
                                seen.add(key_of(w))
                                seeds.append(w)
                    # cheap pre-ranking: chi^2 of the seed in this data set plus its robust-gate violation (in dex, weight 10)
                    ranked = []
                    for sd in seeds:
                        full_v = dict(sd)
                        for k_, t_ in fx.items():
                            full_v[k_] = t_
                        if "c_nu" in ti:
                            full_v["c_nu"] = ti["c_nu"][1] * full_v["c_u"]
                        ev_ = bm.evaluate(full_v)
                        if ev_ is None:
                            continue
                        viol = float(np.sum(np.minimum(0.0, bm.robust_margins(full_v, lam)) ** 2))
                        ranked.append((bm.total(ev_, spec) + 10.0 * viol, full_v))
                    ranked.sort(key=lambda z_: z_[0])
                    seeds = [v_ for _, v_ in ranked[:N_POLISH_SEEDS]]
                    out_pol1 = list(ex.map(_task, [(bname, sd, fx, ti, spec, lam) for sd in seeds], chunksize=1))
                    n_pol += sum(z_[1] for z_ in out_pol1)
                    pol = [z_[0] for z_ in out_pol1 if z_[0] is not None]
                    lead = sorted(pol, key=lambda z_: z_["tot"])[:4]     # second round: perturbations of the leaders
                    seeds2 = [{n: r["v"][n] * math.exp(rng.normal(0.0, sig)) for n in NAMES} for r in lead for sig in (0.02, 0.05, 0.15)]
                    out_pol2 = list(ex.map(_task, [(bname, sd, fx, ti, spec, lam) for sd in seeds2], chunksize=1))
                    n_pol += sum(z_[1] for z_ in out_pol2)
                    pol += [z_[0] for z_ in out_pol2 if z_[0] is not None]
                    # continuation in lam from the reported C42 gated points of the model (all data sets), from the best
                    # point so far, and from the robust optimum of the previous lam
                    starts = [{k: float(d2[2][m]["sk_safe_best"]["v"][k]) for k in NAMES} for d2 in datasets.values()]
                    if pol:
                        starts.append(min(pol, key=lambda z_: z_["tot"])["v"])
                    if (dname, m) in prev_best:
                        starts.append(prev_best[(dname, m)])
                    out_cont = list(ex.map(_cont_task, [(bname, sd, fx, ti, spec, lam) for sd in starts], chunksize=1))
                    n_pol += sum(z_[1] for z_ in out_cont)
                    n_fail_cont += sum(z_[2] for z_ in out_cont)
                    n_cont_runs += len(starts)
                    cont = [z_[0] for z_ in out_cont if z_[0] is not None]
                    info[m]["chi2_best_from_seed_polish"] = round(min(z_["tot"] for z_ in pol), 4) if pol else None
                    info[m]["chi2_best_from_lam_continuation"] = round(min(z_["tot"] for z_ in cont), 4) if cont else None
                    pol += cont
                    info[m].update({"n_seeds": len(seeds) + len(seeds2), "n_continuations": len(starts), "n_robust_safe_polished": len(pol)})
                    if pol:
                        best[m] = min(pol, key=lambda z_: z_["tot"])
                n_pol += nest_dataset(bm, best, info, spec, lam)
                stage[dname] = (best, info)
            # cross-seeding: every optimum of the model itself and of its sub-models (any data set), plus its lepton-CP
            # mirror, is a start for every model containing it (any data set); same benchmark -> direct robust polish,
            # other benchmark -> Koide-restoring continuation in lam, followed by per-data-set nesting.
            seen_cross: set = set()
            for rnd in range(3):
                jobs = []
                for dname, (bname, spec, rep) in datasets.items():
                    best, info = stage[dname]
                    for m in info:
                        if info[m]["c42_nominal_point_is_robust_safe"]:
                            continue                               # already the robust optimum (robust => nominal)
                        fx, ti = built[m]
                        for d2, (b2name, _, _) in datasets.items():
                            for m2, pt2 in stage[d2][0].items():
                                if (d2, m2) != (dname, m) and (m2 == m or aud.includes(MODELS[m2], MODELS[m])):
                                    v0 = dict(pt2["v"])
                                    mv, _ = aud.mirror_point(v0, fx, ti)
                                    for w in (v0, mv):
                                        if w is None:
                                            continue
                                        sig_key = (dname, m, b2name == bname, key_of(w))
                                        if sig_key not in seen_cross:
                                            seen_cross.add(sig_key)
                                            jobs.append((dname, m, b2name == bname, (bname, dict(w), fx, ti, spec, lam)))
                if not jobs:
                    break
                print(f"[{time.strftime('%H:%M:%S')}] lam={lam:g} cross-seeding round {rnd + 1}: {len(jobs)} starts", file=sys.stderr, flush=True)
                got = list(ex.map(_cross_task, [(j[2], j[3]) for j in jobs], chunksize=1))
                n_pol += sum(z_[1] for z_ in got)
                n_fail_cont += sum(z_[2] for z_ in got)
                n_cont_runs += sum(1 for j in jobs if not j[2])
                improved = False
                for (dname, m, _, _), (r, _, _) in zip(jobs, got):
                    best, info = stage[dname]
                    if r is not None and (m not in best or r["tot"] < best[m]["tot"] - 1.0e-6):
                        if m in best:
                            info[m]["chi2_before_cross_seeding"] = info[m].get("chi2_before_cross_seeding", round(best[m]["tot"], 4))
                        best[m] = r
                        improved = True
                for dname, (bname, spec, rep) in datasets.items():
                    best, info = stage[dname]
                    n_pol += nest_dataset(B[bname], best, info, spec, lam)
                if not improved:
                    break
            for dname, (bname, spec, rep) in datasets.items():
                bm = B[bname]
                best, info = stage[dname]
                for m_, b_ in best.items():
                    prev_best[(dname, m_)] = dict(b_["v"])
                res_d = {}
                for m, atoms in MODELS.items():
                    if m not in info:
                        continue
                    entry = dict(info[m])
                    if m in best:
                        bst = best[m]
                        assert bst["rsafe"] and bst["sk"] and bm.koide_err(bm.evaluate(bst["v"])) < 1.0e-8
                        for a_ in atoms:                             # restriction satisfied exactly
                            sp_ = aud.ATOMS[a_]
                            assert (bst["v"][sp_[1]] == sp_[2]) if sp_[0] == "fix" else (bst["v"]["c_nu"] == sp_[1] * bst["v"]["c_u"])
                        nominal = rep[m]["sk_safe_best"]["chi2"]
                        assert bst["tot"] >= nominal - 1.0e-3, (lam, dname, m, bst["tot"], nominal)   # Gate 3: robust => nominal
                        ev = bm.evaluate(bst["v"])
                        fm_ = bm.rate_forms(ev["params"])
                        cert_ = min(bm.certificate(fm_[tag_], bm.worst_rate(fm_[tag_])[1]) for _, tag_ in CHANNELS)
                        wc_only = [-math.log10(bm.worst_rate(fm_[tag_])[0] * lam ** 2 * lim_) for (_, tag_), lim_ in
                                   zip(CHANNELS, (pk.SK_TAU_K_MIN_YR, pk.SK_TAU_PI_MIN_YR))]
                        nom_m = [float(x) for x in bm.sk_margins(bst["v"])]
                        nom_corr = {tag_: [float(1.0 / ((U_NOMINAL[sg_] @ fm_[tag_] @ U_NOMINAL[sg_]).real * lim_)) for sg_ in (+1, -1)]
                                    for (_, tag_), lim_ in zip(CHANNELS, (pk.SK_TAU_K_MIN_YR, pk.SK_TAU_PI_MIN_YR))}
                        n_par = 14 - len(atoms)
                        dof = N_OBS + (1 if spec else 0) - n_par
                        entry.update({
                            "chi2_robust_gate": round(bst["tot"], 4), "chi2_nominal_gate_c42": nominal,
                            "cost_of_robustness_delta_chi2": round(bst["tot"] - nominal, 4),
                            "robust_below_nominal_minimum_of_c42": bool(bst["tot"] < nominal - 1.0e-3),
                            "delta_CP_pull": (round(aud.dcp_pull(bst["dcp"], spec), 3) if spec else None),
                            "n_params": n_par, "dof": dof,
                            "p_gof_conservative_dof_minus_2": round(float(chi2_dist.sf(bst["tot"], max(dof - 2, 1))), 4),
                            "max_abs_pull_18": round(ev["max_abs_pull"], 3),
                            "tau_K_over_SK_nominal_LEGACY_v1p3p0_routine": round(bst["tk"], 3),
                            "tau_K_over_SK_nominal_weights_corrected_routine_mu_benchmark_sign_and_flipped": nom_corr["K"],
                            "tau_pi_over_SK_nominal_weights_corrected_routine_mu_benchmark_sign_and_flipped": nom_corr["pi"],
                            "worst_case_log10_margins_K_pi_and_nominal_epi0": [round(x, 4) for x in bst["rm"]],
                            "worst_case_log10_margins_unrounded": [float(x) for x in bst["rm"]],
                            "log10_margins_K_pi_worst_case_clause_corrected_routine": wc_only,
                            "log10_margins_K_pi_epi0_nominal_C42_clause_legacy_routine": nom_m,
                            "nominal_C42_clause_is_the_binding_one": bool(any(nom_m[i_] < wc_only[i_] and nom_m[i_] < 1.0e-3 for i_ in range(2))),
                            "worst_case_dual_certificate_min_eig_over_trace": cert_,
                            "worst_case_is_certified_global_maximum": bool(cert_ >= -1.0e-9),
                            "delta_CP_lepton_deg": round(bst["dcp"], 2),
                            "sin2_th23_lepton": ev["preds"]["sin2_th23_lepton"], "sum_m_nu_eV": ev["preds"]["sum_m_nu_eV"],
                            "m_beta_beta_meV": ev["preds"]["m_beta_beta_meV"],
                            "M1_GeV": aud.c19_quantities(ev["params"], ev["preds"])["M1_GeV"],
                            "v": {k: float(x) for k, x in bst["v"].items()}})
                    res_d[m] = entry
                f = res_d["FREE"].get("chi2_robust_gate")
                for m, atoms in MODELS.items():                      # tiers against the robust FREE minimum
                    if m not in res_d:
                        continue
                    e = res_d[m]
                    if m == "FREE" or "chi2_robust_gate" not in e or f is None:
                        continue
                    dk = len(atoms)
                    pull = aud.dcp_pull(best[m]["dcp"], spec) if spec else None
                    p_gof = float(chi2_dist.sf(best[m]["tot"], max(e["dof"] - 2, 1)))
                    ts = aud.tier_state(best[m]["tot"], best["FREE"]["tot"], dk, p_gof, 0.0, pull)   # unrounded; pack() already enforces PERT_CAP
                    e["delta_chi2_vs_FREE_robust"] = ts["delta_chi2"]
                    e["wilks_p_indicative_vs_FREE_robust"] = ts["p_value_wilks_indicative"]
                    e["wilks_p_worst_case_chi2_FREE_0"] = ts["p_value_wilks_worst_case_FREE_chi2_zero"]
                    # NOT_REJECTED is constructive (a robust-safe point was found); a rejection would need the true minimum,
                    # and the minima here are upper bounds of a stiff search, so it is reported as "no acceptable point found"
                    e["state"] = "NO_ACCEPTABLE_POINT_FOUND_BY_SEARCH" if ts["state"] == "REJECTED_BY_SEARCH" else ts["state"]
                results[f"lam={lam:g}"][dname] = res_d
    out["robust_refit"] = results

    # nesting FREE <= every model, asserted on the reported robust values (a sub-model optimum is feasible in FREE)
    for lam_key, per in results.items():
        for dname, res_d in per.items():
            f = res_d["FREE"].get("chi2_robust_gate")
            for m in MODELS:
                c = res_d.get(m, {}).get("chi2_robust_gate")
                if f is not None and c is not None:
                    assert f <= c + 1.0e-6, (lam_key, dname, m, f, c)
            z = res_d["c_nu=0 & c_u=0"].get("chi2_robust_gate")
            for m in ("c_nu=0", "c_u=0"):
                c = res_d.get(m, {}).get("chi2_robust_gate")
                if z is not None and c is not None:
                    assert c <= z + 1.0e-6, (lam_key, dname, m, c, z)

    z = "c_nu=0 & c_u=0"
    verdict = {}
    for lam_key, per in results.items():
        states = {d: per[d][z].get("state", "NO_ROBUST_POINT_FOUND") for d in per}
        overall = ("NOT_REJECTED" if all(x == "NOT_REJECTED" for x in states.values())
                   else ("NO_ACCEPTABLE_POINT_FOUND_BY_SEARCH" if any(x.startswith("NO_") for x in states.values()) else "INCONCLUSIVE"))
        verdict[lam_key] = {
            "c_u=c_nu=0_state_per_data_set": states, "c_u=c_nu=0_overall": overall,
            "chi2_robust": {d: per[d][z].get("chi2_robust_gate") for d in per},
            "cost_delta_chi2": {d: per[d][z].get("cost_of_robustness_delta_chi2") for d in per},
            "wilks_p_worst_case": {d: per[d][z].get("wilks_p_worst_case_chi2_FREE_0") for d in per},
            "wilks_p_indicative": {d: per[d][z].get("wilks_p_indicative_vs_FREE_robust") for d in per},
            "FREE_chi2_robust": {d: per[d]["FREE"].get("chi2_robust_gate") for d in per},
            "FREE_p_gof_conservative": {d: per[d]["FREE"].get("p_gof_conservative_dof_minus_2") for d in per}}
    out["verdict"] = {
        "per_lambda": verdict,
        "tier": "CONDITIONAL",
        "statement": "under the robust gate (five effective triplet weights w10, wL126, wR126, wR120, wL120 of modulus <= lam, arbitrary phases, "
                     "both signs of mu; the LLLL part of 120_H, its hypercharge-4/3 RRRR part, the neutral-wino dressing, the literature "
                     "assignment of the two hadronic factors and the rephasing-covariant phase convention of the parent v1.3.1 are included; "
                     "the C42 nominal gate of the legacy routine is kept as an additional, conservative clause) "
                     "the restriction c_u = c_nu = 0 is judged per lambda above; NOT_REJECTED is constructive, "
                     "NO_ACCEPTABLE_POINT_FOUND_BY_SEARCH is not a rejection (all minima are search upper bounds); worst-case "
                     "p-values near 0.05 are borderline; the worst-case margins of the reported points are in the JSON. Where the FREE model "
                     "itself has a poor goodness of fit under the gate (FREE_p_gof_conservative, in particular at lam = 2), the "
                     "label NO_ACCEPTABLE_POINT_FOUND_BY_SEARCH is not specific to the restriction: the gate then disfavours the "
                     "whole texture, as far as this search can tell",
        "not_covered": "triplet mixing between irreps (off-diagonal M_T^{-1}, cross terms between different Yukawa matrices, e.g. the QQ "
                       "triplet of 120_H with the QL triplet of the (10bar,3,1) of 126bar_H); the doublet mixing required by the fit "
                       "generically implies O(1) triplet mixing, so the gate is robust against the diagonal effective weights only; "
                       "RRRR cross terms such as (A u^c u^c)(F d^c e^c) or (H u^c e^c)(F u^c d^c); d=5 charged-lepton channels (K0 mu+, "
                       "pi0 mu+) are not gated; sfermion-spectrum (degenerate here) and hadronic uncertainties; the absolute normalisation "
                       "of the d=5 lifetime (open item of the parent v1.3.1: no published full d=5 lifetime is reproduced; A_S, A_L and the "
                       "LO chiral factors are unsourced/approximate) - lam is degenerate with a rescaling of the amplitude, so lam = 2 "
                       "covers a factor 4 in the rate; the nominal clause of this gate still uses the legacy v1.3.0 lifetimes; the C42 "
                       "global search itself was run with the legacy gate. These remain OPEN, so this is not a PROVEN statement about "
                       "proton-decay safety",
        "ledger": "unchanged (28 -> 19); c_u = c_nu = 0 stays not booked",
        "NATURE_LEVEL_CLOSURE": False}
    src = Path(__file__).read_text(encoding="utf-8")
    out["hygiene"] = {"zero_hardcoded_user_paths": ("/" + "Users" + "/") not in src, "n_polish_runs": n_pol, "n_failed_continuation_steps_or_runs": n_fail_cont, "n_continuation_runs_of_up_to_14_polishes_each": n_cont_runs,
                      "counter_note": "n_robust_safe_polished counts returned robust-safe points, including starts that were already safe and "
                                      "that SLSQP could not improve", "n_workers": n_workers}
    assert out["hygiene"]["zero_hardcoded_user_paths"]
    out["runtime_s"] = round(time.time() - t0, 1)
    with open(P30_DATA / "c42_triplet_robust_proton_gate_audit.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)

    print("=" * 110)
    print("C42 triplet-robust proton-decay gate - Stage A")
    print("=" * 110)
    print(f"  revision 6 checks: mu flip {mu_flip_err:.1e}; nominal worse-mu-sign vs parent helper {nominal_helper_err:.1e}; pi neutral {pi_neutral_err:.1e}")
    print(f"  quadratic form: {n_forms} forms, max rel. error {worst_err:.1e}; five-weight vs audited routine {split_err:.1e}; brute-force excess {brute_gap:.1e}; min certificate {cert_min:.1e}")
    print(f"  120_H structure: SU(5) LLLL/RRRR {d120['gate1_literature_SU5_LLLL_over_RRRR_coefficient_of_10H']:.3f}; RRRR Y=1/3 {d120['RRRR_120H_over_10H_hypercharge_1_3_exchange_parent_sqrt2_squared']:.3f}, "
          f"Y=4/3 {d120['RRRR_120H_over_10H_hypercharge_4_3_exchange_NOT_IN_PARENT']:.3f}; LLLL {d120['LLLL_120H_over_10H_SU2L_triplet_exchange_structure_QQ_ac_QL_bl_NOT_IN_PARENT']:.3f}; "
          f"max increase of worst-case K rate vs rev 2: {100.0 * l120_share:.2f}%; max change from the corrected dressing: {100.0 * neutral_shift:.2f}%")
    print(f"  published 420 TeV point: tau_K parent {tau_pub:.3e} yr; corrected dressing {tau_pub_parent_content:.3e} yr (all five weights 1: {tau_pub_all_degenerate:.3e}); SK limit {pk.SK_TAU_K_MIN_YR:.1e}")
    for dname in datasets:
        print(f"  [{dname}] C42 points under the robust gate (lam = 1):")
        for m in MODELS:
            s_ = status[dname][m]
            print(f"     {m:18s} chi2={s_['chi2_nominal_gate']:8.4f} tauK/SK nominal={s_['tau_K_over_SK_nominal']:9.3f} corrected nominal={s_['tau_K_over_SK_nominal_weights_corrected_routine_worse_mu_sign']:9.3f} worst={s_['tau_K_over_SK_worst_case_lam1']:8.4f} (legacy: rev3 {s_['tau_K_over_SK_worst_case_lam1_charged_wino_only_rev3']:7.4f}, rev2 {s_['tau_K_over_SK_worst_case_lam1_four_weights_rev2']:7.4f}, locked {s_['tau_K_over_SK_worst_case_lam1_locked_L_R_126_rev1']:7.4f}) safe={s_['robust_safe_lam1']}")
    for lam_key, per in results.items():
        for dname, res_d in per.items():
            print(f"  [{lam_key}] [{dname}]")
            for m in res_d:
                e = res_d[m]
                print(f"     {m:18s} robust chi2={e.get('chi2_robust_gate')} (nominal {e.get('chi2_nominal_gate_c42')}, cost {e.get('cost_of_robustness_delta_chi2')}) "
                      f"p_wc={e.get('wilks_p_worst_case_chi2_FREE_0')} p_ind={e.get('wilks_p_indicative_vs_FREE_robust')} state={e.get('state')}")
    print("  Verdict:", json.dumps({k: (x["c_u=c_nu=0_overall"], x["c_u=c_nu=0_state_per_data_set"]) for k, x in verdict.items()}))
    print(f"  runtime {out['runtime_s']} s; JSON: c42_triplet_robust_proton_gate_audit.json")


if __name__ == "__main__":
    main()
