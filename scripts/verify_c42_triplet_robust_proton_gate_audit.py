#!/usr/bin/env python3
r"""
Stage-A 4-Gate verification (revision 2): is the conditional restriction c_u = c_nu = 0 of claim C42 still allowed
when the nominal Super-K gate is replaced by a gate that does not rely on a cancellation between colour-triplet
contributions?

Background. The parent d=5 proton-decay routine (degenerate, unmixed colour triplets of 10_H, 126bar_H, 120_H at M_U)
builds the dimension-5 coefficients as

    C5L = w10 L10 + w126 L126,          C5R = w10 R10 + w126 R126 + w120 R120,       (w10, w126, w120) = (1, 1, 1),

where L_T, R_T are the LLLL / RRRR coefficient tensors of irrep T (Clebsch factors 1, sqrt(3), sqrt(2) of the parent;
in the parent routine 120_H has no LLLL part). The C42 audit showed that the nominal lifetime of the surviving points
sits on a cancellation between the 10_H and 126bar_H terms.

Revision 2 (after the hostile audit of revision 1). Revision 1 used ONE weight per SO(10) irrep, common to LLLL and
RRRR. That still leaves a locked LLLL/RRRR relation inside the 126bar_H term: 126bar_H contains several colour triplets
(in different Pati-Salam sub-multiplets), and the LLLL and RRRR operators are fed by different combinations of them, so
their effective weights are independent even without mixing. 10_H has a single triplet pair, so its weight is common.
The gate therefore uses FOUR effective complex weights,

    C5L = w10 L10 + wL126 L126,         C5R = w10 R10 + wR126 R126 + w120 R120,      w = (w10, wL126, wR126, w120).

Statement proved and used here (Gates 2/3). Every channel rate Gamma = 1 / tau is a sum of |amplitude|^2 with
amplitudes linear in (C5L, C5R), hence an exact Hermitian positive-semidefinite quadratic form  Gamma_c(w) = w^dagger
Q_c w,  w in C^4. A convex function attains its maximum over the polydisc |w_a| <= lam on the torus |w_a| = lam, so

    Gamma_c^worst(lam) = lam^2 * max over three relative phases of  w^dagger Q_c w,   |w_a| = 1.

ROBUST GATE (lam): tau_c^worst(lam) >= Super-K limit for c = (p -> K+ nubar), (p -> pi+ nubar), plus the nominal
d=6 limit on p -> e+ pi0 (independent of the triplets). SCOPE: lam bounds the modulus of the four EFFECTIVE weights
(each is M_U times an inverse-mass combination of the triplets feeding that structure, in units of the parent's
Clebsch normalisation). For a single triplet per structure lam = 1 means "at or above M_U"; with several triplets per
structure it is a bound on their summed contribution, NOT on each mass. The robust gate implies the nominal one
(w = (1, 1, 1, 1) lies on the torus) and the revision-1 gate (wL126 = wR126), so robust minima can only be higher.
The revision-1 (locked) worst case is still reported for the C42 points as a diagnostic.

What this does NOT cover (stated limits of the result):
  - triplet MIXING between different irreps: off-diagonal entries of M_T^{-1} generate cross terms (Y_a QQ)(Y_b QL),
    a != b, which are not in the parent routine and are not derived here. This stays OPEN;
  - a possible LLLL contribution of 120_H through its SU(2)_L-triplet colour triplets (antisymmetric QQ coupling),
    which is absent from the parent routine and has not been derived here (flagged by the audit, UNVERIFIED). OPEN;
  - the sfermion spectrum, dressing, hadronic matrix elements and long/short-distance factors are those of the parent;
  - all minima are search upper bounds: where the C42 nominal-gate optimum is already robust-safe it is the robust
    optimum (robust => nominal; conditional on the C42 minimum being global); otherwise SLSQP with exact Koide
    constraints and the robust inequality constraints is started from every reported C42 point of the model and of its
    sub-models (all four data sets), the seed archive, their lepton-CP mirrors (the 24 best after a cheap pre-ranking),
    and perturbations of the four leaders; in addition a continuation in lam (12 steps from the largest lam at which
    the start is safe) is run from the reported gated points, from the best point so far and from the optimum of the
    previous lam. The problem is stiff: in revision 1 the seed polish alone missed an optimum that the continuation
    found, so both values are stored. Models: FREE, c_u=c_nu=0, c_nu=0, c_u=0 at lam = 1; FREE and c_u=c_nu=0 at lam = 2.

Tiers: the three-state rule of the C42 audit (aud.tier_state) against the robust FREE minimum of the same data set:
NOT_REJECTED needs the worst-case p (FREE chi^2 = 0) > 0.05 and is constructive (a robust-safe point is exhibited);
where tier_state would say REJECTED_BY_SEARCH (indicative Wilks p < 0.05 or a hard criterion) this script reports
NO_ACCEPTABLE_POINT_FOUND_BY_SEARCH, because its minima are upper bounds of a stiff search and an upper bound cannot
establish a rejection (in particular at lam = 2, where the search is visibly loose); otherwise INCONCLUSIVE.
Decisions use unrounded p-values and unrounded delta_CP pulls. After the per-data-set search, a multi-round
cross-seeding stage (including same-model cross-data-set seeds, lepton-CP mirrors, and Koide-restoring continuation
across benchmarks) starts every model from the optima of the model itself and of its sub-models in all data sets,
followed by unconditional per-data-set nesting.

Conventions: identical to verify_120H_up_bidoublet_tie_reduction_audit.py (parity-Hermitian texture, 14 fit
variables, two exact Koide-Brannen constraints, 18 observables, NuFIT 6.0 delta_CP as two-sided Gaussian, benchmarks
PGM-MinK 400 TeV and PGM-NUHM1 420 TeV). Gamma is in 1/yr, limits are pk.SK_TAU_*_MIN_YR.

Gate 1: exact Georgi-Jarlskog -3 from the Clifford construction (inherited, re-executed); reproduction of the published
        tau(p -> K nu) of the parent at the published point; reproduction of the C42 audit's reported chi^2 and
        triplet-scan numbers at its reported points (regression against an audited result); the four-weight routine
        reproduces the audited three-weight routine for wL126 = wR126.
Gate 2: Q_c extracted from 16 evaluations per channel; exactness of the quadratic form on random complex weights.
Gate 3: Q_c Hermitian PSD; overall-phase invariance; lam^2 scaling; the worst case bounds every scanned real weight of
        the C42 audit with |x| <= 1 and both signs, a dense random torus sample and a brute-force phase grid; four-weight
        worst case >= locked (revision-1) worst case >= nominal; robust minimum >= nominal minimum of the C42 audit
        (asserted).

Output: data/c42_triplet_robust_proton_gate_audit.json.  NATURE_LEVEL_CLOSURE = false.
"""
from __future__ import annotations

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

pk = aud.pk
NAMES = aud.NAMES
N_OBS = aud.N_OBS
CHANNELS = (("tau_K_total_yr", "K"), ("tau_pi_total_yr", "pi"))
MARGIN_MIN = 1.0e-6          # dex; polished points keep log10(tau_worst / limit) >= this
N_W = 4                      # effective weights (w10, wL126, wR126, w120)
PHASE_GRID = 24              # 15 degree grid in each of the three relative phases, followed by exact coordinate ascent
_PHASES = np.linspace(0.0, 2.0 * math.pi, PHASE_GRID, endpoint=False)
_GRID_W = np.concatenate([np.ones((PHASE_GRID ** 3, 1), dtype=complex),
                          np.exp(1j * np.stack(np.meshgrid(_PHASES, _PHASES, _PHASES, indexing="ij"), axis=-1).reshape(-1, 3))], axis=1)
N_ASCENT_STARTS = 4          # best grid points refined
LOCK = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])   # revision-1 gate: wL126 = wR126
MODELS = {                   # name -> atoms of the C42 audit
    "FREE": frozenset(),
    "c_nu=0 & c_u=0": frozenset({"c_u=0", "c_nu=0"}),
    "c_nu=0": frozenset({"c_nu=0"}),
    "c_u=0": frozenset({"c_u=0"}),
}
LAMBDAS = (1.0, 2.0)
LAM2_MODELS = ("FREE", "c_nu=0 & c_u=0")     # lam = 2 is run for these two models only
N_POLISH_SEEDS = 24                             # seeds polished per model after a cheap pre-ranking


class Robust(aud.Benchmark):
    """C42 benchmark with the triplet-robust proton-decay gate."""

    def split_rates(self, params: dict):
        """Returns rates(w) -> {channel: Gamma in 1/yr} for w = (w10, wL126, wR126, w120). The coefficient tensors
        (L10, R10), (L126, R126), (-, R120) are captured from the AUDITED routine aud.Benchmark.d5_weighted (called with unit
        weights, its final call to compute_full_d5_proton_decay intercepted), so no formula is transcribed here."""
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
        (L10, R10, args, kwargs), (L126, R126, _, _), (L120, R120, _, _) = captured
        assert float(np.max(np.abs(L120))) == 0.0          # the parent routine has no LLLL part of 120_H

        def rates(w) -> dict:
            with np.errstate(all="ignore"):
                pd = orig(w[0] * L10 + w[1] * L126, w[0] * R10 + w[2] * R126 + w[3] * R120, *args, **kwargs)
            return {tag: (0.0 if pd[key] is None else 1.0 / float(pd[key])) for key, tag in CHANNELS}

        return rates

    def rate_forms(self, params: dict) -> dict:
        """Hermitian forms Q_c with Gamma_c(w) = w^dagger Q_c w (1/yr), w = (w10, wL126, wR126, w120), from 16 evaluations."""
        e = np.eye(N_W)
        rates = self.split_rates(params)
        diag = [rates(e[i]) for i in range(N_W)]
        out = {tag: np.zeros((N_W, N_W), dtype=complex) for _, tag in CHANNELS}
        for tag in out:
            for i in range(N_W):
                out[tag][i, i] = diag[i][tag]
        for i in range(N_W):
            for j in range(i + 1, N_W):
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
        """max over the torus |w_a| = 1 of w^dagger Q w for a Hermitian n x n form (n = 3 or 4); returns (value, w).
        Grid maximum, then exact coordinate ascent from the best grid points: with the other phases fixed the optimum of
        one phase is w_a = c_a / |c_a|, c_a = sum_{b != a} Q_ab w_b, so every update is non-decreasing."""
        n = Q.shape[0]
        grid = _GRID_W if n == N_W else _GRID_W[:PHASE_GRID ** 2, [0, 2, 3]]      # n = 3: (1, e^{i a}, e^{i b}) on the same grid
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

    def robust_margins(self, v: dict, lam: float) -> np.ndarray:
        """[log10(tau_K^worst / limit), log10(tau_pi^worst / limit), nominal log10(tau_{e pi0} / limit)]."""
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
            g = self.worst_rate(forms[tag])[0] * lam ** 2      # four-weight worst case
            if not math.isfinite(g) or g < 0.0:
                out.append(-50.0)
            elif g == 0.0:
                out.append(50.0)
            else:
                out.append(-math.log10(g * lim))
        out.append(float(nominal[2]))
        return np.array(out)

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

        cons = [{"type": "eq", "fun": con},
                {"type": "ineq", "fun": lambda u: self.robust_margins(full(u * scale), lam) - MARGIN_MIN}]
        # (evaluate() costs ~0.3 ms and robust_margins() ~2 ms, so the three callbacks are not cached)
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
            return None, 0
        r = bm.robust_pack(r["v"], dcp_spec, lam)
        if not isinstance(r, dict):
            return None, 0
    return bm.robust_polish(r, fixed, ties, dcp_spec, lam), 1


def _cont_task(task: tuple):
    """Continuation in the gate strength: from the largest lam at which the start point is robust-safe up to the target lam
    in 12 steps, polishing at every step (a failed step keeps the previous point). Cross-benchmark starts (400 TeV <-> 420 TeV)
    shift the Koide ratios by ~6.6e-6, so Koide feasibility is first restored locally inside the lam0-safe region. Returns
    (point_or_None, n_polish_calls)."""
    bname, v, fixed, ties, dcp_spec, lam = task
    bm = _B[bname]
    full_v = dict(v)
    for k_, t_ in fixed.items():
        full_v[k_] = t_
    if "c_nu" in ties:
        full_v["c_nu"] = ties["c_nu"][1] * full_v["c_u"]
    mm = bm.robust_margins(full_v, 1.0)
    if not np.all(np.isfinite(mm)) or mm[2] < 0.0:
        return None, 0
    lam0 = min(lam, 0.999 * 10.0 ** (0.5 * float(min(mm[0], mm[1]))))
    if not math.isfinite(lam0) or lam0 <= 0.0:
        return None, 0
    n_calls = 0
    cur = bm.robust_pack(full_v, dcp_spec, lam0)
    if not isinstance(cur, dict):
        n_calls += 1
        cur = bm.robust_polish({"v": full_v, "rsafe": False}, fixed, ties, dcp_spec, lam0)
        if not isinstance(cur, dict):
            return None, n_calls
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
                continue
            n_calls += 1
            nxt = bm.robust_polish(start, fixed, ties, dcp_spec, float(lam_k))
            if nxt is not None:
                cur = nxt
        fin = bm.robust_pack(cur["v"], dcp_spec, lam)
        if not isinstance(fin, dict):
            return None, n_calls
        n_calls += 1
        res_fin = bm.robust_polish(fin, fixed, ties, dcp_spec, lam)
    return res_fin, n_calls


def _cross_task(task: tuple):
    same_benchmark, inner = task
    return _task(inner) if same_benchmark else _cont_task(inner)


def main() -> None:
    t0 = time.time()
    out: dict = {"suite": "C42_triplet_robust_proton_gate_StageA_rev2", "NATURE_LEVEL_CLOSURE": False}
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
    cl = aud.clifford_clebsch()
    g2 = aud.run_gate2_symbolic(cl)
    pub = parent["flavor_SUSY_PH14_Koide_at_420TeV"]
    F, H, A = pub["params"]["F_diag"], pub["params"]["H"], pub["params"]["A_12_13_23"]
    v_pub = dict(f1=F[0], f2=F[1], f3=F[2], h11=H[0][0], h22=H[1][1], h33=H[2][2], h12=H[0][1], h13=H[0][2],
                 a12=A[0], a23=A[2], s=pub["params"]["s"], c_e=pub["params"]["c_e"], c_u=pub["params"]["c_u"], c_nu=pub["params"]["c_nu"])
    ev_pub = b420.evaluate(v_pub)
    assert ev_pub is not None and abs(ev_pub["chi2"] - pub["chi2"]) < 1.0e-6 * max(1.0, pub["chi2"])
    tau_pub = parent["pgm_nuhm1_benchmark_420TeV"]["tau_d5_K_nu_yr"]
    tau_here = float(b420.d5_weighted(ev_pub["params"], 1.0, 1.0, 1.0)["tau_K_total_yr"])
    assert abs(tau_here - tau_pub) < 1.0e-6 * tau_pub, (tau_here, tau_pub)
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
    out["gate1"] = {"georgi_jarlskog_and_clifford_checks_reexecuted": True, "gate2_symbolic_of_parent_audit_reexecuted": bool(g2 is not None),
                    "published_tau_K_yr": tau_pub, "tau_K_this_code_yr": tau_here,
                    "c42_reported_points_reproduced_chi2_and_triplet_scan": n_reg}

    # ------------------------------------------------------------------ Gates 2 and 3 on the quadratic form
    rng = np.random.default_rng(20261202)
    worst_err, n_forms, min_eig, split_err, brute_gap = 0.0, 0, float("inf"), 0.0, 0.0
    scan_ok = True
    bf_ph = np.linspace(0.0, 2.0 * math.pi, 50, endpoint=False) + 0.0123       # brute-force grid, not aligned with the search grid
    bf_w = np.concatenate([np.ones((50 ** 3, 1), dtype=complex),
                           np.exp(1j * np.stack(np.meshgrid(bf_ph, bf_ph, bf_ph, indexing="ij"), axis=-1).reshape(-1, 3))], axis=1)
    for dname, (bname, spec, rep) in datasets.items():
        bm = B[bname]
        for m in MODELS:
            v = {k: float(rep[m]["sk_safe_best"]["v"][k]) for k in NAMES}
            p = bm.evaluate(v)["params"]
            forms = bm.rate_forms(p)
            rates = bm.split_rates(p)
            for (key, tag), lim in zip(CHANNELS, (pk.SK_TAU_K_MIN_YR, pk.SK_TAU_PI_MIN_YR)):
                Q = forms[tag]
                assert np.max(np.abs(Q - Q.conj().T)) == 0.0
                ev_q = np.linalg.eigvalsh(Q)
                min_eig = min(min_eig, float(ev_q[0] / ev_q[-1]))
                assert ev_q[0] >= -1.0e-9 * ev_q[-1], (dname, m, tag)                     # positive semidefinite
                gw, w_star = bm.worst_rate(Q)
                assert abs(rates(w_star)[tag] / gw - 1.0) < 1.0e-9                        # direct rate at the returned phases
                bf = float(np.max(np.einsum("ki,ij,kj->k", bf_w.conj(), Q, bf_w).real))
                brute_gap = max(brute_gap, bf / gw - 1.0)
                assert bf <= gw * (1.0 + 1.0e-9), (dname, m, tag, bf, gw)                 # never below the brute-force grid
                for _ in range(12):
                    w3 = rng.normal(size=3) + 1j * rng.normal(size=3)                     # four-weight routine = audited routine
                    direct3 = 1.0 / float(bm.d5_weighted(p, w3[0], w3[1], w3[2])[key])
                    split_err = max(split_err, abs(rates(LOCK @ w3)[tag] / direct3 - 1.0))
                    w = rng.normal(size=N_W) + 1j * rng.normal(size=N_W)                  # exact quadratic form
                    worst_err = max(worst_err, abs(float((w.conj() @ Q @ w).real) / rates(w)[tag] - 1.0))
                    ph = np.exp(1j * rng.uniform(0.0, 2.0 * math.pi, size=N_W))
                    assert float((ph.conj() @ Q @ ph).real) <= gw * (1.0 + 1.0e-9)        # worst case bounds the torus
                w1 = np.ones(N_W)
                g1 = 1.0 / float(bm.d5_weighted(p, 1.0, 1.0, 1.0)[key])
                e_ph = np.exp(0.83j)
                assert abs(rates(e_ph * w1)[tag] / g1 - 1.0) < 1.0e-10                    # overall phase
                assert abs(rates(2.0 * w1)[tag] / (4.0 * g1) - 1.0) < 1.0e-10             # lam^2 scaling
                g_lock = bm.worst_rate(LOCK.T @ Q @ LOCK)[0]                              # revision-1 gate (wL126 = wR126)
                assert float((w1 @ Q @ w1).real) <= g_lock * (1.0 + 1.0e-12) and g_lock <= gw * (1.0 + 1.0e-9)   # robust => locked => nominal
                if tag == "K":                                                             # bounds the audit's real scan, |x| <= 1
                    scan = rep[m]["sk_safe_best"]["proton_decay_triplet_robustness"]["tau_K_over_SK_vs_126_to_10_weight_x"]
                    for lab, ratio in scan.items():
                        if abs(float(lab[2:])) <= 1.0:
                            scan_ok = scan_ok and (1.0 / (g_lock * lim) <= ratio * (1.0 + 2.0e-3) + 1.0e-3)
                n_forms += 1
    assert worst_err < 1.0e-9 and split_err < 1.0e-9, (worst_err, split_err)
    assert scan_ok
    out["gate2_gate3_quadratic_form"] = {
        "n_forms_checked": n_forms, "max_relative_error_of_quadratic_form_on_random_complex_weights": worst_err,
        "max_relative_error_four_weight_routine_vs_audited_three_weight_routine": split_err,
        "max_excess_of_brute_force_50cubed_phase_grid_over_worst_rate": brute_gap,
        "min_eigenvalue_over_max": min_eig, "hermitian_positive_semidefinite": True, "overall_phase_invariance": True,
        "lambda_squared_scaling": True, "four_weight_worst_ge_locked_worst_ge_nominal": True,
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
            forms = bm.rate_forms(bm.evaluate(v)["params"])
            status[dname][m] = {
                "chi2_nominal_gate": g["chi2"],
                "tau_K_over_SK_nominal": g["proton_decay_nominal"]["tau_K_over_SK_limit"],
                "tau_K_over_SK_worst_case_lam1": round(10.0 ** mm[0], 4),
                "tau_K_over_SK_worst_case_lam1_locked_L_R_126_rev1": round(1.0 / (bm.worst_rate(LOCK.T @ forms["K"] @ LOCK)[0] * pk.SK_TAU_K_MIN_YR), 4),
                "tau_pi_over_SK_worst_case_lam1": round(10.0 ** mm[1], 3),
                "tau_K_over_SK_single_weight_10_L126_R126_120": [float("%.4g" % (1.0 / (forms["K"][i, i].real * pk.SK_TAU_K_MIN_YR))) if forms["K"][i, i].real > 0.0 else None
                                                                  for i in range(N_W)],
                "robust_safe_lam1": bool(np.all(mm >= 0.0)),
                "lam_max_tolerated": round(10.0 ** (0.5 * min(mm[0], mm[1])), 4)}
    out["c42_points_under_robust_gate"] = {
        "_note": "lam_max_tolerated: the point stays safe for all effective weights (w10, wL126, wR126, w120) of modulus <= lam_max, "
                 "arbitrary phases (K and pi channels); for one triplet per structure this is M_T >= M_U / lam_max", **status}

    # ------------------------------------------------------------------ robust re-fit
    with open(P30_DATA / "120H_up_bidoublet_tie_reduction_seed_archive.json", encoding="utf-8") as fh:
        archive = json.load(fh)["points"]
    built = {m: aud.build_model(a) for m, a in MODELS.items()}
    n_workers = max(1, min(11, (os.cpu_count() or 2) - 1))
    results: dict = {}
    n_pol = 0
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
                    n_pol += sum(nc for _, nc in out_pol1)
                    pol = [r for r, _ in out_pol1 if r is not None]
                    lead = sorted(pol, key=lambda z_: z_["tot"])[:4]     # second round: perturbations of the leaders
                    seeds2 = [{n: r["v"][n] * math.exp(rng.normal(0.0, sig)) for n in NAMES} for r in lead for sig in (0.02, 0.05, 0.15)]
                    out_pol2 = list(ex.map(_task, [(bname, sd, fx, ti, spec, lam) for sd in seeds2], chunksize=1))
                    n_pol += sum(nc for _, nc in out_pol2)
                    pol += [r for r, _ in out_pol2 if r is not None]
                    # continuation in lam from the reported C42 gated points of the model (all data sets), from the best
                    # point so far, and from the robust optimum of the previous lam
                    starts = [{k: float(d2[2][m]["sk_safe_best"]["v"][k]) for k in NAMES} for d2 in datasets.values()]
                    if pol:
                        starts.append(min(pol, key=lambda z_: z_["tot"])["v"])
                    if (dname, m) in prev_best:
                        starts.append(prev_best[(dname, m)])
                    out_cont = list(ex.map(_cont_task, [(bname, sd, fx, ti, spec, lam) for sd in starts], chunksize=1))
                    n_pol += sum(nc for _, nc in out_cont)
                    cont = [r for r, _ in out_cont if r is not None]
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
                n_pol += sum(nc for _, nc in got)
                improved = False
                for (dname, m, _, _), (r, _) in zip(jobs, got):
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
                            "tau_K_over_SK_nominal": round(bst["tk"], 3),
                            "worst_case_log10_margins_K_pi_and_nominal_epi0": [round(x, 4) for x in bst["rm"]],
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
            "wilks_p_indicative": {d: per[d][z].get("wilks_p_indicative_vs_FREE_robust") for d in per}}
    out["verdict"] = {
        "per_lambda": verdict,
        "tier": "CONDITIONAL",
        "statement": "under the robust gate (four effective triplet weights w10, wL126, wR126, w120 of modulus <= lam, arbitrary phases) "
                     "the restriction c_u = c_nu = 0 is judged per lambda above; NOT_REJECTED is constructive, "
                     "NO_ACCEPTABLE_POINT_FOUND_BY_SEARCH is not a rejection (all minima are search upper bounds); worst-case "
                     "p-values near 0.05 are borderline; at lam = 1 the 18-observable points keep only a factor 1.01-1.11 in tau_K",
        "not_covered": "triplet mixing (off-diagonal M_T^{-1}, cross terms between different Yukawa matrices), a possible LLLL part of "
                       "120_H from SU(2)_L-triplet colour triplets (not in the parent routine, unverified), sfermion-spectrum and "
                       "hadronic uncertainties; these remain OPEN, so this is not a PROVEN statement about proton-decay safety",
        "ledger": "unchanged (28 -> 19); c_u = c_nu = 0 stays not booked",
        "NATURE_LEVEL_CLOSURE": False}
    src = Path(__file__).read_text(encoding="utf-8")
    out["hygiene"] = {"zero_hardcoded_user_paths": ("/" + "Users" + "/") not in src, "n_polish_runs": n_pol, "n_workers": n_workers}
    assert out["hygiene"]["zero_hardcoded_user_paths"]
    out["runtime_s"] = round(time.time() - t0, 1)
    with open(P30_DATA / "c42_triplet_robust_proton_gate_audit.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)

    print("=" * 110)
    print("C42 triplet-robust proton-decay gate - Stage A")
    print("=" * 110)
    print(f"  quadratic form: {n_forms} forms, max rel. error {worst_err:.1e}; four-weight vs audited routine {split_err:.1e}; brute-force excess {brute_gap:.1e}")
    for dname in datasets:
        print(f"  [{dname}] C42 points under the robust gate (lam = 1):")
        for m in MODELS:
            s_ = status[dname][m]
            print(f"     {m:18s} chi2={s_['chi2_nominal_gate']:8.4f} tauK/SK nominal={s_['tau_K_over_SK_nominal']:9.3f} worst={s_['tau_K_over_SK_worst_case_lam1']:8.4f} (locked {s_['tau_K_over_SK_worst_case_lam1_locked_L_R_126_rev1']:7.4f}) safe={s_['robust_safe_lam1']}")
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
