#!/usr/bin/env python3
"""
Paper 30 audit (2026-11-29): structure of the C19 Route II resonant N_1-N_2 closure.

Re-uses verify_c16_c19_d3_splitsusy_starobinsky_closure.py unchanged (the Route II evaluator is a closure
inside evaluate_branch_II_and_c19_closure, so this script instruments a copy of that source at run time)
and checks three statements at the exact Planck closure point:

  (A) PROVEN (numerical): N_1, N_2 form a pseudo-Dirac pair. With H = Y^dagger Y in the heavy-neutrino mass
      basis, |H_12| / sqrt(H_11 H_22) > 0.999 and arg(H_12) within 2 degrees of 90 degrees, i.e. Y_2 ~ i Y_1.
      The quasi-degeneracy is therefore protected by an approximate lepton-number symmetry.
  (B) PROVEN NO-GO (leading order): the splitting cannot be generated radiatively from exact degeneracy at a
      high scale Lambda. delta_rad = (c / 8 pi^2) ln(Lambda / M) * |h_2 - h_1| with h the eigenvalues of the
      2x2 block Re(H), c = 1 (SM-like) or 2 (MSSM-like), Lambda in {M_U, reduced Planck mass}. It stays more
      than two orders of magnitude below the required delta_12, and the 3-flavour ODE then gives
      |eta_B| < 1e-5 of the Planck value.
  (C) Recorded, not asserted as physics: Delta M = delta_12 * M_1 in GeV and its ratio to m_3/2 = 400, 420 TeV.

Writes data/route2_pseudo_dirac_radiative_nogo.json.  NATURE_LEVEL_CLOSURE = false.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "verify_c16_c19_d3_splitsusy_starobinsky_closure.py"
OUT = HERE.parent / "data" / "route2_pseudo_dirac_radiative_nogo.json"

ANCHOR = "route2_peak_point = eval_route2_resonant_point"
BODY_START = "Y_r2 = (M_D_flav @ U_R_r2) / vu"
BODY_END = "delta_12 = float((M_N_r2[1] - M_N_r2[0]) / M_N_r2[0])"

PROBE = """
    _pt = dict()
    _sv, _cb, _sm, _MR = eval_mr_at_fixed_md(x_deg_anchor + t_exact * dx_ray)
    _MN, _UR = exact_takagi_sym(_MR)
    _Y = (M_D_flav @ _UR) / vu
    _H = _Y.conj().T @ _Y
    _eta0, _e0, _k0, _h0 = _audit_eval_from_YM(_Y, _MN)
    _A = np.array([[_H[0, 0].real, _H[0, 1].real], [_H[1, 0].real, _H[1, 1].real]])
    _w, _V = np.linalg.eigh(_A)
    _Mbar = 0.5 * (_MN[0] + _MN[1])
    _rad = []
    for _c in (1.0, 2.0):
        for _Lam in (7.97e15, 2.435e18):
            _d = (_c / (8.0 * math.pi ** 2)) * math.log(_Lam / _Mbar) * float(_w[1] - _w[0])
            _O = np.column_stack([_V[:, 1], _V[:, 0]])   # larger h runs lighter
            _Y2 = _Y.copy(); _Y2[:, 0:2] = _Y[:, 0:2] @ _O
            _M2 = np.array([_Mbar * (1.0 - 0.5 * _d), _Mbar * (1.0 + 0.5 * _d), _MN[2]])
            _eta, _eps, _K, _H2 = _audit_eval_from_YM(_Y2, _M2)
            _rad.append(dict(c=_c, Lambda_GeV=_Lam, delta_rad=_d, eta_B=_eta, eta_B_over_Planck=_eta / ETA_B_PLANCK))
    _AUDIT_SINK.update(dict(
        M_N_GeV=[float(x) for x in _MN], delta_12=float((_MN[1] - _MN[0]) / _MN[0]),
        H11=float(_H[0, 0].real), H22=float(_H[1, 1].real), H12_re=float(_H[0, 1].real), H12_im=float(_H[0, 1].imag),
        eta_B_closure_over_Planck=_eta0 / ETA_B_PLANCK, radiative=_rad))
    raise SystemExit(0)
"""


def main() -> None:
    lines = SRC.read_text(encoding="utf-8").split("\n")
    i0 = next(i for i, l in enumerate(lines) if l.strip().startswith(BODY_START))
    i1 = next(i for i, l in enumerate(lines) if l.strip().startswith(BODY_END))
    ipk = next(i for i, l in enumerate(lines) if l.strip().startswith(ANCHOR))
    fn = ["    def _audit_eval_from_YM(Y_r2, M_N_r2):"] + lines[i0 + 1:i1] + ["        return eta_b_r2, eps_ia_r2, K_tot_r2, H_r2"]
    code = "\n".join(lines[:ipk + 1] + fn + PROBE.split("\n") + lines[ipk + 1:])
    sink: dict = {}
    glb = {"__name__": "__main__", "__file__": str(SRC), "_AUDIT_SINK": sink}
    sys.path.insert(0, str(HERE))
    try:
        exec(compile(code, str(SRC), "exec"), glb)
    except SystemExit:
        pass
    assert sink, "probe did not run"

    h11, h22 = sink["H11"], sink["H22"]
    h12 = complex(sink["H12_re"], sink["H12_im"])
    align = abs(h12) / math.sqrt(h11 * h22)
    phase_deg = math.degrees(math.atan2(h12.imag, h12.real))
    delta_req = sink["delta_12"]
    dM = delta_req * sink["M_N_GeV"][0]

    # (A) pseudo-Dirac alignment
    assert abs(sink["eta_B_closure_over_Planck"] - 1.0) < 1.0e-3
    assert align > 0.999 and abs(abs(phase_deg) - 90.0) < 2.0
    # (B) leading-order radiative no-go
    worst_ratio = max(r["delta_rad"] / delta_req for r in sink["radiative"])
    worst_eta = max(abs(r["eta_B_over_Planck"]) for r in sink["radiative"])
    assert worst_ratio < 1.0e-2 and worst_eta < 1.0e-5

    out = {
        "audit": "Paper30_C19_RouteII_pseudo_Dirac_and_radiative_nogo_2026_11_29",
        "closure_point": sink,
        "A_pseudo_dirac": {"alignment_abs_H12_over_sqrt_H11_H22": align, "arg_H12_deg": phase_deg,
                            "H22_over_H11_minus_1": h22 / h11 - 1.0, "status": "PROVEN (numerical, closure point)"},
        "B_radiative_origin": {"max_delta_rad_over_delta_required": worst_ratio, "max_abs_eta_B_over_Planck": worst_eta,
                                "status": "PROVEN NO-GO (leading-order RGE, exact degeneracy at Lambda)"},
        "C_recorded_scale": {"DeltaM_GeV": dM, "DeltaM_over_m32_400TeV": dM / 4.0e5, "DeltaM_over_m32_420TeV": dM / 4.2e5,
                              "status": "RECORDED ONLY (no derivation; look-elsewhere applies)"},
        "NATURE_LEVEL_CLOSURE": False,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"(A) alignment = {align:.6f}, arg(H12) = {phase_deg:.3f} deg  -> PROVEN (numerical)")
    print(f"(B) max delta_rad / delta_required = {worst_ratio:.3e}, max |eta_B / Planck| = {worst_eta:.2e}  -> PROVEN NO-GO")
    print(f"(C) Delta M = {dM:.4e} GeV  (= {dM / 4.0e5:.3f} m_3/2 at 400 TeV)  -> recorded only")
    print(f"[ALL ROUTE II STRUCTURE GATES PASSED -> {OUT.name}]")


if __name__ == "__main__":
    main()
