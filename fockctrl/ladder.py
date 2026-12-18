"""Referencia secuencial justa: escalera de pulsos cuadrados (un canal a la vez,
amplitud Omega_max, cambio instantáneo) con las duraciones optimizadas para
alcanzar P_n >= umbral en el menor tiempo total.
"""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

from . import model


def _setup(n, protocol, N=None):
    N = n + 10 if N is None else N
    ops = model.control_ops(N)
    sched = model.ladder_schedule(n, protocol)
    chans = [c for c, _ in sched]
    d0 = np.array([d for _, d in sched])
    return N, ops, chans, d0


def ladder_P(d, n, protocol, N=None, amp_scale=1.0):
    N, ops, chans, _ = _setup(n, protocol, N)
    psi = model.ground(N)
    for c, dur in zip(chans, d):
        psi = expm(-1j * amp_scale * model.OMEGA_MAX * dur * ops[c]) @ psi
    P = model.diag_proj(N, [n])
    return float(np.real(np.vdot(psi, P * psi)))


def min_time(n, protocol, thr, starts=(1.0, 0.97, 0.93, 0.9)):
    """Menor sum(d) con P_n(d) >= thr. Devuelve (T, P, d)."""
    N, ops, chans, d0 = _setup(n, protocol)
    best = None
    for s in starts:
        res = minimize(lambda d: d.sum(), d0 * s, method="SLSQP",
                       bounds=[(0, None)] * len(d0),
                       constraints=[{"type": "ineq", "fun": lambda d: ladder_P(d, n, protocol) - thr}],
                       options=dict(maxiter=500, ftol=1e-12))
        d = np.maximum(res.x, 0)
        P = ladder_P(d, n, protocol)
        if P >= thr - 1e-9 and (best is None or d.sum() < best[0]):
            best = (float(d.sum()), P, d)
    return best
