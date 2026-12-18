"""Optimización L-BFGS con arranques múltiples y transferencia entre tiempos T."""
import numpy as np
from scipy.optimize import minimize

from . import model
from .grape import Problem, sigmoid

DT = 0.2            # resolución de los controles (us)
X_OFF = 1e-5        # amplitud relativa mínima al convertir a u (canal "apagado")


def make_problem(n, protocol, T, **kw):
    return Problem(n=n, protocol=protocol, T=T, M=max(4, int(round(T / DT))), **kw)


def x_of(pb, u):
    """Amplitud normalizada Omega/Omega_max."""
    return pb.w * sigmoid(np.asarray(u).reshape(pb.K, pb.M))


def u_of(pb, x):
    r = np.clip(x / np.maximum(pb.w, 1e-12), X_OFF, 1 - X_OFF)
    return np.log(r / (1 - r)).ravel()


def transfer(pb_src, u_src, pb_dst, mode):
    """Lleva una solución a otro T.

    pad: mismo instante absoluto, el resto con canales apagados (P_max(T) no
         decrece porque con Omega = 0 el estado no cambia).
    stretch: reescala el eje temporal (útil al acortar T).
    """
    xs = x_of(pb_src, u_src)
    xd = np.zeros((pb_dst.K, pb_dst.M))
    for k, ch in enumerate(pb_dst.chans):
        if ch not in pb_src.chans:
            continue
        src = xs[pb_src.chans.index(ch)]
        if mode == "pad":
            m = min(pb_src.M, pb_dst.M)
            xd[k, :m] = src[:m]
        else:
            ts = (np.arange(pb_src.M) + 0.5) / pb_src.M
            td = (np.arange(pb_dst.M) + 0.5) / pb_dst.M
            xd[k] = np.interp(td, ts, src)
    return u_of(pb_dst, xd)


def ladder_init(pb):
    sched = model.ladder_schedule(pb.n, pb.protocol, pb.Om_max, pb.eta)
    if pb.tau / 2 + sum(dur for _, dur in sched) > pb.T:
        return None
    return pb.u_from_schedule(sched, on=9.0, off=-9.0)


def run(pb, u0, maxiter=1500, stop_infid=1e-7):
    """L-BFGS sobre log(C). Para en cuanto 1 - F < stop_infid."""

    def cb(intermediate_result):
        if 1 - pb.last["F"] < stop_infid:
            raise StopIteration

    res = minimize(pb.cost_grad, np.asarray(u0, float), jac=True, method="L-BFGS-B",
                   callback=cb, options=dict(maxiter=maxiter, maxfun=3 * maxiter,
                                             ftol=1e-14, gtol=1e-11, maxcor=30))
    u = res.x
    pb.cost_grad(u)
    return u, dict(F=pb.last["F"], C=pb.last["C"], RS=pb.last["RS"], RL=pb.last["RL"],
                   nit=int(res.nit), nfev=int(res.nfev))


def multistart(pb, n_random=5, seed=0, extra=(), maxiter=1500):
    """Escalera (si cabe) + inicios aleatorios + inicios extra. Devuelve el mejor."""
    rng = np.random.default_rng(seed)
    starts = [("extra%d" % i, u) for i, u in enumerate(extra) if u is not None]
    lad = ladder_init(pb)
    if lad is not None:
        starts.append(("ladder", lad))
    for r in range(n_random):
        starts.append(("rand%d" % r, rng.normal(rng.uniform(-2, 1), 1.5, pb.K * pb.M)))
    best = None
    log = []
    for name, u0 in starts:
        u, info = run(pb, u0, maxiter=maxiter)
        info["start"] = name
        log.append(info)
        if best is None or info["F"] > best[1]["F"]:
            best = (u, info)
        if 1 - info["F"] < 1e-7:
            break
    return best[0], best[1], log
