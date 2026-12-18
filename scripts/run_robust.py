"""Pulsos robustos a errores de amplitud (protocolo P3).

Coste: log( media_eps C(eps) ), eps en {-2 %, 0, +2 %} (error relativo común a
todos los canales).  Se compara P_n(eps) de tres soluciones al mismo T:
escalera secuencial, óptimo nominal y óptimo robusto.

Uso:  python -m scripts.run_robust     (tras run_campaign)
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")

import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from fockctrl import model
from fockctrl.optimize import make_problem, multistart, ladder_init

OUT = Path("results/robust")
EPS_TRAIN = (-0.02, 0.0, 0.02)
EPS_SCAN = np.round(np.linspace(-0.05, 0.05, 21), 4)


class Robust:
    def __init__(self, n, P, T):
        self.pbs = [make_problem(n, P, T, amp_scale=1 + e, log_cost=False) for e in EPS_TRAIN]

    def cost_grad(self, u):
        Cs, gs = zip(*(pb.cost_grad(u) for pb in self.pbs))
        C = float(np.mean(Cs))
        return np.log(C), np.mean(gs, axis=0) / C


def optimize_robust(rb, u0, maxiter=4000):
    res = minimize(rb.cost_grad, u0, jac=True, method="L-BFGS-B",
                   options=dict(maxiter=maxiter, maxfun=3 * maxiter, ftol=1e-15, gtol=1e-12, maxcor=30))
    return res.x, float(np.exp(res.fun))


def job(n):
    P = "P3"
    T = float(np.ceil(1.5 * model.t_seq(n, "P1")))          # cabe la escalera P1 y la P2
    pb = make_problem(n, P, T)
    u_lad = ladder_init(pb)
    u_nom, info_nom, _ = multistart(pb, n_random=3, seed=n, extra=[u_lad])
    rb = Robust(n, P, T)
    rng = np.random.default_rng(100 + n)
    cands = [u_nom, u_lad] + [rng.normal(rng.uniform(-2, 1), 1.5, pb.K * pb.M) for _ in range(6)]
    best = None
    for u0 in cands:
        u, Cbar = optimize_robust(rb, u0)
        if best is None or Cbar < best[1]:
            best = (u, Cbar)
    u_rob = best[0]
    scan = {"escalera": ladder_scan(n, P)}                   # escalera exacta, sin discretizar
    for name, u in (("optimo", u_nom), ("robusto", u_rob)):
        scan[name] = [make_problem(n, P, T, amp_scale=1 + e).fidelity(u) for e in EPS_SCAN]
    np.savez(OUT / f"robust_n{n}.npz", u_lad=u_lad, u_nom=u_nom, u_rob=u_rob, T=T)
    xs = {k: (make_problem(n, P, T).omegas(u) / model.OMEGA_MAX).round(4).tolist()
          for k, u in (("optimo", u_nom), ("robusto", u_rob))}
    return dict(n=n, P=P, T=T, eps=EPS_SCAN.tolist(), scan=scan, mean_C_robust=best[1], pulses=xs,
                t=((np.arange(pb.M) + 0.5) * pb.dt).round(4).tolist(), chans=list(pb.chans))


def ladder_scan(n, P="P3"):
    return [model.ladder_fidelity(n, P, amp_scale=1 + e) for e in EPS_SCAN]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if "--ladder-only" in sys.argv:                          # rehace solo la curva de la escalera
        res = json.loads((OUT / "robust.json").read_text())
        for r in res:
            r["scan"]["escalera"] = ladder_scan(r["n"], r["P"])
        (OUT / "robust.json").write_text(json.dumps(res))
        report(res)
        return
    with Pool(3) as pool:
        res = pool.map(job, (1, 3, 5))
    with open(OUT / "robust.json", "w") as f:
        json.dump(res, f)
    report(res)


def report(res):
    for r in res:
        i0, i2 = list(r["eps"]).index(0.0), list(r["eps"]).index(0.02)
        print(f"n={r['n']} T={r['T']}: " + "  ".join(
            f"{k}: P(0)={v[i0]:.6f} P(+2%)={v[i2]:.6f}" for k, v in r["scan"].items()))


if __name__ == "__main__":
    main()
