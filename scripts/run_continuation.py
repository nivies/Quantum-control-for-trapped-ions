"""Etapa D: continuación en T por debajo de la escalera.

Parte de la mejor solución conocida cerca de T_seq (etapa C con umbral 0.9999)
y acorta T en pasos de 0.1 us, reescalando la solución anterior y
reoptimizando. Si P_n cae más de lo esperado prueba además arranques
aleatorios. Da P_max(T) densa en la zona donde se cruzan los umbrales.

Uso:  python -m scripts.run_continuation      (tras run_campaign)
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")

import json
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from fockctrl import model
from fockctrl.optimize import make_problem, multistart, run, transfer
from scripts.run_campaign import NS, PROTS, TGRID, key, load

OUT = Path("results/campaign")
STEP = 0.1


def chain(args):
    n, P = args
    tseq = model.t_seq(n, P)
    start = load(f"C_n{n}_{P}_thr0.9999")
    if start is None or start[1].get("T_star") is None:
        start = load("B_" + key(n, P, min(T for T in TGRID if T >= tseq + 1)))
        T0 = start[1]["T"]
    else:
        T0 = start[1]["T_star"]
    u_prev, pb_prev = start[0], make_problem(n, P, T0)
    F_prev = pb_prev.fidelity(u_prev)
    T_end = 0.8 * tseq
    Ts = sorted({round(T, 2) for T in np.arange(T0 - STEP, T_end, -STEP)}
                | {float(T) for T in TGRID if T_end <= T < T0}, reverse=True)
    out = []
    t0 = time.time()
    for T in Ts:
        pb = make_problem(n, P, T)
        u, info = run(pb, transfer(pb_prev, u_prev, pb, "stretch"), maxiter=2000)
        if info["F"] < F_prev - 0.02:                        # caída brusca: más arranques
            u2, info2, _ = multistart(pb, n_random=4, seed=int(T * 100) + n, extra=[u], maxiter=2000)
            if info2["F"] > info["F"]:
                u, info = u2, info2
        grid = load("B_" + key(n, P, T)) if T in TGRID else None
        if grid is not None and grid[1]["F"] > info["F"]:
            u, info = grid[0], dict(grid[1])
        info.update(n=n, P=P, T=T, M=pb.M, stage="D")
        np.savez(OUT / f"D_n{n}_{P}_T{T:.2f}.npz", u=u, info=json.dumps(info))
        out.append((T, info["F"]))
        u_prev, pb_prev, F_prev = u, pb, info["F"]
        if info["F"] < 0.5:
            break
    return n, P, out, time.time() - t0


def main():
    with Pool(9) as pool:
        for n, P, out, secs in pool.imap_unordered(chain, [(n, P) for n in NS for P in PROTS]):
            print(f"n={n} {P} ({secs:.0f}s): " + " ".join(f"{T:g}:{F:.4f}" for T, F in out[::5]), flush=True)


if __name__ == "__main__":
    main()
