"""Campaña de optimización de pulsos libres para estados de Fock |n>.

Etapa A  arranques independientes (escalera + aleatorios) en cada (n, P, T).
Etapa B  barrido en T: hacia arriba con 'pad' (P_max no decrece) y hacia abajo
         con 'stretch', reoptimizando y quedándose con el mejor.
Etapa C  tiempo mínimo T* para P_n >= umbral, por bisección con arranques en
         caliente desde la solución de mayor T.

Uso:  python -m scripts.run_campaign [--quick]
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import json
import zlib
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from fockctrl import model
from fockctrl.optimize import make_problem, multistart, run, transfer

OUT = Path("results/campaign")
NS = (1, 3, 5)
PROTS = ("P1", "P2", "P3")
TGRID = (2.5, 5, 7.5, 10, 12.5, 15, 17.5, 20, 25, 30, 35, 40, 50, 60, 80)
THRESH = (0.99, 0.999, 0.9999)


def key(n, P, T):
    return f"n{n}_{P}_T{T:g}"


def save(name, u, info):
    np.savez(OUT / f"{name}.npz", u=u, info=json.dumps(info))


def load(name):
    f = OUT / f"{name}.npz"
    if not f.exists():
        return None
    z = np.load(f)
    return z["u"], json.loads(str(z["info"]))


# ---------------------------------------------------------------- etapa A
def stage_a(args):
    n, P, T, n_random = args
    name = "A_" + key(n, P, T)
    if load(name):
        return name
    pb = make_problem(n, P, T)
    t0 = time.time()
    u, info, log = multistart(pb, n_random=n_random, seed=zlib.crc32(name.encode()))
    info = dict(info)
    info.update(n=n, P=P, T=T, M=pb.M, secs=time.time() - t0, starts=log)
    save(name, u, info)
    return name


# ---------------------------------------------------------------- etapa B
def stage_b(args):
    n, P = args
    if all((OUT / f"B_{key(n, P, T)}.npz").exists() for T in TGRID):
        return n, P
    best = {}
    for T in TGRID:
        best[T] = load("A_" + key(n, P, T))
    # P3 contiene a P1 y a P2 (basta apagar un canal): parte también de sus soluciones
    if P == "P3":
        for T in TGRID:
            pb = make_problem(n, P, T)
            for Q in ("P1", "P2"):
                other = load("B_" + key(n, Q, T))
                if other is None or other[1]["F"] <= best[T][1]["F"] or 1 - best[T][1]["F"] < 1e-7:
                    continue
                u, info = run(pb, transfer(make_problem(n, Q, T), other[0], pb, "pad"), maxiter=2500)
                if info["F"] > best[T][1]["F"]:
                    info.update(n=n, P=P, T=T, M=pb.M, start="desde " + Q)
                    best[T] = (u, info)
    # hacia arriba: pad desde el T anterior
    for i in range(1, len(TGRID)):
        Tp, T = TGRID[i - 1], TGRID[i]
        if 1 - best[T][1]["F"] < 1e-7:
            continue
        pbp, pb = make_problem(n, P, Tp), make_problem(n, P, T)
        u0 = transfer(pbp, best[Tp][0], pb, "pad")
        u, info = run(pb, u0, maxiter=2500)
        if info["F"] > best[T][1]["F"]:
            info.update(n=n, P=P, T=T, M=pb.M, start="pad<-%g" % Tp)
            best[T] = (u, info)
    # hacia abajo: stretch desde el T siguiente
    for i in range(len(TGRID) - 2, -1, -1):
        T, Tn = TGRID[i], TGRID[i + 1]
        if 1 - best[T][1]["F"] < 1e-7:
            continue
        pbn, pb = make_problem(n, P, Tn), make_problem(n, P, T)
        u0 = transfer(pbn, best[Tn][0], pb, "stretch")
        u, info = run(pb, u0, maxiter=2500)
        if info["F"] > best[T][1]["F"]:
            info.update(n=n, P=P, T=T, M=pb.M, start="stretch<-%g" % Tn)
            best[T] = (u, info)
    for T in TGRID:
        save("B_" + key(n, P, T), *best[T])
    return n, P


# ---------------------------------------------------------------- etapa C
def stage_c(args):
    n, P, thr, n_bisect = args
    name = f"C_n{n}_{P}_thr{thr:g}"
    if load(name):
        return name
    grid = {T: load("B_" + key(n, P, T)) for T in TGRID}
    ok = [T for T in TGRID if grid[T][1]["F"] >= thr]
    if not ok:
        save(name, np.zeros(1), dict(n=n, P=P, thr=thr, T_star=None))
        return name
    hi = min(ok)
    lower = [T for T in TGRID if T < hi]
    lo = max(lower) if lower else 0.5
    u_hi, info_hi = grid[hi]
    T_hi = hi
    for _ in range(n_bisect):
        Tm = 0.5 * (lo + T_hi)
        pb_hi, pb = make_problem(n, P, T_hi), make_problem(n, P, Tm)
        u0 = transfer(pb_hi, u_hi, pb, "stretch")
        u, info = run(pb, u0, maxiter=2500)
        if info["F"] < thr:                       # segundo intento: arranques extra
            u2, info2, _ = multistart(pb, n_random=3, seed=int(Tm * 1000), extra=[u])
            if info2["F"] > info["F"]:
                u, info = u2, info2
        if info["F"] >= thr:
            T_hi, u_hi, info_hi = Tm, u, info
        else:
            lo = Tm
    info_hi.update(n=n, P=P, thr=thr, T_star=T_hi, T_lo=lo, T=T_hi,
                   M=make_problem(n, P, T_hi).M,
                   T_seq_P1=model.t_seq(n, "P1"), T_seq_P2=model.t_seq(n, "P2"))
    save(name, u_hi, info_hi)
    return name


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--procs", type=int, default=15)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    n_random = 2 if a.quick else 10
    n_bisect = 3 if a.quick else 7
    t0 = time.time()
    with Pool(a.procs) as pool:
        jobs = [(n, P, T, n_random) for n in NS for P in PROTS for T in TGRID]
        jobs.sort(key=lambda j: -j[0] * j[2])                 # los caros primero
        for i, name in enumerate(pool.imap_unordered(stage_a, jobs), 1):
            print(f"[A {i}/{len(jobs)} {time.time() - t0:6.0f}s] {name}", flush=True)
        for group in (("P1", "P2"), ("P3",)):                  # P3 usa los B de P1 y P2
            for n, P in pool.imap_unordered(stage_b, [(n, P) for n in NS for P in group]):
                print(f"[B {time.time() - t0:6.0f}s] n={n} {P}", flush=True)
        jobs = [(n, P, thr, n_bisect) for n in NS for P in PROTS for thr in THRESH]
        for name in pool.imap_unordered(stage_c, jobs):
            print(f"[C {time.time() - t0:6.0f}s] {name}", flush=True)
    print("hecho en %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
