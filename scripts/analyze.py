"""Análisis de la campaña: tablas, robustez, convergencia en N, Wigner y figuras.

Uso:  python -m scripts.analyze
Salida: results/summary.json, results/*.csv, figures/*.png
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "4")

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import qutip
from scipy import ndimage

from fockctrl import model
from fockctrl.optimize import make_problem
from scripts.run_campaign import NS, PROTS, TGRID, THRESH, key, load

RES, FIG = Path("results"), Path("figures")

# Mejor P_n entre V1-V4 de los Cuadros 3-5 del documento (T en us)
PAPER = {
    "P1": {1: {5: .3785, 10: .8764, 20: .9857, 40: .9811, 80: .9721},
           3: {5: .0016, 10: .0616, 20: .5152, 40: .5913, 80: .6742},
           5: {5: .0000, 10: .0005, 20: .1708, 40: .4604, 80: .5273}},
    "P2": {1: {5: .5359, 10: 1.0, 20: 1.0, 40: 1.0, 80: 1.0},
           3: {5: .0261, 10: .2992, 20: .8059, 40: .8059, 80: .9441},
           5: {5: .0006, 10: .0807, 20: .4708, 40: .5787, 80: .6205}},
    "P3": {1: {5: .5359, 10: 1.0, 20: 1.0, 40: 1.0, 80: 1.0},
           3: {5: .0261, 10: .2995, 20: .8059, 40: .7949, 80: .9507},
           5: {5: .0006, 10: .0807, 20: .4371, 40: .6344, 80: .6409}},
}
COL = {1: "#0b4f8a", 3: "#2a9d8f", 5: "#c1121f"}


def all_solutions(n, P):
    """Todas las soluciones guardadas de (n, P): etapas B, C y D. Lista de (T, F, u)."""
    sols = []
    for T in TGRID:
        r = load("B_" + key(n, P, T))
        sols.append((float(T), r[1]["F"], r[0]))
    for thr in THRESH:
        r = load(f"C_n{n}_{P}_thr{thr:g}")
        if r and r[1].get("T_star") is not None:
            sols.append((float(r[1]["T_star"]), r[1]["F"], r[0]))
    for f in sorted(Path("results/campaign").glob(f"D_n{n}_{P}_T*.npz")):
        z = np.load(f)
        info = json.loads(str(z["info"]))
        sols.append((float(info["T"]), info["F"], z["u"]))
    return sols


def best_at(sols, T):
    c = [s for s in sols if abs(s[0] - T) < 1e-9]
    return max(c, key=lambda s: s[1])


def t_min(sols, thr):
    ok = [s for s in sols if s[1] >= thr]
    return min(ok, key=lambda s: (s[0], -s[1])) if ok else None


def state_T(n, P, T, u, **kw):
    pb = make_problem(n, P, T, **kw)
    return pb, pb.evolve(u)[-1]


def populations(pb, psi):
    d = pb.N + 1
    return float(abs(psi[pb.n]) ** 2), float(abs(psi[d + pb.n]) ** 2)


def wigner_metrics(n, P, T, u, L=5.0, npts=121):
    pb, psi = state_T(n, P, T, u)
    d = pb.N + 1
    ps = psi.reshape(2, d)
    rho = ps[0][:, None] * ps[0].conj()[None, :] + ps[1][:, None] * ps[1].conj()[None, :]
    x = np.linspace(-L, L, npts)
    W = qutip.wigner(qutip.Qobj(rho), x, x)          # g = sqrt(2): x = (a + a^dag)/sqrt(2)
    dA = (x[1] - x[0]) ** 2
    lab, nneg = ndimage.label(W < -1e-3)
    w00 = float(qutip.wigner(qutip.Qobj(rho), np.array([0.0]), np.array([0.0]))[0, 0])
    return x, W, dict(W_min=float(W.min()), W00=w00, delta=float(np.sum(np.abs(W)) * dA - 1),
                      neg_regions=int(nneg), norm=float(W.sum() * dA))


def ideal_wigner(n, L=5.0, npts=121):
    x = np.linspace(-L, L, npts)
    W = qutip.wigner(qutip.fock_dm(40, n), x, x)
    dA = (x[1] - x[0]) ** 2
    lab, nneg = ndimage.label(W < -1e-3)
    return dict(W_min=float(W.min()), W00=float(W[npts // 2, npts // 2]),
                delta=float(np.sum(np.abs(W)) * dA - 1), neg_regions=int(nneg))


def robustness(n, P, T, u):
    out = {}
    for eps in (-0.02, -0.01, 0.01, 0.02):
        pb = make_problem(n, P, T, amp_scale=1 + eps)
        out[f"amp{eps:+.0%}"] = pb.fidelity(u)
    for eps in (-0.02, 0.02):
        pb = make_problem(n, P, T, eta=model.ETA * (1 + eps))
        out[f"eta{eps:+.0%}"] = pb.fidelity(u)
    return out


def main():
    RES.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    S = {"params": dict(eta=model.ETA, Omega_max_rad_per_us=model.OMEGA_MAX,
                        Omega_max_note="2*pi*300 kHz", dt_us=0.2, tau_ramp_us=0.2,
                        lam_s=1e-5, lam_E=0.0, lam_L=1e-3, N="n+10", grid_T_us=list(TGRID)),
         "grid": [], "tstar": [], "selected": [], "ideal": {}}

    # --------------------------------------------------------- rejilla en T
    S["curve"] = []
    SOL = {(n, P): all_solutions(n, P) for n in NS for P in PROTS}
    for n in NS:
        for P in PROTS:
            sols = SOL[(n, P)]
            for T in TGRID:
                T_, F, u = best_at(sols, float(T))
                pb, psi = state_T(n, P, T, u)
                pg, pe = populations(pb, psi)
                S["grid"].append(dict(n=n, P=P, T=T, Pn=pb.fidelity(u), Pg=pg, Pe=pe,
                                      paper=PAPER[P][n].get(T)))
            # curva P_max(T): mejor valor por T, forzada a no decrecer (rellenar con ceros)
            byT = {}
            for T_, F, _ in sols:
                byT[round(T_, 2)] = max(F, byT.get(round(T_, 2), 0.0))
            run_max = 0.0                                  # P_max(T) no decrece: con Omega = 0
            for T_ in sorted(byT):                         # el estado no cambia (relleno exacto)
                run_max = max(run_max, byT[T_])
                S["curve"].append(dict(n=n, P=P, T=T_, Pn=run_max))
    with open(RES / "grid.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(S["grid"][0].keys()))
        wr.writeheader()
        wr.writerows(S["grid"])

    # --------------------------------------------------------- tiempo mínimo
    for n in NS:
        for P in PROTS:
            for thr in THRESH:
                best = t_min(SOL[(n, P)], thr)
                S["tstar"].append(dict(n=n, P=P, thr=thr, T_star=None if best is None else best[0],
                                       Pn=None if best is None else best[1],
                                       T_seq=model.t_seq(n, P), T_seq_P1=model.t_seq(n, "P1"),
                                       T_seq_P2=model.t_seq(n, "P2")))
    with open(RES / "tstar.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(S["tstar"][0].keys()))
        wr.writeheader()
        wr.writerows(S["tstar"])

    # --------------------------------------------- soluciones seleccionadas
    # Para cada n y protocolo: la solución más corta con P_n >= 0.999
    for n in NS:
        S["ideal"][n] = ideal_wigner(n)
        for P in PROTS:
            best = t_min(SOL[(n, P)], 0.999)
            if best is None:
                continue
            T, _, u = best
            info = dict(F=make_problem(n, P, T).fidelity(u))
            pb, psi = state_T(n, P, T, u)
            pg, pe = populations(pb, psi)
            pbN = make_problem(n, P, T, N=n + 30)
            FN = pbN.fidelity(u)
            x, W, wm = wigner_metrics(n, P, T, u)
            xs = pb.omegas(u) / pb.Om_max
            S["selected"].append(dict(
                n=n, P=P, T=T, Pn=info["F"], Pg=pg, Pe=pe, Pn_N_plus_30=FN,
                robust=robustness(n, P, T, u), wigner=wm, chans=list(pb.chans),
                t=((np.arange(pb.M) + 0.5) * pb.dt).round(4).tolist(),
                pulses={c: xs[k].round(4).tolist() for k, c in enumerate(pb.chans)},
                W=dict(L=5.0, n=W.shape[0], data=W[::2, ::2].round(4).tolist())))
            np.savez(RES / f"best_n{n}_{P}.npz", u=u, t=np.arange(pb.M) * pb.dt,
                     omega=pb.omegas(u), chans=np.array(pb.chans), T=T)

    with open(RES / "summary.json", "w") as f:
        json.dump(S, f)
    figures(S)
    report(S)


# ------------------------------------------------------------------ figuras
def figures(S):
    g = S["grid"]
    fig, axs = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, P in zip(axs, PROTS):
        for n in NS:
            rows = [r for r in S["curve"] if r["n"] == n and r["P"] == P]
            T = [r["T"] for r in rows]
            ax.semilogy(T, [max(1 - r["Pn"], 1e-8) for r in rows], ".-", ms=3, c=COL[n], label=f"n={n} libre")
            pr = PAPER[P][n]
            ax.semilogy(list(pr), [max(1 - v, 1e-8) for v in pr.values()], "x--", c=COL[n], alpha=.6,
                        label=f"n={n} V1–V4")
            ax.axvline(model.t_seq(n, P), c=COL[n], ls=":", lw=1)
        ax.set_title(P)
        ax.set_xlabel("T [µs]")
        ax.grid(alpha=.3)
    axs[0].set_ylabel("1 − P_n")
    axs[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "infidelity_vs_T.png", dpi=150)
    plt.close(fig)

    lad_path = RES / "ladder_baseline.json"
    lad = {(r["n"], r["P"], r["thr"]): r["T"] for r in json.loads(lad_path.read_text())} if lad_path.exists() else {}
    fig, ax = plt.subplots(figsize=(7, 4))
    w = 0.25
    for i, P in enumerate(PROTS):
        ts = [next(r["T_star"] for r in S["tstar"] if r["n"] == n and r["P"] == P and r["thr"] == 0.999)
              for n in NS]
        xs = np.arange(3) + (i - 1) * w
        ax.bar(xs, [t or 0 for t in ts], w, label=f"{P} libre (P≥0.999)")
        if lad:
            ax.plot(xs, [lad[(n, P, 0.999)] for n in NS], "k_", ms=18, mew=2,
                    label="escalera ajustada a 0.999" if i == 0 else None)
    ax.set_xticks(range(3), [f"n={n}" for n in NS])
    ax.set_ylabel("T mínimo [µs]")
    ax.set_title("Tiempo mínimo para P ≥ 0.999 frente a la escalera secuencial")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "tmin_vs_ladder.png", dpi=150)
    plt.close(fig)

    sel = S["selected"]
    fig, axs = plt.subplots(len(sel) // 3, 3, figsize=(13, 2.6 * (len(sel) // 3)), squeeze=False)
    cc = {"c": "#555", "b": "#2a6fdb", "r": "#d6404e"}
    names = {"c": "carrier", "b": "azul", "r": "roja"}
    for ax, s in zip(axs.ravel(), sel):
        for c in s["chans"]:
            ax.step(s["t"], s["pulses"][c], where="mid", c=cc[c], label=names[c])
        ax.set_title(f"n={s['n']} {s['P']}  T={s['T']:.2f} µs  P={s['Pn']:.5f}", fontsize=9)
        ax.set_ylim(-.05, 1.05)
    handles = [plt.Line2D([], [], c=cc[c], label=names[c]) for c in "cbr"]
    fig.legend(handles=handles, loc="upper center", ncol=3, fontsize=9, frameon=False)
    for ax in axs[-1]:
        ax.set_xlabel("t [µs]")
    fig.text(0.005, 0.5, "Ω / Ω_max", rotation=90, va="center")
    fig.tight_layout(rect=(0.01, 0, 1, 0.97))
    fig.savefig(FIG / "pulses_tstar.png", dpi=150)
    plt.close(fig)

    fig, axs = plt.subplots(len(sel) // 3, 3, figsize=(10, 3.3 * (len(sel) // 3)), squeeze=False)
    for ax, s in zip(axs.ravel(), sel):
        W = np.array(s["W"]["data"])
        L = s["W"]["L"]
        m = np.abs(W).max()
        ax.imshow(W, extent=[-L, L, -L, L], origin="lower", cmap="RdBu_r", vmin=-m, vmax=m)
        wm = s["wigner"]
        ax.set_title(f"n={s['n']} {s['P']}: Wmin={wm['W_min']:.3f} δ={wm['delta']:.3f}", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "wigner_tstar.png", dpi=150)
    plt.close(fig)


def report(S):
    print("\n== P_n en la rejilla del documento: libre vs mejor V1-V4 ==")
    for r in S["grid"]:
        if r["paper"] is not None:
            print(f"n={r['n']} {r['P']} T={r['T']:>4g}: libre {r['Pn']:.6f}   V1-V4 {r['paper']:.4f}")
    print("\n== Tiempo mínimo ==")
    for r in S["tstar"]:
        ts = f"{r['T_star']:.2f}" if r["T_star"] else "  -  "
        print(f"n={r['n']} {r['P']} P>={r['thr']}: T*={ts} us  (T_seq {r['T_seq']:.2f})")
    print("\n== Seleccionadas (P>=0.999 en T*) ==")
    for s in S["selected"]:
        print(f"n={s['n']} {s['P']} T={s['T']:.2f}: P={s['Pn']:.6f} N+30 {s['Pn_N_plus_30']:.6f} "
              f"rob {json.dumps({k: round(v, 4) for k, v in s['robust'].items()})} W {s['wigner']}")
    print("\n== Wigner ideal ==", S["ideal"])


if __name__ == "__main__":
    main()
