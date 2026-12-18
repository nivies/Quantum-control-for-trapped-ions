"""Referencia secuencial: escalera con duraciones optimizadas para cada umbral.

Uso:  python -m scripts.run_ladder_baseline
Salida: results/ladder_baseline.json  (P3 usa la escalera azul/roja de P2)
"""
import json
from pathlib import Path

from fockctrl import ladder, model


def main():
    out = []
    for n in (1, 3, 5):
        for P in ("P1", "P2"):
            for thr in (0.99, 0.999, 0.9999):
                T, Pn, d = ladder.min_time(n, P, thr)
                out.append(dict(n=n, P=P, thr=thr, T=T, Pn=Pn, d=d.tolist()))
                print(f"n={n} {P} umbral={thr}: T={T:.3f} us (escalera completa {model.t_seq(n, P):.3f})")
    out += [dict(r, P="P3") for r in out if r["P"] == "P2"]
    Path("results/ladder_baseline.json").write_text(json.dumps(out))


if __name__ == "__main__":
    main()
