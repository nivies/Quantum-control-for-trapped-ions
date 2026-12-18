"""Exporta los resultados a ficheros JSON {rows, meta} para la página de resultados.

Uso:  python -m scripts.export_web      (tras analyze y run_robust)
Salida: web/*.json
"""
import json
from pathlib import Path

import numpy as np

RES, WEB = Path("results"), Path("web")
REPO = "https://github.com/nivies/Quantum-control-for-trapped-ions"
CODE = Path(__file__).read_text()


def dump(name, rows, inputs):
    meta = [{"label": "export_web.py", "value": CODE, "type": "code", "lang": "python"},
            {"label": "Entrada", "value": ", ".join(inputs)},
            {"label": "Repositorio", "value": REPO}]
    with open(WEB / f"{name}.json", "w") as f:
        json.dump({"rows": rows, "meta": meta}, f, separators=(",", ":"))
    print(name, len(rows), "filas")


def main():
    WEB.mkdir(exist_ok=True)
    S = json.loads((RES / "summary.json").read_text())
    rob = json.loads((RES / "robust" / "robust.json").read_text())

    # P_n frente a T: pulsos libres y mejor V1-V4 del documento
    rows = []
    for r in S["curve"]:
        rows.append(dict(n=r["n"], protocolo=r["P"], T_us=r["T"], metodo="Pulsos libres",
                         Pn=round(r["Pn"], 7), infidelidad=max(1 - r["Pn"], 0.0)))
    for r in S["grid"]:
        if r["paper"] is not None:
            rows.append(dict(n=r["n"], protocolo=r["P"], T_us=r["T"], metodo="Mejor V1–V4 (documento)",
                             Pn=r["paper"], infidelidad=max(1 - r["paper"], 0.0)))
    dump("pn_vs_t", rows, ["results/summary.json (curve, grid)", "Cuadros 3–5 del documento"])

    # Tabla de comparación en la rejilla del documento
    rows = []
    for r in S["grid"]:
        if r["paper"] is None:
            continue
        rows.append(dict(id=f"n{r['n']}-{r['P']}-T{r['T']:g}", n=r["n"], protocolo=r["P"], T_us=r["T"],
                         Pn_documento=r["paper"], Pn_libre=round(r["Pn"], 7),
                         mejora=round(r["Pn"] - r["paper"], 4)))
    dump("comparacion", rows, ["results/summary.json (grid)", "Cuadros 3–5 del documento"])

    # Tiempo mínimo, frente a la escalera completa (P_n = 1) y frente a la escalera
    # con duraciones optimizadas para el mismo umbral (referencia justa)
    lad = {(r["n"], r["P"], r["thr"]): r["T"] for r in json.loads((RES / "ladder_baseline.json").read_text())}
    rows = []
    for r in S["tstar"]:
        Te = lad[(r["n"], r["P"], r["thr"])]
        Ts = r["T_star"]
        rows.append(dict(id=f"n{r['n']}-{r['P']}-{r['thr']}", n=r["n"], protocolo=r["P"], umbral=r["thr"],
                         T_min_us=None if Ts is None else round(Ts, 2),
                         T_escalera_umbral_us=round(Te, 2),
                         T_escalera_us=round(r["T_seq"], 2),
                         ahorro_pct=None if Ts is None else round(100 * (1 - Ts / Te), 1),
                         diferencia_pct=None if Ts is None else round(100 * (Ts / Te - 1), 1)))
    dump("tmin", rows, ["results/summary.json (tstar)", "results/ladder_baseline.json", "fockctrl/model.py (t_seq)"])

    # Soluciones seleccionadas (P_n >= 0.999 en el menor T)
    rows = []
    for s in S["selected"]:
        ide = S["ideal"][str(s["n"])]
        r6 = lambda v: round(v, 6)
        rows.append(dict(id=f"n{s['n']}-{s['P']}", n=s["n"], protocolo=s["P"], T_us=round(s["T"], 2),
                         Pn=r6(s["Pn"]), P_g=r6(s["Pg"]), P_e=r6(s["Pe"]), Pn_N_mas_30=r6(s["Pn_N_plus_30"]),
                         Pn_amp_menos2=r6(s["robust"]["amp-2%"]), Pn_amp_menos1=r6(s["robust"]["amp-1%"]),
                         Pn_amp_mas1=r6(s["robust"]["amp+1%"]), Pn_amp_mas2=r6(s["robust"]["amp+2%"]),
                         Pn_eta_menos2=r6(s["robust"]["eta-2%"]), Pn_eta_mas2=r6(s["robust"]["eta+2%"]),
                         W_min=round(s["wigner"]["W_min"], 3), W_00=round(s["wigner"]["W00"], 3),
                         delta=round(s["wigner"]["delta"], 3), regiones_neg=s["wigner"]["neg_regions"],
                         W_00_ideal=round(ide["W00"], 3), delta_ideal=round(ide["delta"], 3),
                         regiones_neg_ideal=ide["neg_regions"]))
    dump("seleccion", rows, ["results/summary.json (selected, ideal)"])

    # Pulsos de las soluciones seleccionadas
    rows = []
    for s in S["selected"]:
        for c in s["chans"]:
            for t, x in zip(s["t"], s["pulses"][c]):
                rows.append(dict(n=s["n"], protocolo=s["P"], canal=c, t_us=t, amplitud=x))
    dump("pulsos", rows, ["results/summary.json (selected)"])

    # Funciones de Wigner del protocolo P3 (rejilla 61 x 61, |x|, |p| <= 5).
    # Con P_n >= 0.999 los tres protocolos dan mapas indistinguibles.
    rows = []
    for s in (s for s in S["selected"] if s["P"] == "P3"):
        W = np.array(s["W"]["data"])
        L = s["W"]["L"]
        ax = np.linspace(-L, L, W.shape[0])
        for i, p in enumerate(ax):
            for j, x in enumerate(ax):
                rows.append(dict(n=s["n"], protocolo=s["P"], x=round(float(x), 3), p=round(float(p), 3),
                                 W=float(W[i, j])))
    dump("wigner", rows, ["results/summary.json (selected)"])

    # Robustez frente a errores de amplitud
    rows = []
    for r in rob:
        for name, vals in r["scan"].items():
            for e, v in zip(r["eps"], vals):
                rows.append(dict(n=r["n"], T_us=r["T"], pulso=name, error_amp=e, Pn=v,
                                 infidelidad=max(1 - v, 0.0)))
    dump("robustez", rows, ["results/robust/robust.json"])


if __name__ == "__main__":
    main()
