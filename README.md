# Control óptimo de estados de Fock en un ion atrapado

Optimización de pulsos láser **libres** (amplitud constante a trozos, sin forma prefijada) para llevar el movimiento de un ion atrapado de |g, 0⟩ al estado de Fock |n⟩, con n = 1, 3, 5. El modelo y los protocolos son los del documento «Preparación de estados de Fock de un ion atrapado mediante pulsos láser optimizados» (1 de diciembre de 2026). Aquí se sustituyen sus formas de pulso V1–V4 por controles libres con gradiente exacto (GRAPE).

## Resultados principales

1. **Por encima del tiempo de la escalera, los pulsos libres alcanzan Pₙ ≈ 1 en los tres protocolos.** Las formas V1–V4 no lo conseguían: por ejemplo, con n = 5, P3 y 40 µs, el documento daba 0.6344 y los pulsos libres 0.9999999.
2. **Por debajo de ese tiempo, la mejora es modesta.** Con amplitud acotada y sin fase, la escalera de pulsos π ya está cerca del límite de velocidad. La referencia justa es la escalera secuencial con las duraciones optimizadas para el mismo umbral. Frente a ella, los pulsos libres acortan el tiempo un **7.5 %** para Pₙ ≥ 0.99, un **4 %** para Pₙ ≥ 0.999 y un **2 %** para Pₙ ≥ 0.9999 (n = 3 y n = 5, protocolos P2 y P3).
3. **Los pulsos óptimos son de todo o nada.** Cada canal está a Ω_max o apagado, y la ganancia viene de **solapar las bandas azul y roja** en cada relevo. En P3 el carrier queda apagado, así que P3 coincide con P2.
4. **Para n = 1 no hay ganancia.** Un solo pulso π azul a amplitud máxima ya es óptimo. Las rampas de 0.2 µs de los pulsos libres les cuestan unas 0.2 µs, y por eso quedan un 2 % por detrás de la escalera ideal, que conmuta de forma instantánea.
5. **Las funciones de Wigner coinciden con las del estado de Fock ideal.** W(0,0) = −0.318 ≈ −1/π, y el volumen negativo δ = 0.425, 0.976 y 1.381 frente a 0.426, 0.977 y 1.383. El número de regiones negativas es n en cada caso.
6. **Robustez.** Optimizar contra un error de amplitud de ±2 % apenas mejora: con n = 5 y un error de +2 %, Pₙ pasa de 0.99508 a 0.99524. La hipótesis es que, sin control de fase, no se pueden compensar errores de amplitud como hacen los pulsos compuestos (BB1 y similares).
7. **Convergencia.** Ampliar el espacio de Fock en 30 niveles cambia Pₙ en menos de 10⁻¹³.

### Tiempo mínimo para Pₙ ≥ umbral

«Escalera ajustada»: un canal a la vez a Ω_max, cambios instantáneos y duraciones optimizadas para el umbral (`fockctrl/ladder.py`). «Escalera completa»: pulsos π exactos, que dan Pₙ = 1.

| n | Protocolo | Umbral | T libre (µs) | Escalera ajustada (µs) | Escalera completa (µs) | Diferencia |
|---|---|---|---|---|---|---|
| 1 | P1 | 0.99 | 10.16 | 10.61 | 11.23 | −4.3 % |
| 1 | P1 | 0.999 | 10.74 | 11.03 | 11.23 | −2.6 % |
| 1 | P1 | 0.9999 | 11.05 | 11.17 | 11.23 | −1.0 % |
| 1 | P2 / P3 | 0.99 | 9.16 | 8.95 | 9.56 | +2.3 % |
| 1 | P2 / P3 | 0.999 | 9.57 | 9.37 | 9.56 | +2.1 % |
| 1 | P2 / P3 | 0.9999 | 9.71 | 9.50 | 9.56 | +2.2 % |
| 3 | P1 | 0.99 | 24.58 | 26.00 | 26.84 | −5.5 % |
| 3 | P1 | 0.999 | 25.86 | 26.58 | 26.84 | −2.7 % |
| 3 | P1 | 0.9999 | 26.68 | 26.76 | 26.84 | −0.3 % |
| 3 | P2 / P3 | 0.99 | 19.43 | 21.02 | 21.84 | −7.5 % |
| 3 | P2 / P3 | 0.999 | 20.66 | 21.58 | 21.84 | −4.3 % |
| 3 | P2 / P3 | 0.9999 | 21.29 | 21.76 | 21.84 | −2.2 % |
| 5 | P1 | 0.99 | 36.54 | 38.28 | 39.23 | −4.6 % |
| 5 | P1 | 0.999 | 38.24 | 38.93 | 39.23 | −1.8 % |
| 5 | P1 | 0.9999 | 39.34 | 39.14 | 39.23 | +0.5 % |
| 5 | P2 / P3 | 0.99 | 27.77 | 29.98 | 30.90 | −7.4 % |
| 5 | P2 / P3 | 0.999 | 29.37 | 30.61 | 30.90 | −4.1 % |
| 5 | P2 / P3 | 0.9999 | 30.27 | 30.81 | 30.90 | −1.7 % |

El tiempo libre se busca por continuación en pasos de 0.1 µs y por bisección, así que su resolución es de unos 0.1 µs.

### Comparación con el documento (P3)

| n | T (µs) | Pₙ V1–V4 | Pₙ libre |
|---|---|---|---|
| 1 | 5 | 0.5359 | 0.5031 |
| 1 | 10 | 1.0000 | 1.0000 |
| 3 | 10 | 0.2995 | 0.3641 |
| 3 | 20 | 0.8059 | 0.9958 |
| 3 | 40 | 0.7949 | 1.0000 |
| 3 | 80 | 0.9507 | 1.0000 |
| 5 | 10 | 0.0807 | 0.0912 |
| 5 | 20 | 0.4371 | 0.6759 |
| 5 | 40 | 0.6344 | 1.0000 |
| 5 | 80 | 0.6409 | 1.0000 |

A 5 µs las formas del documento ganan por poco porque no tienen rampas. Las tablas completas, con los tres protocolos, están en `results/grid.csv` y `web/comparacion.json`.

![Error frente a T](figures/infidelity_vs_T.png)
![Tiempo mínimo](figures/tmin_vs_ladder.png)
![Pulsos óptimos](figures/pulses_tstar.png)
![Funciones de Wigner](figures/wigner_tstar.png)

## Modelo y método

- **Hamiltoniano.** Cuadro de interacción, RWA y primer orden en Lamb–Dicke: H(t) = Σₖ Ωₖ(t) Hₖ, con los canales carrier, roja y azul. Parámetros: η = 0.1743 y Ω_max = 2π × 300 kHz (el valor que encaja con que P2 llegue a P₁ = 1 en 10 µs en el documento). Espacio de Fock truncado en N = n + 10.
- **Controles.** Amplitud constante en intervalos de 0.2 µs, Ωₖʲ = Ω_max · w(tⱼ) · σ(uₖʲ). La sigmoide σ garantiza 0 ≤ Ω ≤ Ω_max, y w son rampas sin² de 0.2 µs al principio y al final. No hay fase.
- **Coste.** log[(1 − Pₙ) + 10⁻⁵ R_suavidad + 10⁻³ R_fuga], con Pₙ = ⟨ψ(T)| 1 ⊗ |n⟩⟨n| |ψ(T)⟩ sin fijar el qubit. R_fuga es la población media en los tres niveles más altos del espacio truncado.
- **Gradiente exacto.** Se diagonaliza el hamiltoniano de cada intervalo (real y simétrico) y la derivada de Fréchet de la exponencial se evalúa en su base propia. Se comprueba contra diferencias finitas en `tests/test_gradient.py`.
- **Búsqueda** (`scripts/run_campaign.py`, `scripts/run_continuation.py`), en cuatro etapas:
  - **A.** En cada (n, protocolo, T) de una rejilla de 15 tiempos entre 2.5 y 80 µs: L-BFGS partiendo de la escalera de pulsos π y de 10 arranques aleatorios.
  - **B.** Barrido en T con arranques en caliente: relleno con canales apagados al alargar y reescalado al acortar. P3 arranca también desde las soluciones de P1 y P2.
  - **C.** Bisección en T para cada umbral.
  - **D.** Continuación hacia T menores en pasos de 0.1 µs, desde la solución en el tiempo de la escalera.

  La curva Pₘₐₓ(T) es la envolvente monótona de todas las etapas. Es una cota inferior válida porque con Ω = 0 el estado no cambia.
- **Robustez** (`scripts/run_robust.py`). En P3 y con T = ⌈1.5 · T_escalera(P1)⌉, se minimiza el coste medio con las amplitudes escaladas por 0.98, 1 y 1.02.

## Estructura

```
fockctrl/      modelo, coste y gradiente (GRAPE), optimizador, escalera de referencia
scripts/       campaña (A-C), continuación (D), robustez, análisis y exportación web
tests/         comprobación del gradiente
results/       soluciones (.npz con los controles u), tablas CSV y summary.json
figures/       figuras PNG
web/           datos JSON de la página de resultados y su código (web/page)
logs/          registros de las ejecuciones
```

Cada `results/campaign/*.npz` guarda los controles `u`. Las amplitudes se obtienen con `make_problem(n, P, T).omegas(u)`, de `fockctrl.optimize`.

## Reproducir

```bash
uv venv .venv && VIRTUAL_ENV=.venv uv pip install -r requirements.txt
.venv/bin/python -m tests.test_gradient
.venv/bin/python -m scripts.run_campaign        # ~40 min en 16 núcleos
.venv/bin/python -m scripts.run_continuation    # ~7 min
.venv/bin/python -m scripts.run_robust          # ~45 min
.venv/bin/python -m scripts.run_ladder_baseline # escalera de referencia, segundos
.venv/bin/python -m scripts.analyze
.venv/bin/python -m scripts.export_web
```

## Limitaciones y siguientes pasos

- **El modelo es el del documento.** La RWA ignora el acoplamiento no resonante entre láseres encendidos a la vez, que sería relevante justo en los solapamientos azul/roja que dan la ganancia, y se trunca a primer orden en η. Hace falta comprobar los pulsos en un modelo completo con la frecuencia de la trampa.
- **No hay control de fase.** Añadirlo probablemente permitiría pulsos robustos y algo más rápidos.
- **Rampas y resolución.** Las rampas de 0.2 µs y la resolución de 0.2 µs son una elección. Sin rampas, los pulsos libres ganarían unas 0.2 µs en todos los casos.
