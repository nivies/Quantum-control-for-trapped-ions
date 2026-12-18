"""Modelo físico: ion con un qubit {g, e} y un modo de movimiento truncado en N.

Hamiltoniano en el cuadro de interacción, RWA y primer orden en Lamb-Dicke (hbar = 1):

    H(t) = sum_k Omega_k(t) H_k
    H_c = 1/2 (s+ + s-)
    H_r = eta/2 (s+ a + s- a^dag)
    H_b = eta/2 (s+ a^dag + s- a)

Base: |q, m> -> índice q * (N + 1) + m, con q = 0 (g), 1 (e).
Unidades: tiempo en microsegundos, frecuencias angulares en rad/us.
"""
import numpy as np

ETA = 0.1743
OMEGA_MAX = 2 * np.pi * 0.3          # 2 pi x 300 kHz en rad/us

PROTOCOLS = {"P1": ("c", "r"), "P2": ("b", "r"), "P3": ("c", "b", "r")}


def control_ops(N, eta=ETA):
    d = N + 1
    a = np.diag(np.sqrt(np.arange(1, d)), 1).astype(complex)
    sp = np.array([[0, 0], [1, 0]], dtype=complex)       # |e><g|
    sm = sp.conj().T
    I = np.eye(d)
    return {
        "c": 0.5 * np.kron(sp + sm, I),
        "r": 0.5 * eta * (np.kron(sp, a) + np.kron(sm, a.conj().T)),
        "b": 0.5 * eta * (np.kron(sp, a.conj().T) + np.kron(sm, a)),
    }


def diag_proj(N, levels, qubits=(0, 1)):
    d = N + 1
    P = np.zeros(2 * d)
    for q in qubits:
        for m in levels:
            if 0 <= m <= N:
                P[q * d + m] = 1.0
    return P


def ground(N):
    psi = np.zeros(2 * (N + 1), dtype=complex)
    psi[0] = 1.0
    return psi


def t_seq(n, protocol, Om=OMEGA_MAX, eta=ETA):
    """Duración de la escalera secuencial de pulsos pi (un canal a la vez).

    P1: carrier pi + roja pi por fonón.  P2 y P3: azul y roja alternadas,
    cada pulso añade un fonón (sin carrier).
    """
    side = np.pi / (eta * Om) * np.sum(1 / np.sqrt(np.arange(1, n + 1)))
    if protocol == "P1":
        return n * np.pi / Om + side
    return side


def ladder_schedule(n, protocol, Om=OMEGA_MAX, eta=ETA):
    """Lista de (canal, duración) de la escalera secuencial."""
    seq = []
    if protocol == "P1":
        for j in range(1, n + 1):
            seq.append(("c", np.pi / Om))
            seq.append(("r", np.pi / (eta * Om * np.sqrt(j))))
    else:
        for j in range(1, n + 1):
            ch = "b" if j % 2 == 1 else "r"
            seq.append((ch, np.pi / (eta * Om * np.sqrt(j))))
    return seq


def ladder_fidelity(n, protocol, amp_scale=1.0, N=None, Om=OMEGA_MAX, eta=ETA):
    """P_n exacta de la escalera de pulsos cuadrados (duraciones sin discretizar)."""
    from scipy.linalg import expm
    N = n + 10 if N is None else N
    ops = control_ops(N, eta)
    psi = ground(N)
    for ch, dur in ladder_schedule(n, protocol, Om, eta):
        psi = expm(-1j * amp_scale * Om * dur * ops[ch]) @ psi
    P = diag_proj(N, [n])
    return float(np.real(np.vdot(psi, P * psi)))
