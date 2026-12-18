"""Coste y gradiente exacto (GRAPE) para controles constantes a trozos.

Controles: Omega_k^j = Omega_max * w(t_j) * sigmoid(u_k^j), j = 1..M.

Coste lineal:
    C = (1 - F) + lam_s R_suave + lam_E R_energia + lam_L R_fuga
con F = <psi(T)| Pi |psi(T)>.  Por defecto se minimiza log(C), que tiene los
mismos mínimos y está mejor condicionado cuando C -> 0.

El gradiente es exacto: U_j = V diag(f) V^dag con f = exp(-i dt e) y la
derivada de Fréchet de la exponencial se evalúa en la base propia,
    dU_j/dOmega_k = V [ (V^dag H_k V) o L ] V^dag,
    L_ab = (f_a - f_b) / (e_a - e_b)   (a != b),   L_aa = -i dt f_a.
"""
from dataclasses import dataclass, field

import numpy as np
import scipy.linalg

from . import model


def ramp(M, T, tau):
    t = (np.arange(M) + 0.5) * T / M
    w = np.ones(M)
    if tau > 0:
        up, down = t < tau, t > T - tau
        w[up] = np.sin(np.pi * t[up] / (2 * tau)) ** 2
        w[down] = np.sin(np.pi * (T - t[down]) / (2 * tau)) ** 2
    return w


def sigmoid(u):
    return 0.5 * (1 + np.tanh(0.5 * u))


@dataclass
class Problem:
    n: int
    protocol: str
    T: float
    M: int
    N: int = None
    qubit: int = None                 # None: P_n sin fijar el qubit
    Om_max: float = model.OMEGA_MAX
    eta: float = model.ETA
    tau: float = 0.2                  # rampa de encendido/apagado (us)
    lam_s: float = 1e-5
    lam_E: float = 0.0
    lam_L: float = 1e-3
    log_cost: bool = True
    amp_scale: float = 1.0            # error relativo de amplitud (robustez)
    nfev: int = field(default=0, init=False)

    def __post_init__(self):
        if self.N is None:
            self.N = self.n + 10
        ops = model.control_ops(self.N, self.eta)
        self.chans = model.PROTOCOLS[self.protocol]
        H = np.array([ops[c] for c in self.chans])                # (K, d, d)
        assert np.abs(H.imag).max() == 0                          # reales y simétricos
        self.H = np.ascontiguousarray(H.real)
        self.K = len(self.chans)
        self.d = 2 * (self.N + 1)
        self.dt = self.T / self.M
        self.w = ramp(self.M, self.T, self.tau)
        q = (0, 1) if self.qubit is None else (self.qubit,)
        self.P = model.diag_proj(self.N, [self.n], q)
        self.Ptop = model.diag_proj(self.N, range(self.N - 2, self.N + 1))
        self.psi0 = model.ground(self.N)

    # ------------------------------------------------------------------
    def omegas(self, u):
        return self.Om_max * self.w * sigmoid(u.reshape(self.K, self.M))

    def _propagators(self, Om):
        Hj = np.einsum("kj,kab->jab", Om * self.amp_scale, self.H)
        try:
            e, V = np.linalg.eigh(Hj)                             # (M,d), (M,d,d)
        except np.linalg.LinAlgError:                             # fallo raro de LAPACK (syevd)
            e = np.empty(Hj.shape[:2])
            V = np.empty_like(Hj)
            for j in range(self.M):
                try:
                    e[j], V[j] = np.linalg.eigh(Hj[j])
                except np.linalg.LinAlgError:
                    e[j], V[j] = scipy.linalg.eigh(Hj[j], driver="evr")
        f = np.exp(-1j * self.dt * e)
        return e, V, f

    def evolve(self, u, store=False):
        Om = self.omegas(u)
        e, V, f = self._propagators(Om)
        Vh = np.swapaxes(V, 1, 2)                                 # V real ortogonal
        psi = np.empty((self.M + 1, self.d), dtype=complex)
        psi[0] = self.psi0
        for j in range(self.M):
            psi[j + 1] = V[j] @ (f[j] * (Vh[j] @ psi[j]))
        if store:
            return Om, e, V, Vh, f, psi
        return psi

    def fidelity(self, u):
        psiT = self.evolve(u)[-1]
        return float(np.real(np.vdot(psiT, self.P * psiT)))

    # ------------------------------------------------------------------
    def cost_grad(self, u):
        self.nfev += 1
        if not np.all(np.isfinite(u)):                # paso fallido de la búsqueda lineal
            return 1e10, np.zeros_like(u)
        K, M, d = self.K, self.M, self.d
        Om, e, V, Vh, f, psi = self.evolve(u, store=True)
        psiT = psi[-1]
        F = float(np.real(np.vdot(psiT, self.P * psiT)))
        leak = np.real(np.einsum("ja,a,ja->j", psi[1:].conj(), self.Ptop, psi[1:]))
        RL = float(leak.mean())
        cL = self.lam_L / M

        # Adjunto hacia atrás: xi[j] vive en el instante tras el intervalo j
        xi = np.empty((M, d), dtype=complex)
        x = -self.P * psiT + cL * self.Ptop * psiT
        for j in range(M - 1, -1, -1):
            xi[j] = x
            if j > 0:
                x = V[j] @ (np.conj(f[j]) * (Vh[j] @ x)) + cL * self.Ptop * psi[j]

        # Derivada exacta en la base propia de cada intervalo
        X = np.einsum("jab,jb->ja", Vh, xi)                       # V^dag xi_j
        Y = np.einsum("jab,jb->ja", Vh, psi[:-1])                 # V^dag psi_{j-1}
        de = e[:, :, None] - e[:, None, :]
        df = f[:, :, None] - f[:, None, :]
        deg = np.abs(de) < 1e-9
        L = np.where(deg, -1j * self.dt * f[:, :, None] * np.ones((1, 1, d)),
                     df / np.where(deg, 1.0, de))
        Z = np.conj(X)[:, :, None] * L * Y[:, None, :]            # (M,d,d)
        Wm = V @ np.swapaxes(Z, 1, 2) @ Vh                        # V Z^T V^dag
        g = 2 * np.real(np.einsum("kcd,jdc->kj", self.H, Wm)) * self.amp_scale

        # Regularizadores
        xr = Om / self.Om_max
        dx = np.diff(xr, axis=1)
        RS = float(np.sum(dx ** 2) / (K * M))
        RE = float(np.sum(xr ** 2) / (K * M))
        gS = np.zeros_like(xr)
        gS[:, 1:] += 2 * dx
        gS[:, :-1] -= 2 * dx
        g += (self.lam_s * gS + self.lam_E * 2 * xr) / (K * M * self.Om_max)

        C = (1 - F) + self.lam_s * RS + self.lam_E * RE + self.lam_L * RL
        s = sigmoid(u.reshape(K, M))
        gu = g * self.Om_max * self.w * s * (1 - s)
        self.last = dict(F=F, RS=RS, RE=RE, RL=RL, C=C)
        if self.log_cost:
            Cs = max(C, 1e-14)                        # 1 - F puede salir < 0 por redondeo
            return np.log(Cs), (gu / Cs).ravel()
        return C, gu.ravel()

    # ------------------------------------------------------------------
    def u_from_schedule(self, schedule, on=7.0, off=-7.0):
        """Controles u que reproducen una secuencia (canal, duración)."""
        u = np.full((self.K, self.M), off)
        t_mid = (np.arange(self.M) + 0.5) * self.dt
        t0 = self.tau / 2
        for ch, dur in schedule:
            if ch in self.chans:
                k = self.chans.index(ch)
                u[k, (t_mid >= t0) & (t_mid < t0 + dur)] = on
            t0 += dur
        return u.ravel()

    def resample(self, u_other, K_other_chans, M_other, mode="stretch"):
        """Adapta los controles de otro problema (otro T o M) a este.

        stretch: reescala el eje temporal.  pad: conserva el tiempo absoluto
        y rellena con canales apagados.
        """
        u_other = np.asarray(u_other).reshape(len(K_other_chans), M_other)
        out = np.full((self.K, self.M), -7.0)
        for k, ch in enumerate(self.chans):
            if ch not in K_other_chans:
                continue
            src = u_other[K_other_chans.index(ch)]
            if mode == "stretch":
                xs = (np.arange(M_other) + 0.5) / M_other
                xd = (np.arange(self.M) + 0.5) / self.M
                out[k] = np.interp(xd, xs, src)
            else:
                m = min(M_other, self.M)
                out[k, :m] = src[:m] if self.M <= M_other else src[:m]
        return out.ravel()
