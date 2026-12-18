"""Comprueba el gradiente exacto contra diferencias finitas centradas."""
import numpy as np

from fockctrl.grape import Problem


def check(protocol, n, log_cost, qubit=None, seed=0, h=1e-6, nchk=12):
    pb = Problem(n=n, protocol=protocol, T=15.0, M=60, qubit=qubit,
                 lam_s=1e-3, lam_E=1e-3, lam_L=1e-1, log_cost=log_cost)
    rng = np.random.default_rng(seed)
    u = rng.normal(0, 1.5, pb.K * pb.M)
    _, g = pb.cost_grad(u)
    worst = 0.0
    for i in rng.choice(u.size, nchk, replace=False):
        e = np.zeros_like(u)
        e[i] = h
        fd = (pb.cost_grad(u + e)[0] - pb.cost_grad(u - e)[0]) / (2 * h)
        worst = max(worst, abs(g[i] - fd) / max(abs(fd), 1e-8))
    return worst


def test_gradient():
    for prot in ("P1", "P2", "P3"):
        for log_cost in (False, True):
            for qubit in (None, 0):
                assert check(prot, 3, log_cost, qubit) < 1e-5


if __name__ == "__main__":
    for prot in ("P1", "P2", "P3"):
        for log_cost in (False, True):
            for qubit in (None, 0):
                print(prot, "log" if log_cost else "lin", "qubit", qubit,
                      f"max rel err {check(prot, 3, log_cost, qubit):.1e}")
