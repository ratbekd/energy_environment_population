"""Finite-difference check of the eigenvalues in Proposition 3 (growth and local stability).

Simulates the baseline (tau = 0.05) for 80 generations, then differentiates the
detrended one-period map in (k/h, L, q, R) numerically. Prints the eigenvalues
for kappa = 0 and for the benchmark kappa = 0.02, and the closed forms
a(1 - beta), sigma(q_bar), 1 - r + chi and 0.
Run from this folder: python3 check_jacobian.py
"""
import numpy as np
from model import P, replace, period

TAU = 0.05
for kappa in (0.0, 0.02):
    p = replace(P(), kappa=kappa)
    x = np.array([1.0, 1.0, 5.0, 0.98, 1.96])
    for _ in range(80):
        x, _ = period(p, x, TAU)
    h = x[1]

    def F(z):
        kh, L, q, R = z
        xn, _ = period(p, np.array([kh * h, h, L, q, R]), TAU)
        return np.array([xn[0] / xn[1], xn[2], xn[3], xn[4]])

    z0 = np.array([x[0] / h, x[2], x[3], x[4]])
    f0 = F(z0)
    J = np.zeros((4, 4))
    for j in range(4):
        d = 1e-6 * max(1.0, abs(z0[j]))
        e = np.zeros(4)
        e[j] = d
        if j == 2:      # q is at the cap: use a one-sided (downward) difference
            J[:, j] = (f0 - F(z0 - e)) / d
        else:
            J[:, j] = (F(z0 + e) - F(z0 - e)) / (2 * d)
    eig = np.sort(np.linalg.eigvals(J).real)
    closed = np.sort([p.a * (1 - p.beta), p.n_star * (p.pi0 + p.pi1), 1 - p.r_B + p.chi, 0.0])
    print(f"kappa={kappa}: numerical {np.round(eig, 3)}  closed form {np.round(closed, 3)}")
