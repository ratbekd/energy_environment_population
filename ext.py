"""
Extensions of the five-state model.

(a) Resource-price channel: fossil energy is bought on a world market at a Hotelling
    price p_t = min{phi + lam0 * Rbar^t, p_B}: extraction cost plus a scarcity
    rent rising at the gross world interest factor Rbar, capped by a backstop.
    Rents accrue to foreign owners, so domestic net output is (1-gamma) Y^g.
(b) Directed clean innovation: damage depends on emissions eps_t * M_t. Clean
    knowledge lowers eps:  eps_{t+1} = eps_t / (1 + xi * x_t),  with R&D share
    x_t = xbar * (p_t/phi)^eta_x induced by the energy price and financed out
    of output (it scales disposable income by (1 - tau - x_t)/(1 - tau)).

With lam0 = 0 and xbar = 0 the model is the core model in model.py.
"""
import numpy as np
import pandas as pd
from dataclasses import dataclass, replace
from model import P, survival, energy_block


@dataclass
class X:
    Rbar: float = 1.02 ** 30     # gross world interest factor per generation
    p_B_rel: float = 3.0         # backstop price relative to the extraction cost phi
    T_ex: float = np.inf         # generation at which the price reaches the backstop
    xbar: float = 0.0            # baseline R&D share of output
    xi: float = 0.0              # effectiveness of clean R&D
    eta_x: float = 1.0           # elasticity of R&D with respect to the energy price

    def lam0(self, phi):
        if not np.isfinite(self.T_ex):
            return 0.0
        return (self.p_B_rel * phi - phi) / self.Rbar ** self.T_ex

    def price(self, t, phi):
        return min(phi + self.lam0(phi) * self.Rbar ** t, self.p_B_rel * phi)


def period_ext(p, e, x, t, tau):
    k, h, L, q, RB, eps = x
    # the scarcity rent applies to the world fossil price; with clean energy (thF0 < 1)
    # firms substitute towards it as the fossil price rises
    pt = e.price(t, p.phi_M)
    g = p.gamma
    B_t, mu_t, _, _, _ = energy_block(p, 0.0, pF_mult=pt / p.phi_M)
    xt = min(e.xbar * (pt / p.phi_M) ** e.eta_x, 0.5)
    a = p.a
    Om = (q / p.q_bar) ** (p.psi / (1 - g))
    bbar = p.chi * RB / L
    pi = survival(p, q, bbar)
    lamsum = 1 + p.lam1 + p.lam2
    keep = 1 - tau - xt

    n = p.n_star * 0.9
    for _ in range(500):
        ht = h * (1 - p.nu * n)
        y = B_t * Om * k ** a * ht ** (1 - a)
        w = (1 - a) * y / ht
        c = keep * (h * w + a * y) / lamsum
        n_new = p.lam1 * (1 - p.beta) * c / (keep * h * w * p.nu + pi * p.kappa)
        n_new = min(n_new, 0.999 / p.nu)
        if abs(n_new - n) < 1e-12:
            n = n_new
            break
        n = 0.3 * n + 0.7 * n_new
    ht = h * (1 - p.nu * n)
    y = B_t * Om * k ** a * ht ** (1 - a)
    w = (1 - a) * y / ht
    c = keep * (h * w + a * y) / lamsum
    s = p.lam2 * c
    ed = p.beta * (keep * h * w * p.nu + pi * p.kappa) / (pi * (1 - p.beta))

    Y = y * L
    M = mu_t * Y
    G = tau * Y
    D = p.v1 * (eps * M) ** p.z1 + p.v2 * L ** p.z2 - p.v3 * G ** p.z3

    l = pi * n
    nxt = np.array([
        s / l,
        p.E_h * ed ** p.beta * h ** (1 - p.beta),
        L * l,
        min(p.q_bar, max(p.q_min, p.theta * q - D)),
        max(0.0, RB * (1 + p.r_B * (1 - RB / (p.RB_bar * q)) - p.chi)),
        eps / (1 + e.xi * xt),
    ])
    out = dict(t=t, k=k, h=h, L=L, q=q, RB=RB, eps=eps, p=pt, x=xt, mu=mu_t,
               kappa_int=eps * mu_t, y=y, Y=Y, n=n, pi=pi, l=l, bbar=bbar, D=D)
    return nxt, out


def simulate_ext(p, e, x0, T, tau_path):
    x = np.array(list(x0) + [1.0], dtype=float)
    rows = []
    for t in range(T):
        x, out = period_ext(p, e, x, t, tau_path(t))
        rows.append(out)
    return pd.DataFrame(rows)


def tau_safe_intensity(tau_s0, kappa_t, kappa_0):
    """Proposition: the safe-passage tax scales one for one with emission intensity."""
    return tau_s0 * kappa_t / kappa_0
