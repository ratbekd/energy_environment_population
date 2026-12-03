"""
Levy paths, rebates, and levy-induced clean research (Energy Economics revision).

States x_t = (k, h, L, q, R_B, rho), where rho is emissions per unit of energy.

Policy instruments, chosen each generation:
  tE  ad valorem levy on energy purchases; firms pay phi_M (1 + tE) per unit
  sA  share of levy revenue spent on abatement; the rest, (1 - sA), is rebated
      lump sum to adults in equal shares
  tau optional output tax, spent on abatement (for comparison with the core model)

Induced clean research (optional): the research share of factor income responds to
the energy price that firms pay,
      vs_t = vbar * (1 + tE)^eta_v,
is financed out of factor income, and lowers emissions per unit of energy:
      rho_{t+1} = rho_t / (1 + xi * vs_t).
With vbar = 0, sA = 1 and tau = 0, the model is the levy model of
model.py; with tE = 0 as well it is the core model.
"""
import numpy as np
import pandas as pd
from dataclasses import dataclass
from scipy.optimize import brentq
from model import P, survival, energy_block


@dataclass
class Research:
    vbar: float = 0.0     # research share of factor income at the world price (no levy)
    eta_v: float = 1.0    # elasticity of research with respect to the price firms pay
    xi: float = 0.0       # effectiveness of clean research


NO_RESEARCH = Research()


def period_pol(p, x, tE=0.0, sA=1.0, tau=0.0, res=NO_RESEARCH):
    k, h, L, q, RB, rho = x
    g_ = p.gamma
    a = p.a
    B, mu, _, _, phiF = energy_block(p, tE)          # mu: fossil energy per unit of factor income
    vs = min(res.vbar * (1 + tE) ** res.eta_v, 0.5)  # research share
    keep = 1 - tau - vs                              # share of factor income kept
    reb_y = (1 - sA) * tE * phiF * mu             # rebate per unit of factor income
    Om = (q / p.q_bar) ** (p.psi / (1 - g_))
    bbar = p.chi * RB / L
    pi = survival(p, q, bbar)
    lamsum = 1 + p.lam1 + p.lam2

    n = p.n_star * 0.9
    for _ in range(500):
        ht = h * (1 - p.nu * n)
        y = B * Om * k ** a * ht ** (1 - a)
        w = (1 - a) * y / ht
        inc = keep * (h * w + a * y) + reb_y * y
        c = inc / lamsum
        n_new = p.lam1 * (1 - p.beta) * c / (keep * h * w * p.nu + pi * p.kappa)
        n_new = min(n_new, 0.999 / p.nu)
        if abs(n_new - n) < 1e-13:
            n = n_new
            break
        n = 0.3 * n + 0.7 * n_new
    ht = h * (1 - p.nu * n)
    y = B * Om * k ** a * ht ** (1 - a)
    w = (1 - a) * y / ht
    inc = keep * (h * w + a * y) + reb_y * y
    c = inc / lamsum
    s = p.lam2 * c
    e = p.beta * (keep * h * w * p.nu + pi * p.kappa) / (pi * (1 - p.beta))

    Y = y * L
    M = mu * Y
    G = sA * tE * phiF * M + tau * Y
    D = p.v1 * (rho * M) ** p.z1 + p.v2 * L ** p.z2 - p.v3 * G ** p.z3

    l = pi * n
    h1 = p.E_h * e ** p.beta * h ** (1 - p.beta)
    nxt = np.array([
        s / l,
        h1,
        L * l,
        min(p.q_bar, max(p.q_min, p.theta * q - D)),
        max(0.0, RB * (1 + p.r_B * (1 - RB / (p.RB_bar * q)) - p.chi)),
        rho / (1 + res.xi * vs),
    ])
    u = np.log(c) + p.lam1 * np.log(l * h1) + p.lam2 * np.log(s)
    out = dict(k=k, h=h, L=L, q=q, RB=RB, rho=rho, y=y, Y=Y, M=M, G=G, D=D,
               n=n, pi=pi, l=l, c=c, u=u, tE=tE, sA=sA, tau=tau, vs=vs,
               rev=tE * phiF * M, Gshare=G / Y)
    return nxt, out


def least_cost_levy(p, x, res=NO_RESEARCH, hi=5.0):
    """Smallest levy (all revenue spent on abatement) with D_t <= (theta - 1) q_t,
    so that q_{t+1} >= q_t. Zero if no levy is needed this generation."""
    q = x[3]
    target = (p.theta - 1) * q

    def gap(tE):
        return period_pol(p, x, tE, 1.0, 0.0, res)[1]["D"] - target

    if gap(0.0) <= 0:
        return 0.0
    if gap(hi) > 0:
        return hi
    tE = brentq(gap, 0.0, hi, xtol=1e-15, rtol=1e-14)
    # damage and abatement are large and nearly cancel at high output: step up
    # until the constraint holds exactly in floating point
    while gap(tE) > 0:
        tE *= 1 + 1e-12
    return tE


def simulate_pol(p, x0, T, rule, res=NO_RESEARCH):
    """rule(t, x) -> (tE, sA, tau)."""
    x = np.array(list(x0) + [1.0], dtype=float)
    rows = []
    for t in range(T):
        tE, sA, tau = rule(t, x)
        x, out = period_pol(p, x, tE, sA, tau, res)
        out["t"] = t
        rows.append(out)
    return pd.DataFrame(rows)


def welfare(df, disc, T=None):
    """Discounted sum of utility per adult."""
    u = df.u.values if T is None else df.u.values[:T]
    return float(np.sum(disc ** np.arange(len(u)) * u))


def ce_gain(df, ref, disc, T=None):
    """Permanent percentage change in every adult's consumption, in every generation,
    that gives the reference path the same discounted utility per adult as df."""
    n = len(df) if T is None else T
    return float(np.exp((welfare(df, disc, T) - welfare(ref, disc, T))
                        / np.sum(disc ** np.arange(n))) - 1)
