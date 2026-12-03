"""
Streamlined OLG model: environment, renewable resource, survival, fertility,
human-capital-driven growth.  States x_t = (k, h, L, q, R_B).

Changes relative to revision 3:
  * linear education cost (eta = 0)  -> no BGP knife-edge
  * no separate productivity law (A constant)
  * constant child-value weight lambda1
  * Cobb-Douglas with fossil-energy input imported at constant world price phi_M
      => R_M / Y_net = gamma / (phi_M (1-gamma)) is constant
  * optional ad valorem levy tE on energy purchases, revenue spent on abatement

Energy Economics revision: energy share gamma = 0.06. phi_M is set so that
energy use per unit of net output (rhoM = 2.727) is unchanged; nu keeps n*
(and so L* = 10) unchanged; E_h keeps g = 1.35.  See calibrate_gamma().
  * full depreciation over a 30-year generation (delta_k = 1)
"""
import numpy as np
from dataclasses import dataclass, replace


@dataclass
class P:
    # technology
    alpha: float = 0.33      # capital share in gross output
    gamma: float = 0.06      # energy cost share in gross output
    phi_M: float = 0.023404255319148935  # world energy price; sets rhoM = 2.727
    psi: float = 0.10        # environmental productivity elasticity
    # preferences
    lam1: float = 0.85
    lam2: float = 0.50
    # children and human capital
    beta: float = 0.50
    nu: float = 0.19371764892772045  # time cost per child (set to target L* = 10)
    kappa: float = 0.02      # goods cost per surviving child
    E_h: float = 5.411524851264489   # human-capital scale (set to target g = 1.35)
    # survival
    pi0: float = 0.50
    pi1: float = 0.22
    pi3: float = 0.18
    b_ref: float = 0.50
    pi_min: float = 0.05
    pi_max: float = 0.95
    # environment and resource
    theta: float = 1.10
    q_bar: float = 1.0
    q_min: float = 0.05
    v1: float = 0.012
    v2: float = 0.002
    v3: float = 0.10
    z1: float = 0.60
    z2: float = 0.50
    z3: float = 0.85
    chi: float = 0.60
    r_B: float = 2.40
    RB_bar: float = 2.667
    # policy
    tau: float = 0.05        # output tax, spent on abatement
    tE: float = 0.0          # ad valorem levy on fossil energy purchases, spent on abatement
    # fuel mix: energy E = CES(fossil F, clean C) with elasticity sigE. thF0 is the fossil
    # share of energy spending without a levy; units are chosen so that the energy price
    # index without a levy is phi_M (so B and fossil intensity rhoM are as in the
    # one-fuel model): fossil price thF0*phi_M, clean price (1-thF0)*phi_M, CES weight thF0.
    # thF0 = 1 is the one-fuel model.
    thF0: float = 0.99       # fossil share of energy (Bangladesh 2024: 98.9% of primary energy; Energy Institute via OWID; Section 6.4)
    pF_mult: float = 1.0     # world fossil price relative to the benchmark (sensitivity only)
    sigE: float = 2.0        # fossil-clean elasticity of substitution (Papageorgiou et al. 2017)

    # derived constants
    @property
    def a(self):                      # capital elasticity of net output
        return self.alpha / (1 - self.gamma)

    @property
    def rhoM(self):                   # fossil energy per unit of net output (no levy)
        return energy_block(self, 0.0)[1]

    @property
    def B(self):                      # net-output scale: Y_net = B Omega~ K^a H^(1-a)
        return energy_block(self, 0.0)[0]

    @property
    def Phi(self):
        return self.lam1 * (1 - self.beta) / (1 + self.lam1 + self.lam2)

    @property
    def n_star(self):                 # asymptotic fertility (kappa negligible)
        return self.Phi / (self.nu * (1 - self.a + self.Phi * self.a))


CLIP_HITS = [0]


def survival(p, q, bbar):
    """Bounded survival probability; count applications of either bound."""
    pi = p.pi0 + p.pi1 * q + p.pi3 * bbar / p.b_ref
    if pi < p.pi_min or pi > p.pi_max:
        CLIP_HITS[0] += 1
    return float(np.clip(pi, p.pi_min, p.pi_max))


def energy_block(p, tE=0.0, pF_mult=None):
    """Energy prices and quantities per unit of net output under a fossil levy tE.
    pF_mult scales the world fossil price (scarcity rents in ext.py).
    Returns B (net-output scale), muF (fossil use per unit of net output),
    PE (energy price index), thF (fossil share of energy spending), phiF (world fossil price)."""
    g_ = p.gamma
    pF_mult = p.pF_mult if pF_mult is None else pF_mult
    phiF = p.thF0 * p.phi_M * pF_mult
    pF = phiF * (1 + tE)
    if p.thF0 >= 1.0:
        PE, thF = pF, 1.0
    else:
        s_ = p.sigE
        w = p.thF0
        pC = (1 - p.thF0) * p.phi_M
        a1 = w ** s_ * pF ** (1 - s_)
        a2 = (1 - w) ** s_ * pC ** (1 - s_)
        PE = (a1 + a2) ** (1 / (1 - s_))
        thF = a1 / (a1 + a2)
    B = (1 - g_) * (g_ / PE) ** (g_ / (1 - g_))
    muF = thF * g_ / (pF * (1 - g_))
    return B, muF, PE, thF, phiF


def period(p, x, tau=None, tE=None):
    """One period of the equilibrium map. Returns next state and period outcomes.
    With an energy levy tE, firms pay phi_M (1 + tE) per unit of energy; Y is factor
    income (1 - gamma) Y^g and levy revenue tE phi_M M is spent on abatement."""
    k, h, L, q, RB = x
    tau = p.tau if tau is None else tau
    tE = p.tE if tE is None else tE
    a = p.a
    g_ = p.gamma
    B, rhoM, _, _, phiF = energy_block(p, tE)
    Om = (q / p.q_bar) ** (p.psi / (1 - p.gamma))
    bbar = p.chi * RB / L
    pi = survival(p, q, bbar)
    lamsum = 1 + p.lam1 + p.lam2

    # within-period fixed point in fertility
    n = p.n_star * 0.9
    for _ in range(500):
        ht = h * (1 - p.nu * n)
        y = B * Om * k ** a * ht ** (1 - a)            # net output per adult
        w = (1 - a) * y / ht                            # wage per effective unit
        ik = a * y
        inc = h * w + ik                                # full income per adult
        c = (1 - tau) * inc / lamsum
        n_new = p.lam1 * (1 - p.beta) * c / ((1 - tau) * h * w * p.nu + pi * p.kappa)
        n_new = min(n_new, 0.999 / p.nu)
        if abs(n_new - n) < 1e-12:
            n = n_new
            break
        n = 0.3 * n + 0.7 * n_new
    ht = h * (1 - p.nu * n)
    y = B * Om * k ** a * ht ** (1 - a)
    w = (1 - a) * y / ht
    inc = h * w + a * y
    c = (1 - tau) * inc / lamsum
    s = p.lam2 * c
    A_ = (1 - tau) * h * w * p.nu
    e = p.beta * (A_ + pi * p.kappa) / (pi * (1 - p.beta))

    Y = y * L                                           # aggregate net output
    RM = rhoM * Y                                       # energy use
    G = tau * Y + tE * phiF * RM                        # abatement spending
    D = p.v1 * RM ** p.z1 + p.v2 * L ** p.z2 - p.v3 * G ** p.z3

    l = pi * n
    k1 = s / l
    h1 = p.E_h * e ** p.beta * h ** (1 - p.beta)
    L1 = L * l
    q1 = min(p.q_bar, max(p.q_min, p.theta * q - D))
    KB = p.RB_bar * q
    RB1 = max(0.0, RB * (1 + p.r_B * (1 - RB / KB) - p.chi))

    u = (np.log(max(c, 1e-12)) + p.lam1 * np.log(max(l * h1, 1e-12))
         + p.lam2 * np.log(max(s, 1e-12)))
    out = dict(k=k, h=h, L=L, q=q, RB=RB, y=y, Y=Y, K=k * L, n=n, pi=pi, l=l,
               bbar=bbar, e=e, c=c, s=s, D=D, G=G, RM=RM, w=w, u=u, tau=tau,
               ht=ht, khat=k / ht)
    return np.array([k1, h1, L1, q1, RB1]), out


def simulate(p, x0, T, tau_path=None, tE_path=None):
    x = np.array(x0, dtype=float)
    rows = []
    for t in range(T):
        tau = None if tau_path is None else tau_path(t)
        tE = None if tE_path is None else tE_path(t)
        x, out = period(p, x, tau, tE)
        out['t'] = t
        rows.append(out)
    import pandas as pd
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# closed-form long-run objects
def bbar_star(p, q):
    return p.b_ref * (1 / p.n_star - p.pi0 - p.pi1 * q) / p.pi3


def RB_star(p, q):
    return p.RB_bar * q * (1 - p.chi / p.r_B)


def L_star(p, q):
    return p.chi * RB_star(p, q) / bbar_star(p, q)


def elasticity_L_star(p, q):
    resource = 1.0
    direct = p.pi1 * q / (1 / p.n_star - p.pi0 - p.pi1 * q)
    return resource, direct


def growth_star(p, tau=None, q=None):
    """Closed-form BGP gross growth factor of h (= y) as kappa -> 0."""
    tau = p.tau if tau is None else tau
    q = p.q_bar if q is None else q
    a, n = p.a, p.n_star
    pi = 1 / n
    Om = (q / p.q_bar) ** (p.psi / (1 - p.gamma))
    lamsum = 1 + p.lam1 + p.lam2
    stilde = p.lam2 * (1 - tau) * ((1 - a) / (1 - p.nu * n) + a) / lamsum
    X = p.beta * (1 - tau) * p.nu * (1 - a) * p.B * Om / (pi * (1 - p.beta))
    expo = 1 + a * p.beta / (1 - a)
    g = (p.E_h * X ** p.beta * (stilde * p.B * Om) ** (a * p.beta / (1 - a))) ** (1 / expo)
    khat = (stilde * p.B * Om / g) ** (1 / (1 - a))
    return g, khat


def Lbar_bound(p, L0):
    n = p.n_star
    lim = n * p.pi3 * p.chi * p.RB_bar * p.q_bar / (p.b_ref * (1 - n * (p.pi0 + p.pi1 * p.q_bar)))
    return max(L0, lim)


def Dmax_coeff(p, tau):
    """max_Y [v1 (rhoM Y)^z1 - v3 (tau Y)^z3] and the maximiser."""
    z1, z3 = p.z1, p.z3
    c1 = p.v1 * p.rhoM ** z1
    c3 = p.v3 * tau ** z3
    Yp = (c1 * z1 / (c3 * z3)) ** (1 / (z3 - z1))
    return c1 * Yp ** z1 - c3 * Yp ** z3, Yp


def tau_safe(p, q0, Lbar):
    z1, z3 = p.z1, p.z3
    Delta = (p.theta - 1) * q0 - p.v2 * Lbar ** p.z2
    if Delta <= 0:
        return np.inf
    c1 = p.v1 * p.rhoM ** z1
    C = (1 - z1 / z3) * c1 * (c1 * z1 / (p.v3 * z3)) ** (z1 / (z3 - z1))
    return (C / Delta) ** ((z3 - z1) / (z1 * z3))


def tau_needed(p, Y, L, q):
    """Smallest tau making q non-declining at state (Y, L, q)."""
    num = p.v1 * (p.rhoM * Y) ** p.z1 + p.v2 * L ** p.z2 - (p.theta - 1) * q
    if num <= 0:
        return 0.0
    return (num / (p.v3 * Y ** p.z3)) ** (1 / p.z3)


def tE_safe(p, q0, Lbar):
    """Proposition (levy on fossil energy): safe levy = tau_safe * (1 - gamma) / (gamma * thF0),
    the safe output tax divided by the fossil share of net output."""
    thF = energy_block(p, 0.0)[3]
    return tau_safe(p, q0, Lbar) * (1 - p.gamma) / (p.gamma * thF)


def calibrate_gamma(p, gamma, g_target=1.35):
    """Change the energy share holding rhoM, n* and g fixed (re-solve phi_M, nu, E_h)."""
    from scipy.optimize import brentq
    from dataclasses import replace as rep
    rho0, n0 = p.rhoM, p.n_star
    pp = rep(p, gamma=gamma, phi_M=gamma / (rho0 * (1 - gamma)))
    a = pp.a
    pp = rep(pp, nu=pp.Phi / (n0 * (1 - a + pp.Phi * a)))
    Eh = brentq(lambda E: growth_star(rep(pp, E_h=E))[0] - g_target, 0.5, 80)
    return rep(pp, E_h=Eh)
