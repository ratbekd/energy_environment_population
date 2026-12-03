"""
Extension 1: disciplining the mechanism with published estimates.

Part A  Minimum-distance mapping (exactly identified) from three published
        moments to (pi1, pi2, zeta3), with explicit measurement assumptions.
Part B  Monte Carlo: simulate a panel of regions from the model and check that
        the survival and damage links are recovered by simple estimators that
        use the model's timing (lagged quality as an instrument).
"""
import json
import numpy as np
from dataclasses import replace
from scipy.optimize import least_squares
import model as M
from model import P

p = P()
x0 = [1.0, 1.0, 5.0, 0.98, 1.96]
OUT = {}

# ------------------------------------------------------------------ Part A
# m1: Heft-Neal et al. (2018): +10 ug/m3 PM2.5 -> +9.2% infant mortality, 95% CI 4-14%
beta_pm, se_pm = 0.092, (0.14 - 0.04) / 3.92
# m2: share of under-five deaths attributable to undernutrition (Black et al. 2013,
#     as reported by Golden et al. 2016): 45%
AF = 0.45
# m3: engineering scale economies in abatement reported by Andreoni and Levinson
#     (2001), EPA (1978): cost of 90% removal per kWh falls with boiler size 25->1000 MW
eps_c = {"SO2": np.log(8 / 32) / np.log(1000 / 25),
         "PM": np.log(1.1 / 4.6) / np.log(1000 / 25)}

pistar = 1 / p.n_star
mstar = 1 - pistar
bstar = M.bbar_star(p, 1.0)
pi2_bench = p.pi3 / p.b_ref


def map_pi1(beta, s_I=0.5, PMmax=100.0):
    """q = 1 - PM/PMmax; pollution acts on infant deaths, a share s_I of deaths before adulthood."""
    return beta * s_I * mstar * PMmax / 10.0


def map_pi2(AF_):
    """AF = deaths averted by the resource / deaths without it = pi2 b* / (1 - pi0 - pi1)."""
    pi2b = AF_ * mstar / (1 - AF_)
    return pi2b / bstar, pi2b


def map_zeta3(ec, z1=p.z1):
    return z1 / (1 + ec)


A = dict(beta_pm=beta_pm, se_pm=se_pm, AF=AF, eps_c=eps_c, mstar=mstar, bstar=bstar,
         AF_bench=pi2_bench * bstar / (1 - p.pi0 - p.pi1))
A["pi1_hat"] = map_pi1(beta_pm)
A["pi1_se"] = map_pi1(se_pm)
A["pi1_grid"] = {f"sI={s},PMmax={pm}": map_pi1(beta_pm, s, pm)
                 for s in (0.5, 1.0) for pm in (50, 100, 200)}
A["pi2_grid"] = {str(af): map_pi2(af)[0] for af in (A["AF_bench"], 0.30, 0.45)}
A["zeta3_hat"] = {k: map_zeta3(v) for k, v in eps_c.items()}
A["ratio"] = {k: 1 / (1 + v) for k, v in eps_c.items()}


def literature_params(pi1, AF_, z3):
    """Re-parameterise survival so that b* and hence L* = 10 are unchanged."""
    pi2, pi2b = map_pi2(AF_)
    pi0 = pistar - pi1 - pi2b
    return replace(p, pi0=pi0, pi1=pi1, pi3=pi2 * p.b_ref, z3=z3)


def implications(pp, label):
    Lb = M.Lbar_bound(pp, x0[2])
    ts = M.tau_safe(pp, x0[3], Lb)
    bound_hits_before = M.CLIP_HITS[0]
    weak = M.simulate(pp, x0, 150, lambda t: 0.015)
    weak_survival_bound_hits = M.CLIP_HITS[0] - bound_hits_before
    coll = bool((weak.RB == 0).any())
    nr = None
    if coll:
        for Td in range(60):
            df = M.simulate(pp, x0, 150, lambda t, Td=Td: 0.015 if t < Td else 0.95)
            if (df.RB == 0).any():
                nr = Td
                break
    sig = pp.n_star * (pp.pi0 + pp.pi1)
    return dict(label=label, pi0=pp.pi0, pi1=pp.pi1, pi2=pp.pi3 / pp.b_ref, z3=pp.z3,
                sigma=sig, halflife=np.log(.5) / np.log(sig), elast_dir=M.elasticity_L_star(pp, 1)[1],
                Lstar=M.L_star(pp, 1), tau_safe=ts, weak_collapse=coll, no_return=nr,
                weak_survival_bound_hits=weak_survival_bound_hits,
                Ypeak=(int(weak.Y.idxmax()) if weak.Y.idxmax() < len(weak) - 1 else 'none') if coll else None)


rows = [implications(p, "Benchmark")]
z3_lit = A["zeta3_hat"]["SO2"]
rows.append(implications(literature_params(A["pi1_hat"], A["AF_bench"], p.z3), "Literature $\\pi_1$"))
rows.append(implications(literature_params(A["pi1_hat"], 0.30, p.z3), "Literature $\\pi_1$, $AF=0.30$"))
rows.append(implications(literature_params(A["pi1_hat"], 0.45, p.z3), "Literature $\\pi_1$, $AF=0.45$"))
rows.append(implications(replace(p, z3=z3_lit), "Literature $\\zeta_3$"))
rows.append(implications(literature_params(A["pi1_hat"], 0.30, z3_lit), "All literature values, $AF=0.30$"))
A["implications"] = rows
OUT["A"] = A

# ------------------------------------------------------------------ Part B
def simulate_region(rng, T):
    tau = rng.uniform(0.005, 0.06)
    q0 = rng.uniform(0.6, 1.0)
    L0 = rng.uniform(3, 8)
    R0 = M.RB_star(p, q0) * rng.uniform(0.8, 1.2)
    h0 = np.exp(rng.uniform(0, 3))
    x = np.array([h0 * 0.2, h0, L0, q0, R0])
    rec = []
    for t in range(T):
        u = rng.normal(0, 0.3)
        pp = replace(p, v1=p.v1 * np.exp(u))
        x1, o = M.period(pp, x, tau)
        rec.append((o["q"], o["bbar"], o["pi"], o["RM"], o["G"], o["L"], x1[3]))
        x = x1
        if o["RB"] <= 0 or o["L"] < 1e-3:
            break
    return np.array(rec)


def one_rep(seed, J=500, T=10, sd_q=0.03, sd_pi=0.01):
    rng = np.random.default_rng(seed)
    S, Dm = [], []
    for j in range(J):
        r = simulate_region(rng, T)
        if len(r) < 3:
            continue
        q, b, pi, Mm, G, L, qn = r.T
        qo = q + rng.normal(0, sd_q, len(q))                  # measured quality
        qno = np.append(qo[1:], qn[-1] + rng.normal(0, sd_q))
        pio = pi + rng.normal(0, sd_pi, len(pi))
        for t in range(1, len(q)):
            S.append((pio[t], qo[t], b[t], qo[t - 1]))
            interior = (q_min_ok(q[t]) and q_min_ok(qn[t]))
            if interior:
                Dm.append((qno[t], qo[t], qo[t - 1], Mm[t], G[t], L[t]))
    S, Dm = np.array(S), np.array(Dm)
    # survival: OLS and IV (instrument q_t with q_{t-1})
    y, qq, bb, ql = S.T
    X = np.column_stack([np.ones_like(y), qq, bb])
    ols = np.linalg.lstsq(X, y, rcond=None)[0]
    Z = np.column_stack([np.ones_like(y), ql, bb])
    Xh = Z @ np.linalg.lstsq(Z, X, rcond=None)[0]
    iv = np.linalg.lstsq(Xh, y, rcond=None)[0]
    # damage: nonlinear GMM on q_{t+1} = theta q_t - v1 M^z1 - v2 L^z2 + v3 G^z3
    qn_, qt_, ql_, Mm_, G_, L_ = Dm.T
    cols = [np.ones_like(qt_), ql_] + [Mm_ ** e for e in (0.25, 0.5, 0.75)] \
        + [G_ ** e for e in (0.5, 0.75, 1.0)] + [L_ ** 0.5]
    Zd = np.column_stack(cols)
    Zd = Zd / np.abs(Zd).mean(axis=0)
    lo, hi = [0.8, -12, 0.05, -12, 0.05], [1.4, 2, 1.5, 2, 1.5]

    def resid(th):
        theta, lv1, z1, lv3, z3 = th
        return qn_ - theta * qt_ + np.exp(lv1) * Mm_ ** z1 + p.v2 * L_ ** p.z2 - np.exp(lv3) * G_ ** z3

    def fit(Wchol, starts):
        best = None
        for th0 in starts:
            sol = least_squares(lambda th: Wchol.T @ (Zd.T @ resid(th) / len(qn_)), np.array(th0),
                                bounds=(lo, hi), x_scale=[0.1, 1, 0.1, 1, 0.1],
                                xtol=1e-12, ftol=1e-14, gtol=1e-14)
            if best is None or sol.cost < best.cost:
                best = sol
        return best

    W1 = np.linalg.cholesky(np.linalg.inv(Zd.T @ Zd / len(qn_)))
    s1 = fit(W1, ([1.0, np.log(0.01), 0.5, np.log(0.05), 0.7],
                  [1.2, np.log(0.003), 0.8, np.log(0.2), 1.0],
                  [1.05, np.log(0.03), 0.4, np.log(0.02), 0.6]))
    u = resid(s1.x)
    Sm = (Zd * u[:, None]).T @ (Zd * u[:, None]) / len(qn_)
    sol = fit(np.linalg.cholesky(np.linalg.inv(Sm)), (s1.x,))
    est = replace(p, theta=sol.x[0], v1=np.exp(sol.x[1]), z1=sol.x[2], v3=np.exp(sol.x[3]), z3=sol.x[4])
    ts = M.tau_safe(est, x0[3], M.Lbar_bound(est, x0[2])) if sol.x[4] > sol.x[2] else np.inf
    return dict(ols_pi1=ols[1], ols_pi2=ols[2], iv_pi1=iv[1], iv_pi2=iv[2],
                theta=sol.x[0], z1=sol.x[2], z3=sol.x[4], z3_gt_z1=float(sol.x[4] > sol.x[2]),
                tau_safe=ts, nS=len(y), nD=len(qn_))


def q_min_ok(v):
    return p.q_min + 1e-9 < v < p.q_bar - 1e-9


import os
NR = int(os.environ.get("NREP", 100))
B = {}
if NR == 0:
    B = json.load(open("results_est.json"))["B"]
for sdq in ((0.03, 0.10) if NR > 0 else ()):
    reps = [one_rep(s, sd_q=sdq) for s in range(NR)]
    B[f"sdq={sdq}"] = {k: dict(mean=float(np.mean([r[k] for r in reps])),
                              median=float(np.median([r[k] for r in reps])),
                              sd=float(np.std([r[k] for r in reps]))) for k in reps[0]}
truth = dict(pi1=p.pi1, pi2=p.pi3 / p.b_ref, theta=p.theta, z1=p.z1, z3=p.z3)
B["truth"] = truth
B["true_tau_safe"] = M.tau_safe(p, x0[3], M.Lbar_bound(p, x0[2]))
OUT["B"] = B
json.dump(OUT, open("results_est.json", "w"), indent=1, default=float)
print(json.dumps(OUT, indent=1, default=float))
