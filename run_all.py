"""Produce every number and figure reported in the revised paper."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import model as M
from model import P, replace, simulate, period

p = P()
x0 = [1.0, 1.0, 5.0, 0.98, 1.96]
WEAK, BASE, T = 0.015, 0.05, 40
R = {}

# ---------------------------------------------------------------- closed forms
Lbar = M.Lbar_bound(p, x0[2])
g, khat = M.growth_star(p)
res_el, dir_el = M.elasticity_L_star(p, 1.0)
R["closed"] = dict(
    a=p.a, rhoM=p.rhoM, Phi=p.Phi, n_star=p.n_star, pi_star=1 / p.n_star,
    bbar_star=M.bbar_star(p, 1), RB_star=M.RB_star(p, 1), L_star=M.L_star(p, 1),
    L_star_q09=M.L_star(p, 0.9), L_star_q09_resource_only=M.L_star(p, 1) * 0.9,
    g=g, khat=khat, g_weak=M.growth_star(p, tau=WEAK)[0], g_tau0=M.growth_star(p, tau=0.0)[0],
    elast_resource=res_el, elast_direct=dir_el,
    Lbar=Lbar, A_cap=p.n_star * (p.pi0 + p.pi1), A_noresource=p.n_star * (p.pi0 + p.pi1),
    tau_safe_q0=M.tau_safe(p, x0[3], Lbar), tau_safe_qbar=M.tau_safe(p, 1.0, Lbar),
    overshoot_ratio=(p.r_B - p.chi) / (1 + p.r_B - p.chi),
    extinct_threshold=(1 + p.r_B - p.chi) / p.r_B,
    logistic_cond=(1 + p.r_B - p.chi) ** 2 / (4 * p.r_B),
    eig=[p.a * (1 - p.beta), p.n_star * (p.pi0 + p.pi1), 1 - p.r_B + p.chi, 0.0],
)
for tau in (WEAK, 0.02, 0.03, BASE):
    d, yp = M.Dmax_coeff(p, tau)
    R["closed"][f"Dmax_{tau}"] = d
    R["closed"][f"Ypeak_{tau}"] = yp
R["closed"]["halflife_L"] = np.log(.5) / np.log(R["closed"]["eig"][1])

# ---------------------------------------------------------------- scenarios
M.CLIP_HITS[0] = 0
scen = {
    "Baseline": lambda t: BASE,
    "Weak policy": lambda t: WEAK,
    "Tax from $t=14$": lambda t: WEAK if t < 14 else BASE,
    "Tax from $t=15$": lambda t: WEAK if t < 15 else BASE,
}
S = {k: simulate(p, x0, T, f) for k, f in scen.items()}
R["clip_hits"] = M.CLIP_HITS[0]
cols = ["k", "y", "Y", "n", "pi", "l", "L", "q", "RB", "bbar", "D", "e"]
R["table"] = {k: {int(t): {c: float(df.loc[t, c]) for c in cols} for t in (10, 15, 20)}
              for k, df in S.items()}

w = S["Weak policy"]
first_fall = int(w.t[(w.t > 0) & (w.q < w.q.shift(1))].min())
R["timeline_weak"] = dict(
    q_first_fall=first_fall,
    l_below_1=int(w.t[(w.t > 2) & (w.l < 1)].min()),
    L_peak=int(w.L.idxmax()), Y_peak=int(w.Y.idxmax()),
    RB_zero=int(w.t[w.RB == 0].min()),
    gy_before=float(w.y[8] / w.y[7]), gy_after=float(w.y[20] / w.y[19]),
    gk_after=float(w.k[20] / w.k[19]),
)
b = S["Baseline"]
R["ratio_weak_base"] = {int(t): dict(y=float(w.y[t] / b.y[t]), k=float(w.k[t] / b.k[t]),
                                      Y=float(w.Y[t] / b.Y[t]), L=float(w.L[t] / b.L[t]))
                        for t in (10, 14, 15, 20)}


# ---------------------------------------------------------------- delay and rescue
def viable(pp, Td, tau, weak=WEAK, TT=150):
    df = simulate(pp, x0, TT, lambda t: weak if t < Td else tau)
    return not (df.RB == 0).any(), df


GRID = np.round(np.arange(0.0, 0.1000001, 1e-4), 6)
COARSE = np.round(np.arange(0.10, 0.9500001, 0.01), 6)


def robust_min(ok):
    """Smallest x such that ok(x) holds at x and at every grid point above it.
    Viability is not monotone in the tax below this value (the resource map
    oscillates, eigenvalue 1 - r + chi = -0.8), so plain bisection depends on
    its bracket. Returns None if ok fails at some coarse point up to 0.95."""
    if not all(ok(x) for x in COARSE):
        return None
    vals = [ok(x) for x in GRID]
    if all(vals):
        return 0.0
    last = max(i for i, v in enumerate(vals) if not v)
    if last == len(GRID) - 1:
        return None
    lo, hi = GRID[last], GRID[last + 1]
    for _ in range(20):
        m = 0.5 * (lo + hi)
        if ok(m):
            hi = m
        else:
            lo = m
    return hi


def rescue_tax(pp, Td, weak=WEAK):
    return robust_min(lambda m: viable(pp, Td, m, weak)[0])


def no_return(pp, weak=WEAK):
    for Td in range(0, 60):
        if not viable(pp, Td, 0.95, weak)[0]:
            return Td
    return None


rows = []
for Td in range(8, (no_return(p) or 15) + 2):
    rt = rescue_tax(p, Td)
    ok, df = viable(p, Td, BASE)
    rows.append(dict(Td=Td, rescue=rt, base_ok=bool(ok),
                     Lmin=float(df.L[:40].min()), qmin=float(df.q[:40].min()),
                     q_at=float(w.q[Td]), L_at=float(w.L[Td]), RB_at=float(w.RB[Td]),
                     ratio_at=float(w.RB[Td] / (p.RB_bar * w.q[Td]))))
R["delay"] = rows
R["no_return_weak"] = no_return(p)

# ---------------------------------------------------------------- sensitivity
sens = []
for name, field, vals in [("zeta3", "z3", [0.70, 0.75, 0.80, 0.85, 0.90]),
                          ("pi1", "pi1", [0.15, 0.22, 0.30]),
                          ("v1", "v1", [0.008, 0.012, 0.016]),
                          ("gamma", "gamma", [0.04, 0.06, 0.08, 0.12]),
                          ("phi", "phi_M", [0.80, 1.00, 4 / 3])]:
    for v in vals:
        if field == "gamma":
            pp = M.calibrate_gamma(p, v, g)
        elif field == "phi_M":
            # world fossil price relative to the benchmark; gamma, nu, E_h and the clean
            # price unchanged, so fossil intensity mu and growth g move with the price
            pp = replace(p, pF_mult=v)
        else:
            pp = replace(p, **{field: v})
        # keep L* = 10 when pi1 changes by re-solving nu (not at the benchmark value)
        if field == "pi1" and v != p.pi1:
            from scipy.optimize import brentq
            nu0 = (pp.pi0 + pp.pi1) * pp.Phi / (1 - pp.a + pp.Phi * pp.a)
            nu = brentq(lambda z: M.L_star(replace(pp, nu=z), 1) - 10, nu0 * (1 + 1e-9), 0.6)
            pp = replace(pp, nu=nu)
            Eh = brentq(lambda E: M.growth_star(replace(pp, E_h=E))[0] - g, 0.5, 80)
            pp = replace(pp, E_h=Eh)
        Lb = M.Lbar_bound(pp, x0[2])
        ts = M.tau_safe(pp, x0[3], Lb)
        base_ok = viable(pp, 999, BASE, BASE)[0]
        weak_ok = viable(pp, 999, WEAK, WEAK)[0]
        nr = None if weak_ok else no_return(pp)
        sens.append(dict(param=name, value=v, tau_safe=ts, base_ok=bool(base_ok),
                         weak_ok=bool(weak_ok), no_return=nr,
                         elast_direct=M.elasticity_L_star(pp, 1)[1]))
R["sens"] = sens

# minimal constant tax (numerical) that avoids extinction / keeps q non-declining
def min_tax(pred, energy=False):
    """Smallest constant rate above which pred holds (output tax, or energy levy)."""
    if energy:
        return robust_min(lambda m: pred(simulate(replace(p, tau=0.0, tE=m), x0, 150)))
    return robust_min(lambda m: pred(simulate(replace(p, tau=m), x0, 150)))
VIA = lambda df: not (df.RB == 0).any()
MONO = lambda df: (df.q.diff().fillna(0) >= -1e-12).all()
R["tau_numeric_viable"] = min_tax(VIA)
R["tau_numeric_monotone"] = min_tax(MONO)

# ---------------------------------------------------------------- energy levy
ts = R["closed"]["tau_safe_q0"]
tEs = M.tE_safe(p, x0[3], Lbar)
conv = tEs / ts                # (1 - gamma) / (gamma * thF0)
thF_s = M.energy_block(p, tEs)[3]
# grid in output-tax-equivalent units (tE = conv * m) so robust_min's grid fits
tE_mono = robust_min(lambda m: MONO(simulate(replace(p, tau=0.0, tE=conv * m), x0, 150))) * conv
tE_via = robust_min(lambda m: VIA(simulate(replace(p, tau=0.0, tE=conv * m), x0, 150))) * conv
so = simulate(replace(p, tau=ts), x0, 150)
se = simulate(replace(p, tau=0.0, tE=tEs), x0, 150)
R["energy"] = dict(tE_safe=tEs, tE_monotone=tE_mono, tE_viable=tE_via,
                   tau_monotone_conv=R["tau_numeric_monotone"] * conv,
                   tau_viable_conv=R["tau_numeric_viable"] * conv,
                   rev_share_out=ts, rev_share_E=ts * thF_s / (p.thF0 * (1 + tEs)),
                   rev_share_E_sim=float((se.G / se.Y).mean()), thF0=p.thF0, thF_safe=thF_s,
                   g_out=float((so.y[140] / so.y[130]) ** 0.1), g_E=float((se.y[140] / se.y[130]) ** 0.1),
                   M50_ratio=float(se.RM[50] / so.RM[50]),
                   mono_out=bool(MONO(so)), mono_E=bool(MONO(se)))
E_ = R["energy"]
s_ = "\\begin{tabular}{lcc}\n\\toprule\n & Output tax $\\tau$ & Fossil levy $t_E$ \\\\\n\\midrule\n"
s_ += f"Safe-passage rate (closed form) & {ts:.4f} & {tEs:.3f} \\\\\n"
s_ += f"Simulated threshold for non-decreasing $q_t$ & {R['tau_numeric_monotone']:.4f} & {tE_mono:.3f} \\\\\n"
s_ += f"Simulated threshold for positive stock & {R['tau_numeric_viable']:.4f} & {tE_via:.3f} \\\\\n"
s_ += f"Revenue as a share of net output at the safe rate & {ts:.4f} & {E_['rev_share_E']:.4f} \\\\\n"
s_ += f"Growth factor $g$ at the safe rate & {E_['g_out']:.3f} & {E_['g_E']:.3f} \\\\\n"
s_ += f"Fossil share of energy spending & {p.thF0:.3f} & {thF_s:.3f} \\\\\n"
s_ += f"Fossil energy use at $t=50$, relative to the output tax & 1.000 & {E_['M50_ratio']:.3f} \\\\\n"
s_ += "\\bottomrule\n\\end{tabular}\n"
open("tab_energy.tex", "w").write(s_)


# ---------------------------------------------------------------- figures
C = ["#257de0", "#f47230", "#00b894", "#f2a600"]
LS = ["-", "--", "-.", ":"]
INK, INK2 = "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "lines.linewidth": 2})

fig, ax = plt.subplots(2, 3, figsize=(10, 5.6))
panels = [("q", "Environmental quality $q_t$", False),
          ("RB", "Resource stock $R_t$", False),
          ("L", "Population $L_t$", False),
          ("l", r"Population growth factor $\pi_t n_t$", False),
          ("Y", "Aggregate net output $Y_t$ (log)", True),
          ("y", "Net output per adult $y_t$ (log)", True)]
for a_, (c, title, lg) in zip(ax.flat, panels):
    for i, (k, df) in enumerate(S.items()):
        yv = df[c].where(df[c] > 0) if lg else df[c]
        a_.plot(df.t, yv, color=C[i], ls=LS[i], label=k)
    if lg:
        a_.set_yscale("log")
    if c == "l":
        a_.axhline(1, color=INK2, lw=0.8)
        a_.set_ylim(0.4, 1.15)
    a_.set_title(title, color=INK, fontsize=9, loc="left")
    a_.set_xlabel("Generation $t$")
    a_.grid(axis="y", color="#e6e6e6", lw=0.6)
ax[0, 0].legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig("fig_scenarios.png", dpi=200)
plt.close(fig)

# net damage hump (environmental Kuznets shape) for several tax rates
fig, a_ = plt.subplots(figsize=(5.5, 3.4))
Y = np.logspace(-1, 6, 500)
for i, tau in enumerate((0.0, WEAK, 0.03, BASE)):
    D = p.v1 * (p.rhoM * Y) ** p.z1 + p.v2 * M.L_star(p, 1) ** p.z2 - p.v3 * (tau * Y) ** p.z3
    a_.plot(Y, D, color=C[i], ls=LS[i], label=rf"$\tau={tau}$")
a_.axhline((p.theta - 1) * p.q_bar, color=INK2, lw=0.9)
a_.text(9e5, (p.theta - 1) * p.q_bar + 0.015, r"regeneration at the cap, $(\theta-1)\bar q$", color=INK2, fontsize=8, ha="right")
a_.axhline((p.theta - 1) * p.q_min, color=INK2, lw=0.9, ls=":")
a_.text(9e5, (p.theta - 1) * p.q_min + 0.015, r"regeneration at the floor, $(\theta-1)q_{\min}$", color=INK2, fontsize=8, ha="right")
a_.set_xscale("log")
a_.set_ylim(-0.3, 0.6)
a_.set_xlabel("Aggregate net output $Y$ (log scale)")
a_.set_ylabel("Net damage $D$")
a_.legend(frameon=False, fontsize=8, loc="upper left")
a_.grid(axis="y", color="#e6e6e6", lw=0.6)
fig.tight_layout()
fig.savefig("fig_damage.png", dpi=200)
plt.close(fig)

json.dump(R, open("results.json", "w"), indent=1, default=float)
print(json.dumps(R["closed"], indent=1, default=float))
print("clip hits", R["clip_hits"])
print(json.dumps(R["timeline_weak"], indent=1))
print(json.dumps(R["ratio_weak_base"], indent=1))
for r in R["delay"]:
    print(r)
print("no return", R["no_return_weak"])
for s in R["sens"]:
    print(s)
print("numeric min taxes", R["tau_numeric_viable"], R["tau_numeric_monotone"])
print(json.dumps(R["energy"], indent=1))
