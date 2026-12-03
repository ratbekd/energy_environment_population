"""Numbers and tables for the price and innovation extension."""
import json
import numpy as np
import model as M
from model import P
from ext import X, simulate_ext, tau_safe_intensity
from dataclasses import replace

p = P()
x0 = [1.0, 1.0, 5.0, 0.98, 1.96]
WEAK, BASE = 0.015, 0.05
TT = 60


def viable(e, Td, tau_after, weak=WEAK, T=150):
    df = simulate_ext(p, e, x0, T, lambda t: weak if t < Td else tau_after)
    return not (df.RB == 0).any()


def no_return(e):
    for Td in range(0, 60):
        if not viable(e, Td, 0.95):
            return Td
    return None


rows = []
cases = [("Core model", X()),
         ("Scarcity: backstop $t=20$", X(T_ex=20)),
         ("Scarcity: backstop $t=15$", X(T_ex=15)),
         ("Scarcity: backstop $t=12$", X(T_ex=12)),
         ("Clean research: $\\xi=2$", X(xbar=0.01, xi=2)),
         ("Clean research: $\\xi=5$", X(xbar=0.01, xi=5)),
         ("Both: backstop $t=20$, $\\xi=2$", X(T_ex=20, xbar=0.01, xi=2))]
base_core = simulate_ext(p, X(), x0, TT, lambda t: BASE)
for name, e in cases:
    df = simulate_ext(p, e, x0, TT, lambda t: WEAK)
    coll = bool((df.RB == 0).any())
    q_fall = int(df.t[(df.t > 0) & (df.q < df.q.shift(1) - 1e-12)].min()) if (df.q.diff() < -1e-12).any() else None
    nr = no_return(e) if coll else None
    yp = int(df.Y.idxmax()) if coll else None
    ib = simulate_ext(p, e, x0, TT, lambda t: BASE)
    rows.append(dict(name=name, collapse=coll, q_fall=q_fall, no_return=nr, Ypeak=yp,
                     qmin=float(df.q.min()), Lmin=float(df.L[:40].min()),
                     p15=float(df.p[15]), eps15=float(df.eps[15]),
                     kappa15=float(df.kappa_int[15] / df.kappa_int[0]),
                     y40_base_rel=float(ib.y[40] / base_core.y[40]),
                     g_long=float((ib.y[55] / ib.y[45]) ** 0.1)))

# Proposition check: the intensity-scaled tax path keeps q non-decreasing
Lbar = M.Lbar_bound(p, x0[2])
ts0 = M.tau_safe(p, x0[3], Lbar)
checks = []
for name, e in cases[1:]:
    df0 = simulate_ext(p, e, x0, TT, lambda t: ts0)        # intensity path is policy-invariant
    kap = df0.kappa_int.values
    path = lambda t, kap=kap: tau_safe_intensity(ts0, kap[min(t, len(kap) - 1)], kap[0])
    df = simulate_ext(p, e, x0, TT, path)
    mono = bool((df.q.diff().fillna(0) >= -1e-12).all())
    checks.append(dict(name=name, monotone=mono, tau_end=float(path(TT - 1))))

R = dict(cases=rows, tau_s0=ts0, checks=checks)
json.dump(R, open("results_ext.json", "w"), indent=1, default=float)

s = "\\setlength{\\tabcolsep}{4pt}\n\\begin{tabular}{lcccccccc}\n\\toprule\n"
s += ("Case & Stock lost? & $q$ falls & No return & $Y$ peak & $\\min q_t$ & "
      "$\\min L_t$ & $\\iota_{15}/\\iota_0$ & $g$ \\\\\n\\midrule\n")
for r in rows:
    f = lambda v: "--" if v is None else str(v)
    s += (f"{r['name']} & {'Yes' if r['collapse'] else 'No'} & {f(r['q_fall'])} & {f(r['no_return'])} & "
          f"{f(r['Ypeak'])} & {r['qmin']:.2f} & {r['Lmin']:.2f} & {r['kappa15']:.2f} & {r['g_long']:.3f} \\\\\n")
s += "\\bottomrule\n\\end{tabular}\n"
open("tab_ext.tex", "w").write(s)
print(json.dumps(R, indent=1, default=float))
print(s)
