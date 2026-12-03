"""Levy paths, rebates, and levy-induced clean research: results_policy.json, tab_policy.tex, tab_research.tex.
Run from this folder: python3 run_policy.py   (about 10 seconds)
"""
import json
import numpy as np
import model as M
from model import P
from policy import Research, simulate_pol, least_cost_levy, ce_gain

p = P()
x0 = [1.0, 1.0, 5.0, 0.98, 1.96]
T = 150
DISC = 1.02 ** -30                       # two per cent a year, per 30-year generation
Lbar = M.Lbar_bound(p, x0[2])
TS = M.tau_safe(p, x0[3], Lbar)          # safe output tax, 0.0304
TES = M.tE_safe(p, x0[3], Lbar)          # safe levy
WEAK = 0.015 * (1 - p.gamma) / (p.gamma * p.thF0)   # weak output tax converted to a levy

NONE = Research()
FIXED5 = Research(vbar=0.01, eta_v=0.0, xi=5.0)
IND2 = Research(vbar=0.01, eta_v=1.0, xi=2.0)
IND5 = Research(vbar=0.01, eta_v=1.0, xi=5.0)


def lc(res):
    return lambda t, x: (least_cost_levy(p, x, res), 1.0, 0.0)


cases = [
    # key, panel, label, rule, research
    ("tax", "A", "Output tax $\\tau^s$, all spent on abatement", lambda t, x: (0.0, 1.0, TS), NONE),
    ("levy", "A", "Levy $t_E^s$, all spent on abatement", lambda t, x: (TES, 1.0, 0.0), NONE),
    ("levy2", "A", "Levy $2t_E^s$, half rebated", lambda t, x: (2 * TES, 0.5, 0.0), NONE),
    ("levy4", "A", "Levy $4t_E^s$, three quarters rebated", lambda t, x: (4 * TES, 0.25, 0.0), NONE),
    ("lc", "A", "Minimum current levy", lc(NONE), NONE),
    ("levy_ind5", "B", "Levy $t_E^s$, induced research, $\\xi=5$", lambda t, x: (TES, 1.0, 0.0), IND5),
    ("lc_ind2", "B", "Minimum levy, induced research, $\\xi=2$", lc(IND2), IND2),
    ("lc_ind5", "B", "Minimum levy, induced research, $\\xi=5$", lc(IND5), IND5),
    ("weak", "C", "Weak levy, no research", lambda t, x: (WEAK, 1.0, 0.0), NONE),
    ("weak_fix5", "C", "Weak levy, fixed research, $\\xi=5$", lambda t, x: (WEAK, 1.0, 0.0), FIXED5),
    ("weak_ind5", "C", "Weak levy, induced research, $\\xi=5$", lambda t, x: (WEAK, 1.0, 0.0), IND5),
]

S = {k: simulate_pol(p, x0, T, rule, res) for k, _, _, rule, res in cases}
ref = S["levy"]
R = dict(tau_safe=TS, tE_safe=TES, tE_weak=WEAK, disc=DISC, rows=[])
for key, panel, label, _, _ in cases:
    d = S[key]
    R["rows"].append(dict(
        key=key, panel=panel, label=label,
        mean_tE=float(d.tE[:50].mean()), peak_tE=float(d.tE.max()),
        t_peak=int(d.tE.idxmax()), first_levy=int(d.t[d.tE > 0].min()) if (d.tE > 0).any() else None,
        tE_t100=float(d.tE[100]),
        Gshare=float(d.Gshare[:50].mean()), research=float(d.vs[:50].mean()),
        min_q=float(d.q.min()), q_nondecreasing=bool((np.diff(d.q) >= -1e-9).all()),
        resource_lost=bool((d.RB == 0).any()), min_L=float(d.L[:40].min()),
        L50=float(d.L[50]), L149=float(d.L[149]),
        g=float((d.y[140] / d.y[130]) ** 0.1),
        M50=float(d.M[50] / ref.M[50]), rho50=float(d.rho[50]),
        ce=ce_gain(d, ref, DISC)))

json.dump(R, open("results_policy.json", "w"), indent=1)

# ------------------------------------------------------------------ tables
# tab_policy.tex (Section 6.4): levy rate and abatement share (panel A rows).
# tab_research.tex (Appendix G): levy-induced research and the weak levy (panels B and C).
def make_table(panel_keys, headers):
    s = ("\\begin{tabular}{lccccccc}\n\\toprule\n"
         "Policy & Mean rate & Peak rate & $G/Y$ & $\\min q_t$ & $\\min L_t$ & $g$ & Welfare \\\\\n"
         "\\midrule\n")
    prev = None
    for r in R["rows"]:
        if r["panel"] not in panel_keys:
            continue
        if headers and r["panel"] != prev:
            if prev is not None:
                s += "\\addlinespace\n"
            s += f"\\multicolumn{{8}}{{l}}{{{headers[r['panel']]}}}\\\\\n"
            prev = r["panel"]
        if r["key"] == "tax":
            rate, peak = f"{TS:.3f}", f"{TS:.3f}"
        else:
            rate, peak = f"{r['mean_tE']:.3f}", f"{r['peak_tE']:.3f}"
        s += (f"{r['label']} & {rate} & {peak} & {100 * r['Gshare']:.1f}\\% & {r['min_q']:.3f} & "
              f"{r['min_L']:.2f} & {r['g']:.3f} & {100 * r['ce']:+.1f}\\% \\\\\n")
    return s + "\\bottomrule\n\\end{tabular}\n"


s = make_table({"A"}, None)
open("tab_policy.tex", "w").write(s)
print(s)
s = make_table({"B", "C"}, {"B": "\\textit{A. Levy-induced clean research}",
                            "C": f"\\textit{{B. Weak levy (${WEAK:.3f}$) and research}}"})
open("tab_research.tex", "w").write(s)
print(s)
for r in R["rows"]:
    print(r)
