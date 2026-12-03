import json

d = json.load(open("results_est.json"))
A, B = d["A"], d["B"]

# implications of literature-based values
s = ("\\setlength{\\tabcolsep}{4pt}\n\\begin{tabular}{lccccccc}\n\\toprule\n"
     "Parameterisation & $\\pi_1$ & $\\pi_2$ & $\\zeta_3$ & $\\sigma(\\bar q)$ & $\\varepsilon^{\\mathrm{dir}}$ & "
     "$\\tau^s(q_0)$ & No return / $Y$ peak \\\\\n\\midrule\n")
for r in A["implications"]:
    if r["weak_collapse"]:
        yp = "endpoint" if r["Ypeak"] == "none" else str(r["Ypeak"])
        wk = f"{r['no_return']} / {yp}"
    else:
        wk = "stock persists"
    s += (f"{r['label']} & {r['pi1']:.3f} & {r['pi2']:.3f} & {r['z3']:.3f} & {r['sigma']:.3f} & "
          f"{r['elast_dir']:.2f} & {r['tau_safe']:.4f} & {wk} \\\\\n")
s += "\\bottomrule\n\\end{tabular}\n"
open("tab_lit_impl.tex", "w").write(s)

# Monte Carlo
t = B["truth"]
rows = [("$\\pi_1$ (OLS)", "ols_pi1", t["pi1"]), ("$\\pi_1$ (IV)", "iv_pi1", t["pi1"]),
        ("$\\pi_2$ (OLS)", "ols_pi2", t["pi2"]), ("$\\pi_2$ (IV)", "iv_pi2", t["pi2"]),
        ("$\\theta$ (GMM)", "theta", t["theta"]), ("$\\zeta_1$ (GMM)", "z1", t["z1"]),
        ("$\\zeta_3$ (GMM)", "z3", t["z3"]), ("Share with $\\hat\\zeta_3>\\hat\\zeta_1$", "z3_gt_z1", 1.0),
        ("Implied $\\tau^s(q_0)$", "tau_safe", B["true_tau_safe"])]
s = ("\\begin{tabular}{lccccc}\n\\toprule\n"
     " & & \\multicolumn{2}{c}{$\\mathrm{sd}(\\text{error in }q)=0.03$} & "
     "\\multicolumn{2}{c}{$\\mathrm{sd}(\\text{error in }q)=0.10$} \\\\\n"
     "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\n"
     "Parameter & True value & Mean & s.d. & Mean & s.d. \\\\\n\\midrule\n")
for name, k, tv in rows:
    a, b = B["sdq=0.03"][k], B["sdq=0.1"][k]
    s += f"{name} & {tv:.3f} & {a['mean']:.3f} & {a['sd']:.3f} & {b['mean']:.3f} & {b['sd']:.3f} \\\\\n"
s += "\\bottomrule\n\\end{tabular}\n"
open("tab_mc.tex", "w").write(s)
print(open("tab_lit_impl.tex").read())
print(open("tab_mc.tex").read())
print("nS", B["sdq=0.03"]["nS"]["mean"], "nD", B["sdq=0.03"]["nD"]["mean"])
