import json
R=json.load(open('results.json'))
out=[]
# scenario table
sc=["Baseline","Weak policy","Tax from $t=14$","Tax from $t=15$"]
lab={"Baseline":"Baseline","Weak policy":"Weak policy","Tax from $t=14$":"Tax from $t=14$","Tax from $t=15$":"Tax from $t=15$"}
rows=[("q","$q_t$",3),("RB","$R_t$",3),("L","$L_t$",2),("l","$\\pi_t n_t$",3),("Y","$Y_t$",1),("y","$y_t$",1),("k","$k_t$",2)]
s="\\begin{tabular}{l"+"rrr"*2+"}\n\\toprule\n"
for block in (sc[:2],sc[2:]):
    s+=" & "+" & ".join(f"\\multicolumn{{3}}{{c}}{{{lab[b]}}}" for b in block)+" \\\\\n"
    s+="\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\n"
    s+="Variable"+" & $t=10$ & $t=15$ & $t=20$"*2+" \\\\\n\\midrule\n"
    for key,name,d in rows:
        vals=[]
        for b in block:
            for t in ("10","15","20"):
                v=R["table"][b][t][key]
                vals.append(f"{v:,.{d}f}")
        s+=name+" & "+" & ".join(vals)+" \\\\\n"
    s+="\\midrule\n" if block==sc[:2] else ""
s+="\\bottomrule\n\\end{tabular}\n"
open('tab_scenarios.tex','w').write(s)
# delay table
s="\\begin{tabular}{ccccccc}\n\\toprule\n$t_a$ & $q_{t_a}$ & $R_{t_a}/\\mathcal K(q_{t_a})$ & $L_{t_a}$ & Rescue tax & $\\tau=0.05$ viable? & $\\min_t L_t$ \\\\\n\\midrule\n"
for r in R["delay"]:
    rt="none" if r["rescue"] is None else f"{r['rescue']:.3f}"
    ratio="extinct" if r['RB_at']==0 else f"{r['ratio_at']:.3f}"
    s+=f"{r['Td']} & {r['q_at']:.3f} & {ratio} & {r['L_at']:.2f} & {rt} & {'Yes' if r['base_ok'] else 'No'} & {r['Lmin']:.2f} \\\\\n"
s+="\\bottomrule\n\\end{tabular}\n"
open('tab_delay.tex','w').write(s)
# sensitivity
names={"zeta3":"$\\zeta_3$","pi1":"$\\pi_1$","v1":"$v_1$","gamma":"$\\gamma$","phi":"$\\phi/\\phi_0$"}
s="\\begin{tabular}{llccccc}\n\\toprule\nParameter & Value & $\\tau^{s}(q_0)$ & Baseline viable? & Weak policy viable? & Point of no return & $\\varepsilon^{\\mathrm{dir}}$ \\\\\n\\midrule\n"
prev=None
for r in R["sens"]:
    if prev and prev!=r["param"]: s+="\\addlinespace\n"
    prev=r["param"]
    nr="--" if r["no_return"] is None else str(r["no_return"])
    s+=f"{names[r['param']]} & {r['value']:.3f} & {r['tau_safe']:.4f} & {'Yes' if r['base_ok'] else 'No'} & {'Yes' if r['weak_ok'] else 'No'} & {nr} & {r['elast_direct']:.2f} \\\\\n"
s+="\\bottomrule\n\\end{tabular}\n"
open('tab_sens.tex','w').write(s)
print(open('tab_scenarios.tex').read()); print(open('tab_delay.tex').read()); print(open('tab_sens.tex').read())
