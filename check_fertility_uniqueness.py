import sys; sys.path.insert(0, '.')  # run from code/
import numpy as np, model as M
from model import P, replace, simulate
p=P(); x0=[1,1,5,.98,1.96]
paths=[lambda t:0.05, lambda t:0.015, lambda t:0.015 if t<14 else 0.05, lambda t:0.015 if t<15 else 0.05, lambda t:0.0, lambda t:0.3]
def G(pp,k,h,L,q,RB,tau,ns):
    a=pp.a; Om=(q/pp.q_bar)**(pp.psi/(1-pp.gamma)); bb=pp.chi*RB/L
    pi=np.clip(pp.pi0+pp.pi1*q+pp.pi3*bb/pp.b_ref,pp.pi_min,pp.pi_max)
    ht=h*(1-pp.nu*ns); y=pp.B*Om*k**a*ht**(1-a); w=(1-a)*y/ht
    c=(1-tau)*(h*w+a*y)/(1+pp.lam1+pp.lam2)
    return pp.lam1*(1-pp.beta)*c/((1-tau)*h*w*pp.nu+pi*pp.kappa)-ns
nmax=0; states=0; multi=0
ns=np.linspace(1e-6,(1-1e-9)/p.nu,20001)
for pp in [p, replace(p,pi1=0.15), replace(p,v1=0.016)]:
  for f in paths:
    df=simulate(pp,x0,150,f)
    for _,r in df.iterrows():
        if r.L<=1e-8: continue
        g=G(pp,r.k,r.h,r.L,r.q,r.RB,r.tau,ns); sc=np.sum(np.diff(np.sign(g))!=0)
        states+=1; multi+= sc!=1
print(states, multi)
