"""Noise vs starting grid at one weight point (runs from configs/chaos_split_*.sh, --grid-div design).
Outcome per run = surviving families at the end (A+G, B+P, C+O alive). For Y = 1[outcome == the commonest]:
  total Var(Y) = p(1-p) = E_grid[Var_noise(Y)] + Var_grid(E_noise[Y])
  Var_grid(E[Y|g]) is estimated without bias as var(ybar_g) - mean(ybar_g(1-ybar_g))/(n_g-1);
  share decided by the grid = that / p(1-p) (an intraclass correlation).
Tests: chi-square homogeneity of the outcome across grids; permutation test of I(outcome; grid).
usage: python chaos_split.py runs.jsonl"""
import sys, json, collections
import numpy as np
from scipy.stats import chi2_contingency
R=[json.loads(l) for l in open(sys.argv[1])]
def fam(r):
    x=r['final_rho']; return ''.join(f for f,v in zip('ABC',(x[0]+x[5],x[1]+x[4],x[2]+x[3])) if v>0) or '-'
def halt(r):
    s=[v for v in (r['mono_step'],r['settled_step'],r['absorbed_step']) if v is not None]; return min(s) if s else None
out=[(r['grid_seed'],fam(r),halt(r)) for r in R]
c=collections.Counter(o for _,o,_ in out); print(len(out),'runs; outcomes:',dict(c.most_common()))
print('still moving at cap:',sum(h is None for *_,h in out))
top=c.most_common(1)[0][0]
G=sorted({g for g,_,_ in out}); byg={g:[o for gg,o,_ in out if gg==g] for g in G}
y=np.array([np.mean([o==top for o in byg[g]]) for g in G]); n=np.array([len(byg[g]) for g in G])
p=np.mean([o==top for _,o,_ in out]); tot=p*(1-p)
vb=y.var(ddof=1)-np.mean(y*(1-y)/(n-1))
print(f'P({top}) = {p:.3f}; total var {tot:.4f}; between-grid var of P (bias-corrected) {vb:.4f}; share decided by the grid {vb/tot:.3f}')
print('per-grid P(%s):'%top, ' '.join(f'{v:.2f}' for v in sorted(y)))
cats=sorted(c); T=np.array([[sum(o==k for o in byg[g]) for k in cats] for g in G])
chi,pv,dof,_=chi2_contingency(T[:,T.sum(0)>0]); print(f'chi-square homogeneity across grids: chi2={chi:.1f}, dof={dof}, p={pv:.3g}')
def MI(lab_g,lab_o):
    N=len(lab_o); j=collections.Counter(zip(lab_g,lab_o)); pg=collections.Counter(lab_g); po=collections.Counter(lab_o)
    return sum(v/N*np.log2(v*N/(pg[a]*po[b])) for (a,b),v in j.items())
gl=[g for g,_,_ in out]; ol=[o for _,o,_ in out]; mi=MI(gl,ol)
rng=np.random.default_rng(1); null=[MI(gl,list(rng.permutation(ol))) for _ in range(2000)]
H=-sum(v/len(ol)*np.log2(v/len(ol)) for v in c.values())
print(f'H(outcome) = {H:.3f} bits; I(outcome; grid) = {mi:.3f} bits, permutation null mean {np.mean(null):.3f}, 95% {np.percentile(null,95):.3f}, p = {np.mean(np.array(null)>=mi):.4f}; excess {mi-np.mean(null):.3f} bits')
hs=collections.defaultdict(list)
for _,o,h in out:
    if h is not None: hs[o].append(h)
for o,v in hs.items(): print(f'  {o}: halt step median {int(np.median(v))}, 10-90% {int(np.percentile(v,10))}-{int(np.percentile(v,90))}')
