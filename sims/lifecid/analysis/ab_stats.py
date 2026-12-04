"""Statistics for: 'without a dominant w_C, blue/yellow coexistence (>= T steps) does not occur'
in fixed-weight random-start runs. Same bin criterion as ab_balanced.py.
usage: python ab_stats.py T files..."""
import sys, json, numpy as np, collections
from scipy.stats import fisher_exact, beta
T=float(sys.argv[1]); seen=set(); rows=[]
for fn in [a for a in sys.argv[2:] if not a.startswith("--")]:
  for line in open(fn):
    r=json.loads(line)
    if r.get('schedule'): continue
    k=(tuple(r['w']),r['seed'],r['L'])
    if k in seen: continue
    seen.add(k)
    st=np.array(r['tau_edges'])/r['alpha']
    g=lambda s: np.array([np.nan if x is None else x for x in r[s]])
    A,B,C,O,P,G=(g('rho_'+s) for s in 'ABCOPG'); act=g('act')
    mx=np.maximum(A,B); mn=np.minimum(A,B)
    ok=(mn>=0.02)&(mn>=0.2*mx)&((C+O+P+G)<0.25*(A+B))&(act>0.02)
    best=0; c0=None; last=0
    for i in range(1,len(A)):
      if np.isnan(A[i]): break
      last=st[i]
      if ok[i]:
        c0=st[i-1] if c0 is None else c0; best=max(best,st[i]-c0)
      else: c0=None
    w=r['w']; rows.append((w, r['seed'], best, last))
def ub(k,n): return beta.ppf(0.95,k+1,n-k) if n>k else 1.0   # one-sided 95% Clopper-Pearson upper bound
eligible=[x for x in rows if (x[3]>=T+50 or "--all" in sys.argv)]   # run long enough to show a T-step stretch
dom=lambda w: w[2]>max(w[0],w[1])
for name,sel in [('w_C dominant',lambda w:dom(w)),('w_C not dominant',lambda w:not dom(w)),
                 ('  ... and w_A<w_B (B can compete)',lambda w:not dom(w) and w[0]<w[1]),
                 ('  ... A-B edge band w_C<=0.15',lambda w:w[2]<=0.15)]:
    S=[x for x in eligible if sel(x[0])]; k=sum(x[2]>=T for x in S)
    pts=collections.defaultdict(list)
    for x in S: pts[tuple(x[0])].append(x[2]>=T)
    kp=sum(any(v) for v in pts.values())
    print(f'{name:38s} runs {len(S):6d} hits {k:4d} rate {k/len(S):.5f} (95% UB {ub(k,len(S)):.5f}) | points {len(pts):5d} with a hit {kp:4d} (UB {ub(kp,len(pts)):.4f})')
D=[x for x in eligible if dom(x[0])]; N=[x for x in eligible if not dom(x[0])]
a=sum(x[2]>=T for x in D); c=sum(x[2]>=T for x in N)
print('Fisher exact (runs), dominant vs not:', fisher_exact([[a,len(D)-a],[c,len(N)-c]],alternative='greater'))
hits=[x for x in eligible if x[2]>=T]
print('hits with w_C not dominant:', [(x[0],x[1],round(x[2])) for x in hits if not dom(x[0])])
print('max stretch with w_C not dominant:', max(x[2] for x in N), ' dominant:', max(x[2] for x in D))
# margin: how far into the dominant region do hits sit? w_C - max(wA,wB)
print('hits: w_C - max(w_A,w_B) quantiles', np.round(np.quantile([x[0][2]-max(x[0][0],x[0][1]) for x in hits],[0,.1,.5,.9,1]),3))
