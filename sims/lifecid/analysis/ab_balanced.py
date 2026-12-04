"""Balanced, active blue/yellow coexistence in fixed-weight random-start runs.
A bin counts if A,B >= 2%, minority >= 20% of majority, C+O+P+G < 25% of A+B, activity > 0.02.
Reports the longest unbroken stretch per run, and what took over when the stretch ended.
usage: python ab_balanced.py files..."""
import sys, json, numpy as np, collections
seen=set(); hits=[]; nruns=0; Ls=collections.Counter(); enders=collections.Counter()
for fn in sys.argv[1:]:
  for line in open(fn):
    r=json.loads(line)
    if r.get('schedule'): continue
    k=(tuple(r['w']),r['seed'],r['L'])
    if k in seen: continue
    seen.add(k); nruns+=1; Ls[(r['L'],r['n_steps'])]+=1
    st=np.array(r['tau_edges'])/r['alpha']
    g=lambda s: np.array([np.nan if x is None else x for x in r[s]])
    A,B,C,O,P,G=(g('rho_'+s) for s in 'ABCOPG'); act=g('act')
    mx=np.maximum(A,B); mn=np.minimum(A,B)
    ok=(mn>=0.02)&(mn>=0.2*mx)&((C+O+P+G)<0.25*(A+B))&(act>0.02)
    best=0; c0=None; endi=None
    for i in range(1,len(A)):
      if np.isnan(A[i]): break
      if ok[i]:
        c0=st[i-1] if c0 is None else c0
        if st[i]-c0>best: best=st[i]-c0; endi=i
      else: c0=None
    if best>=150:
      j=endi+1
      if j<len(A) and not np.isnan(A[j]):
        comp=dict(A=A[j],B=B[j],red=C[j]+O[j],P=P[j],G=G[j])
        if comp['red']>=0.25*(A[j]+B[j]): e='red family (C/O) grew'
        elif comp['P']+comp['G']>=0.25*(A[j]+B[j]): e='products P/G grew'
        elif min(A[j],B[j])<0.2*max(A[j],B[j]): e=('A' if A[j]>B[j] else 'B')+' took over'
        else: e='other (activity / threshold)'
      else: e='run ended'
      enders[e]+=1; hits.append((best,r['w'],r['seed'],r['L'],e))
print('runs',nruns,dict(Ls))
hits.sort(key=lambda h:-h[0])
for T in (150,300,500,700,1000): print(f'stretch >= {T}: {sum(h[0]>=T for h in hits)} runs')
print('what ended the stretch:',dict(enders))
for h in hits[:20]: print(round(h[0]),h[1:])
