"""Figures for the blue/yellow coexistence page (viz/ab_coexist)."""
import json, numpy as np, collections, glob, re, shutil
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image
OUT='viz/ab_coexist/'; R='../../runs/'
SC='C:/Users/sassa/AppData/Local/Temp/claude/61478a36b26b087e/2178ce46-ab84-4933-b286-680865a12be3/scratchpad/'
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'font.family':'DejaVu Sans'})
# ---- per-point longest stretch (same criterion as ab_stats.py) ----
best=collections.defaultdict(float); seen=set()
for fn in ['runs/v74/seeds070_s1.jsonl','runs/v74/dense070.jsonl']:
  for line in open(fn):
    r=json.loads(line)
    if r.get('schedule'): continue
    k=(tuple(r['w']),r['seed'],r['L'])
    if k in seen: continue
    seen.add(k)
    st=np.array(r['tau_edges'])/r['alpha']; g=lambda s: np.array([np.nan if x is None else x for x in r[s]])
    A,B,C,O,P,G=(g('rho_'+s) for s in 'ABCOPG'); act=g('act')
    mx=np.maximum(A,B); mn=np.minimum(A,B)
    ok=(mn>=0.02)&(mn>=0.2*mx)&((C+O+P+G)<0.25*(A+B))&(act>0.02)
    b=0; c0=None
    for i in range(1,len(A)):
      if np.isnan(A[i]): break
      if ok[i]: c0=st[i-1] if c0 is None else c0; b=max(b,st[i]-c0)
      else: c0=None
    w=tuple(r['w']); best[w]=max(best[w],b)
json.dump([[*w,v] for w,v in best.items()],open(OUT+'points.json','w'))
def xy(w): a,b,c=w; return b+c/2, c*np.sqrt(3)/2       # A bottom-left, B bottom-right, C top
fig,ax=plt.subplots(figsize=(7.2,6.4),dpi=150)
# dominant-w_C region: w_C > w_A and w_C > w_B -> polygon C corner,(1/3,1/3,1/3),(1/2,0,1/2),(0,1/2,1/2)
poly=[xy(p) for p in [(0,0,1),(0.5,0,0.5),(1/3,1/3,1/3),(0,0.5,0.5)]]
ax.add_patch(plt.Polygon(poly,color='#f4d6d3',lw=0,zorder=0))
tri=[xy(p) for p in [(1,0,0),(0,1,0),(0,0,1),(1,0,0)]]; ax.plot(*zip(*tri),color='#555',lw=0.8)
for p,q in [((0.5,0,0.5),(1/3,1/3,1/3)),((0,0.5,0.5),(1/3,1/3,1/3))]: ax.plot(*zip(xy(p),xy(q)),color='#c0392b',lw=1,ls='--')
W=np.array(list(best.keys())); V=np.array(list(best.values()))
X,Y=xy(W.T)
m0=V<300; ax.scatter(X[m0],Y[m0],s=3,color='#c9ccd3',lw=0,zorder=1)
m1=(V>=300)&(V<1000); ax.scatter(X[m1],Y[m1],s=14,color='#7f8fa6',lw=0,zorder=2)
m2=V>=1000; ax.scatter(X[m2],Y[m2],s=30,color='#2f6fdb',edgecolor='#b8a400',lw=1.2,zorder=3)
ax.text(*xy((1,0,0)),'A  (1,0,0)',ha='right',va='top'); ax.text(*xy((0,1,0)),'(0,1,0)  B',ha='left',va='top'); ax.text(*xy((0,0,1)),'C  (0,0,1)\n',ha='center',va='bottom')
ax.text(*xy((0.06,0.06,0.88)),'',ha='center')
ax.annotate('w_C largest\n(shaded)',xy=xy((0.25,0.25,0.5)),xytext=xy((0.62,0.0,0.38)),fontsize=10,color='#a8322a',arrowprops=dict(arrowstyle='-',color='#a8322a',lw=0.8))
ax.scatter([],[],s=30,color='#2f6fdb',edgecolor='#b8a400',lw=1.2,label='coexistence ≥ 1,000 steps (33 points)')
ax.scatter([],[],s=14,color='#7f8fa6',label='300–1,000 steps')
ax.scatter([],[],s=6,color='#c9ccd3',label='< 300 steps')
ax.legend(loc='upper right',frameon=False,fontsize=9.5)
ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-0.06,1.06); ax.set_ylim(-0.06,0.92)
fig.tight_layout(); fig.savefig(OUT+'triangle.png'); plt.close(fig)
print('points',len(W),'>=1000',m2.sum(),'outside dominant', sum(1 for w,v in best.items() if v>=1000 and not w[2]>max(w[0],w[1])))
# ---- B population over time ----
def series(d,sw):
    rows=[l.split(',') for l in open(d+'/series.csv').read().split('\n')[1:] if l]
    t=np.array([float(r[0]) for r in rows])/0.7; B=np.array([int(r[7]) for r in rows])
    return t-sw, B
fig,ax=plt.subplots(figsize=(7.6,4.2),dpi=150)
for d,sw,lab,col,lw in [(R+'s882952/seed01',538,'path end point (0.371, 0.504, 0.125): metastable','#2f6fdb',2.2),
                     (R+'s882952_tie_m/seed01',197,'(0.499, 0.501, 0)','#1b3f8a',1.4),
                     (R+'s882952_half_197/seed01',197,'(1/2, 1/2, 0)','#8a93a6',1.4),
                     (R+'s882952_tie_p/seed01',197,'(0.501, 0.499, 0)','#b8a400',1.4)]:
    t,B=series(d,sw); m=(t>=0)&(B>0); ax.plot(t[m],B[m],color=col,lw=lw,label=lab)
ax.set_yscale('log'); ax.set_xlim(0,6000); ax.set_ylim(10,1e5)
ax.set_xlabel('steps after reaching the hold weights'); ax.set_ylabel('B cells (of 262,144)')
ax.legend(frameon=False,fontsize=9.5,loc='lower left'); ax.grid(axis='y',color='#e5e7eb',lw=0.6)
fig.tight_layout(); fig.savefig(OUT+'b_decay.png'); plt.close(fig)
for f in ['s866_grid.png','s882_grid.png','tie_m.png','ab_counter.png']: shutil.copy(SC+f,OUT+f)
