"""Step 7: do any ordinary, legitimate reasons for leaving samples out fit what is published?

usage: explanations.py <workdir> <data.json> <output json>

Three checks:
  A. Statistical outliers. Run Grubbs' test (alpha 0.05, two-sided, one pass) and Tukey's 1.5 x IQR
     rule within each group, on (i) the 16 plotted points and (ii) our 20-lane estimates.
  B. Sample quality visible on the gel. For each lane: total loading stain, Hsp70 signal, and how
     closely the lane's Coomassie banding pattern matches the typical lane (a degraded or
     stroma-rich sample has a different pattern).
  C. Do the lanes that best explain the published plots line up with the low-quality lanes?
"""
import sys,os,json,math,itertools
import numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from digitize import readpgm,tcdf_p
W,DJ,OUT=sys.argv[1],sys.argv[2],sys.argv[3]
D=json.load(open(DJ))
def tcrit(p,df):           # two-sided p -> |t|
    lo,hi=0.0,200.0
    for _ in range(80):
        mid=(lo+hi)/2
        if tcdf_p(mid,df)>p: lo=mid
        else: hi=mid
    return (lo+hi)/2
def grubbs(v,alpha=0.05):
    v=np.array(v,float); n=len(v)
    if n<3: return None
    G=np.abs(v-v.mean())/v.std(ddof=1); i=int(np.argmax(G))
    t=tcrit(alpha/n,n-2); Gc=(n-1)/math.sqrt(n)*math.sqrt(t*t/(n-2+t*t))
    return {'index':i,'value':round(float(v[i]),3),'G':round(float(G[i]),3),'G_crit':round(float(Gc),3),'flag':bool(G[i]>Gc)}
def tukey(v):
    v=np.array(v,float); q1,q3=np.percentile(v,[25,75]); f=1.5*(q3-q1)
    return [int(i) for i in np.nonzero((v<q1-f)|(v>q3+f))[0]]
PROT=['UBR5','Dyrk2','Cdh1','MOAP-1']
res={'outliers':{'plotted':{},'lanes':{}}}
print('A. outlier tests')
for k in PROT:
    P=D['plots'][k]; a=[p['v'] for p in P['responsive']]; b=[p['v'] for p in P['resistant']]
    res['outliers']['plotted'][k]={'responsive':{'grubbs':grubbs(a),'tukey_values':[a[i] for i in tukey(a)]},'resistant':{'grubbs':grubbs(b),'tukey_values':[b[i] for i in tukey(b)]}}
    n=D['lanes'][k]['norm']; a2,b2=n[:11],n[11:]
    ga,gb=grubbs(a2),grubbs(b2)
    res['outliers']['lanes'][k]={'responsive':{'grubbs':ga,'grubbs_lane':ga['index']+1,'tukey_lanes':[i+1 for i in tukey(a2)]},'resistant':{'grubbs':gb,'grubbs_lane':gb['index']+12,'tukey_lanes':[i+12 for i in tukey(b2)]}}
    r=res['outliers']['plotted'][k]; l=res['outliers']['lanes'][k]
    print(' ',k,'| 16 plotted: Grubbs resp',r['responsive']['grubbs']['flag'],r['responsive']['grubbs']['value'],'resist',r['resistant']['grubbs']['flag'],r['resistant']['grubbs']['value'],'Tukey',r['responsive']['tukey_values'],r['resistant']['tukey_values'],
          '| 20 lanes: Grubbs resp lane',l['responsive']['grubbs_lane'],l['responsive']['grubbs']['flag'],'resist lane',l['resistant']['grubbs_lane'],l['resistant']['grubbs']['flag'],'Tukey lanes',l['responsive']['tukey_lanes'],l['resistant']['tukey_lanes'])
g=readpgm(os.path.join(W,'panel_d.pgm')).astype(float); dk=255-g
x0,x1=36,1472; lw=(x1-x0)/20
def lane(i,frac=0.76):
    c=x0+lw*(i+.5); return int(c-lw*frac/2),int(c+lw*frac/2)
prof=np.array([dk[628:1353,lane(i)[0]:lane(i)[1]].mean(1) for i in range(20)])
load=prof.mean(1)
sm=np.array([np.convolve(p,np.ones(9)/9,'valid') for p in prof])
z=(sm-sm.mean(1,keepdims=True))/sm.std(1,keepdims=True)
sim=[]
for i in range(20):
    med=np.median(np.delete(z,i,0),0); sim.append(float(np.corrcoef(z[i],med)[0,1]))
hs=[]
for i in range(20):
    a,b=lane(i); s=dk[497:598,a:b].mean(1); hs.append(float(np.clip(s-np.percentile(s,20),0,None).sum()))
hs=np.array(hs)
res['quality']={'loading':[round(float(x),1) for x in load],'loading_rel':[round(float(x/np.median(load)),3) for x in load],
                'pattern_similarity':[round(x,3) for x in sim],'hsp70_rel':[round(float(x/np.median(hs)),3) for x in hs]}
print('B. lane quality'); print('  loading rel   ',' '.join('%.2f'%x for x in res['quality']['loading_rel'])); print('  pattern simil.',' '.join('%.2f'%x for x in sim)); print('  hsp70 rel     ',' '.join('%.2f'%x for x in res['quality']['hsp70_rel']))
order=np.argsort(sim); print('  least typical banding pattern: lanes',[int(i)+1 for i in order[:6]],'sims',[round(sim[i],2) for i in order[:6]])
print('  lowest loading: lanes',[int(i)+1 for i in np.argsort(load)[:6]])
# C. does dropping the 2 least-typical lanes per group reproduce the published plots?
N={k:np.array(D['lanes'][k]['norm']) for k in PROT}
def fit(drop):
    tot=0; per={}
    keepL=[i for i in range(11) if i+1 not in drop]; keepR=[i for i in range(11,20) if i+1 not in drop]
    for k in PROT:
        q=np.concatenate([np.sort([p['v'] for p in D['plots'][k]['responsive']]),np.sort([p['v'] for p in D['plots'][k]['resistant']])])
        m=np.concatenate([np.sort(N[k][keepL]),np.sort(N[k][keepR])]); s=(m@q)/(m@m); e=float(np.sqrt(((s*m-q)**2).mean())/q.std()); per[k]=round(e,3); tot+=e
    return tot,per
allfits=[]
for cl in itertools.combinations(range(1,12),2):
    for cr in itertools.combinations(range(12,21),2):
        allfits.append((fit(cl+cr)[0],cl+cr))
allfits.sort(); tots=np.array([f[0] for f in allfits])
cand={'least_typical_pattern':sorted([int(i)+1 for i in sorted(range(11),key=lambda i:sim[i])[:2]]+[int(i)+1 for i in sorted(range(11,20),key=lambda i:sim[i])[:2]]),
      'lowest_loading':sorted([int(i)+1 for i in sorted(range(11),key=lambda i:load[i])[:2]]+[int(i)+1 for i in sorted(range(11,20),key=lambda i:load[i])[:2]])}
res['fit']={'n_sets':len(allfits),'best':{'lanes':list(allfits[0][1]),'score':round(allfits[0][0],3)},'median_score':round(float(np.median(tots)),3),'candidates':{}}
print('C. fit to published plots (lower is better): best set',allfits[0][1],'%.2f'%allfits[0][0],'median %.2f'%np.median(tots))
for name,lanes in cand.items():
    t,per=fit(tuple(lanes)); rank=int((tots<t-1e-12).sum())+1
    res['fit']['candidates'][name]={'lanes':lanes,'score':round(t,3),'rank':rank}
    print('  drop by',name,lanes,'score %.2f rank %d of %d'%(t,rank,len(allfits)))
top=[f[1] for f in allfits[:20]]
freq={l:sum(l in t for t in top) for l in range(1,21)}; res['fit']['top20_frequency']=freq
json.dump(res,open(OUT,'w'),indent=1); print('wrote',OUT)
