import sys,itertools,numpy as np
import os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from digitize import readpgm,ttest
g=readpgm(sys.argv[1]+'/panel_d.pgm').astype(float); d=255-g
x0,x1=36,1472; lw=(x1-x0)/20
def lane(i,frac=0.76):
    c=x0+lw*(i+.5); return int(c-lw*frac/2),int(c+lw*frac/2)
def band(rows,i,frac=0.76):
    a,b=lane(i,frac); s=d[rows[0]:rows[1],a:b]
    prof=s.mean(1)                      # vertical profile in lane
    bg=np.percentile(prof,20)           # lane-local background
    return np.clip(prof-bg,0,None).sum(), s.max()
strips={'UBR5':(40,132),'MOAP1':(166,246),'Cdh1':(281,361),'Dyrk2':(395,470),'Hsp70':(497,598)}
cbb=np.array([d[628:1353,lane(i)[0]:lane(i)[1]].mean() for i in range(20)])
res={}
for k,r in strips.items():
    v=np.array([band(r,i)[0] for i in range(20)]); res[k]=v
    print(k,'raw',' '.join('%5.0f'%x for x in v))
print('CBB     ',' '.join('%5.0f'%x for x in cbb))
print('UBR5 peak darkness (255=saturated)',' '.join('%3.0f'%band(strips['UBR5'],i)[1] for i in range(20)))
np.save(sys.argv[1]+'/dens.npy',np.vstack([res[k] for k in strips]+[cbb]))
plotted={'UBR5':([0,.190,.209,.341,.552,.582,1.123,1.166,1.177],[.541,.632,.842,1.479,1.837,1.893,1.958]),
 'Dyrk2':([1.162,.711,.685,.647,.505,.458,.344,.255,.246],[2.165,1.571,1.548,1.170,1.077,1.051,.860]),
 'Cdh1':([1.421,.895,.861,.850,.824,.675,.439,.392,.306],[1.630,1.453,1.439,1.404,1.238,.884,.608]),
 'MOAP1':([1.905,1.409,1.150,.980,.911,.785,.707,.657,.520],[1.602,.782,.75,.732,.694,.414,.253])}
for k in ['UBR5','MOAP1','Cdh1','Dyrk2']:
    n=res[k]/cbb; n=n/n.mean()
    R,S=n[:11],n[11:]
    print('\n',k,'normalized (band/CBB, mean=1):'); print('  resp lanes1-11:',' '.join('%.2f'%x for x in R)); print('  resist 12-20 :',' '.join('%.2f'%x for x in S))
    t,p=ttest(R,S); print('  all 20 lanes: resp mean %.2f, resist mean %.2f, Student p=%.4f'%(R.mean(),S.mean(),p))
    # best-matching 9-of-11 / 7-of-9 subset vs plotted (common scale, sorted-value matching)
    pl=np.sort(plotted[k][0]); pr=np.sort(plotted[k][1]); best=None
    for cl in itertools.combinations(range(11),9):
        a=np.sort(R[list(cl)])
        for cr in itertools.combinations(range(9),7):
            b=np.sort(S[list(cr)]); m=np.concatenate([a,b]); q=np.concatenate([pl,pr])
            s=(m@q)/(m@m); err=((s*m-q)**2).sum()
            if best is None or err<best[0]: best=(err,cl,cr,s)
    err,cl,cr,s=best
    dl=[i+1 for i in range(11) if i not in cl]; dr=[i+12 for i in range(9) if i not in cr]
    t2,p2=ttest(R[list(cl)],S[list(cr)])
    print('  best-fit excluded lanes:',dl,dr,'rms err %.3f'%np.sqrt(err/16),' p on my densitometry for that subset=%.4f'%p2)
    # all-subsets distribution of p
    ps=[]
    for cl in itertools.combinations(range(11),9):
        for cr in itertools.combinations(range(9),7):
            ps.append(ttest(R[list(cl)],S[list(cr)])[1])
    ps=np.array(ps); print('  over all %d ways to drop 2+2: p min %.4f median %.4f max %.4f; share with p<0.05: %.0f%%'%(len(ps),ps.min(),np.median(ps),ps.max(),100*(ps<.05).mean()))
