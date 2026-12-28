import sys,itertools,numpy as np
import os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from digitize import ttest
D=np.load(sys.argv[1]+'/dens.npy'); cbb=D[5]
names=['UBR5','MOAP1','Cdh1','Dyrk2']
plotted={'UBR5':([0,.190,.209,.341,.552,.582,1.123,1.166,1.177],[.541,.632,.842,1.479,1.837,1.893,1.958]),
 'Dyrk2':([1.162,.711,.685,.647,.505,.458,.344,.255,.246],[2.165,1.571,1.548,1.170,1.077,1.051,.860]),
 'Cdh1':([1.421,.895,.861,.850,.824,.675,.439,.392,.306],[1.630,1.453,1.439,1.404,1.238,.884,.608]),
 'MOAP1':([1.905,1.409,1.150,.980,.911,.785,.707,.657,.520],[1.602,.782,.75,.732,.694,.414,.253])}
N={k:D[i]/cbb for i,k in enumerate(names)}
out=[]
for cl in itertools.combinations(range(11),9):
    for cr in itertools.combinations(range(9),7):
        tot=0;per=[]
        for k in names:
            n=N[k]; m=np.concatenate([np.sort(n[list(cl)]),np.sort(n[11:][list(cr)])]); q=np.concatenate([np.sort(plotted[k][0]),np.sort(plotted[k][1])])
            s=(m@q)/(m@m); e=np.sqrt(((s*m-q)**2).mean())/q.std(); per.append(e); tot+=e
        out.append((tot,cl,cr,per))
out.sort(key=lambda t:t[0])
print('joint best exclusion sets (relative rms error per protein; lower=better):')
for tot,cl,cr,per in out[:6]:
    dl=[i+1 for i in range(11) if i not in cl]; dr=[i+12 for i in range(9) if i not in cr]
    n=N['UBR5']; p=ttest(n[list(cl)],n[11:][list(cr)])[1]
    print(' drop',dl,dr,'total %.2f'%tot,' '.join('%s %.2f'%(k,e) for k,e in zip(names,per)),'| UBR5 p on that subset %.4f'%p)
tots=np.array([o[0] for o in out]); print('error spread across all 1980 sets: best %.2f, 5th pct %.2f, median %.2f'%(tots[0],np.percentile(tots,5),np.median(tots)))
# how often each lane is dropped in the top 1% of fits
from collections import Counter
c=Counter()
for tot,cl,cr,per in out[:20]:
    for i in range(11):
        if i not in cl: c[i+1]+=1
    for i in range(9):
        if i not in cr: c[i+12]+=1
print('lane drop frequency in top-20 fits:',sorted(c.items(),key=lambda t:-t[1]))
# sensitivity of all-20 UBR5 p to lane-width / background choices is in densito; here leave-none: report
n=N['UBR5']; print('UBR5 all-20 p=%.4f ; Welch-free. Dropping only blank lanes 2&7: p=%.4f'%(ttest(n[:11],n[11:])[1], ttest(np.delete(n[:11],[1,6]),n[11:])[1]))
