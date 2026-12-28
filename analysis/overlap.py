"""Step 6: could points hidden exactly behind visible markers explain the missing samples?

usage: overlap.py <data.json from export.py> <output json>

For each protein we take the 16 visible points and try every way of adding hidden duplicates of
visible values to reach 19 (10 + 9) or 20 (11 + 9) samples. Each arrangement is scored two ways:
  - mismatch: the largest gap between its group means / standard deviations and the mean and
    error-bar lines drawn in the paper's own plot (four numbers per plot);
  - p: the unpaired two-tailed Student's t-test p-value it would give.
If hidden points were real, some arrangement should match the drawn lines AND the published p.
"""
import sys,os,json,itertools
import numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from digitize import ttest
D=json.load(open(sys.argv[1])); TOL=0.015
out={'tolerance':TOL,'proteins':{}}
for k,P in D['plots'].items():
    a=[p['v'] for p in P['responsive']]; b=[p['v'] for p in P['resistant']]
    dr=P['drawn']; tg={s:(dr[s]['mean'],(dr[s]['hi']-dr[s]['lo'])/2) for s in 'LR'}
    def miss(v,t): v=np.array(v); return max(abs(v.mean()-t[0]),abs(v.std(ddof=1)-t[1]))
    base={'mismatch':round(float(max(miss(a,tg['L']),miss(b,tg['R']))),4),'p':round(float(ttest(a,b)[1]),5)}
    rec={'published_p':P['published_p'],'visible':base,'cases':{}}
    print(k,'published p',P['published_p'],'| 16 visible: mismatch %.3f p %.4f'%(base['mismatch'],base['p']))
    for total,na,nb in [(19,1,2),(20,2,2)]:
        arr=[]
        for ea in itertools.combinations_with_replacement(a,na):
            va=a+list(ea); ma=miss(va,tg['L'])
            for eb in itertools.combinations_with_replacement(b,nb):
                vb=b+list(eb); arr.append((float(max(ma,miss(vb,tg['R']))),float(ttest(va,vb)[1])))
        arr.sort(); ok=[x for x in arr if x[0]<=TOL]
        ps=[x[1] for x in arr]
        near=min(ps,key=lambda p:abs(np.log(p)-np.log(P['published_p'])))
        c={'n_arrangements':len(arr),'n_matching_lines':len(ok),'best_mismatch':round(arr[0][0],4),'p_at_best_mismatch':round(arr[0][1],5),
           'p_range_all':[round(min(ps),5),round(max(ps),5)],'closest_p_to_published':round(near,5),
           'p_range_matching':[round(min(x[1] for x in ok),5),round(max(x[1] for x in ok),5)] if ok else None,
           'points':[[round(m,4),round(p,5)] for m,p in arr]}
        rec['cases'][str(total)]=c
        print('  %d samples: %d arrangements, %d match the drawn lines within %.3f; best mismatch %.3f (p %.4f); p over all arrangements %.4f..%.4f; among matching: %s'%(total,len(arr),len(ok),TOL,arr[0][0],arr[0][1],min(ps),max(ps),c['p_range_matching']))
    out['proteins'][k]=rec
json.dump(out,open(sys.argv[2],'w'))
print('wrote',sys.argv[2])
