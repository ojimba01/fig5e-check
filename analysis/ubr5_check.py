import json,sys,numpy as np
import os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from digitize import ttest,welch
d=json.load(open(sys.argv[1]+'/ubr5_pts.json'))['values']
L=d['L']+[0.0]; R=d['R']
a=np.array(L);b=np.array(R)
print('Responsive n=%d mean=%.3f sd=%.3f (drawn mean 0.595, drawn sd bars 0.140..1.050 => sd 0.455)'%(len(a),a.mean(),a.std(ddof=1)))
print('Resistant  n=%d mean=%.3f sd=%.3f (drawn mean 1.311, drawn bars 0.683..1.937 => sd 0.627)'%(len(b),b.mean(),b.std(ddof=1)))
print('Student t=%.3f p=%.4f ; Welch p=%.4f ; published 0.0190'%(*ttest(L,R),welch(L,R)[1]))
# sensitivity: +-0.01 digitization noise
rng=np.random.default_rng(0); ps=[ttest(a+rng.normal(0,0.008,9),b+rng.normal(0,0.008,7))[1] for _ in range(2000)]
print('p range under +-0.008 digitizing noise: %.4f..%.4f'%(min(ps),max(ps)))
