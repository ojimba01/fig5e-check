"""Step 5: collect everything the web page shows into one JSON file.

usage: export.py <workdir> <output json>

Also runs the densitometry under different settings (lane width, background level, normaliser)
so the page can show how much the all-20-lanes answer depends on those choices.
"""
import sys,os,json,math
import numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from digitize import readpgm,ttest,welch
W=sys.argv[1]
PUB={'UBR5':0.0190,'Dyrk2':0.0007,'Cdh1':0.0138,'MOAP-1':0.1731}
FILES={'UBR5':'ubr5','Dyrk2':'dyrk2','Cdh1':'cdh1','MOAP-1':'moap1'}
YMAX={'UBR5':2.5,'Dyrk2':2.5,'Cdh1':2.0,'MOAP-1':2.5}
plots={}
for k,f in FILES.items():
    d=json.load(open(os.path.join(W,f+'_pts.json')))
    pts=d['points']
    if k=='UBR5':
        # One responsive marker sits on the x axis and is fused with the axis line, so the
        # detector cannot separate it. It is added by hand at 0.0. The drawn mean line (0.595)
        # is only reproduced with this ninth point included (8 points alone give 0.668).
        cx=float(np.median([p['x'] for p in pts if p['side']=='L']))
        pts.append({'side':'L','value':0.0,'x':cx,'area':0,'manual':True})
    out={'L':[],'R':[]}
    for s in 'LR':
        g=[p for p in pts if p['side']==s]; cx=np.mean([min(p['x'] for p in g),max(p['x'] for p in g)])
        for p in sorted(g,key=lambda p:-p['value']):
            out[s].append({'v':round(p['value'],3),'dx':round(p['x']-cx,1),'manual':bool(p.get('manual',False))})
    a=[p['v'] for p in out['L']]; b=[p['v'] for p in out['R']]
    t,p=ttest(a,b); 
    hl={s:sorted([h['value'] for h in d['hlines'] if h['side']==s]) for s in 'LR'}
    plots[k]={'responsive':out['L'],'resistant':out['R'],'published_p':PUB[k],'recomputed_p':round(float(p),4),'t':round(float(t),3),
              'welch_p':round(float(welch(a,b)[1]),4),'ymax':YMAX[k],
              'drawn':{s:{'lo':round(hl[s][0],3),'mean':round(hl[s][1],3),'hi':round(hl[s][2],3)} for s in 'LR'},
              'calc':{s:{'n':len(v),'mean':round(float(np.mean(v)),3),'sd':round(float(np.std(v,ddof=1)),3),'sem':round(float(np.std(v,ddof=1)/math.sqrt(len(v))),3)} for s,v in (('L',a),('R',b))},
              'px_per_unit':round(d['px_per_unit'],2),'tick_resid':round(d['tick_resid'],4)}
g=readpgm(os.path.join(W,'panel_d.pgm')).astype(float); dk=255-g
x0,x1=36,1472; lw=(x1-x0)/20
STR={'UBR5':(40,132),'MOAP-1':(166,246),'Cdh1':(281,361),'Dyrk2':(395,470),'Hsp70':(497,598)}
def lane(i,frac):
    c=x0+lw*(i+.5); return int(c-lw*frac/2),int(c+lw*frac/2)
def band(k,i,frac,bgp):
    a,b=lane(i,frac); s=dk[STR[k][0]:STR[k][1],a:b]; prof=s.mean(1); bg=np.percentile(prof,bgp)
    return float(np.clip(prof-bg,0,None).sum()), float(s.max())
def cbb(frac): return np.array([dk[628:1353,lane(i,frac)[0]:lane(i,frac)[1]].mean() for i in range(20)])
def norm(k,frac=0.76,bgp=20,by='CBB'):
    v=np.array([band(k,i,frac,bgp)[0] for i in range(20)])
    if by=='CBB': v=v/cbb(frac)
    elif by=='Hsp70': v=v/np.array([band('Hsp70',i,frac,bgp)[0] for i in range(20)])
    return v/v.mean()
lanes={}
for k in ['UBR5','Dyrk2','Cdh1','MOAP-1']:
    n=norm(k); t,p=ttest(n[:11],n[11:])
    lanes[k]={'norm':[round(float(x),3) for x in n],'raw':[round(band(k,i,0.76,20)[0]) for i in range(20)],
              'peak':[round(band(k,i,0.76,20)[1]) for i in range(20)],'all20_p':round(float(p),4)}
sens=[]
for by in ['CBB','Hsp70','none']:
    for frac in [0.5,0.76,0.9]:
        for bgp in [10,20,40]:
            row={'normaliser':by,'lane_width':frac,'background_pct':bgp}
            for k in ['UBR5','Dyrk2','Cdh1','MOAP-1']:
                n=norm(k,frac,bgp,by); row[k]=round(float(ttest(n[:11],n[11:])[1]),4)
            sens.append(row)
u=[r['UBR5'] for r in sens]
print('UBR5 all-20 p across %d settings: min %.4f median %.4f max %.4f; below 0.05 in %d'%(len(u),min(u),float(np.median(u)),max(u),sum(x<.05 for x in u)))
for k in ['Dyrk2','Cdh1','MOAP-1']:
    v=[r[k] for r in sens]; print(k,'min %.4f median %.4f max %.4f; below 0.05 in %d of %d'%(min(v),float(np.median(v)),max(v),sum(x<.05 for x in v),len(v)))
data={'plots':plots,'lanes':lanes,'cbb':[round(float(x),1) for x in cbb(0.76)],'sensitivity':sens,
      'groups':{'responsive':list(range(1,12)),'resistant':list(range(12,21))}}
json.dump(data,open(sys.argv[2],'w'),indent=1)
print('wrote',sys.argv[2])
for k,v in plots.items(): print(k,'published',v['published_p'],'recomputed',v['recomputed_p'],'n',v['calc']['L']['n'],v['calc']['R']['n'],'| all-20 densitometry p',lanes[k]['all20_p'])
