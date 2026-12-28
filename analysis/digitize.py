"""Step 2: read the plotted points off one Fig. 5e scatter plot.

usage: digitize.py <path prefix of a .pgm crop> <y tick labels, top to bottom>

How it works: threshold dark pixels, find the y axis and its tick marks, fit pixel row -> value,
erode away thin lines so only the markers survive, take each surviving blob's centroid as a point,
and also read the drawn mean and error-bar lines as an independent check.
"""
import sys, math, json
import numpy as np
def readpgm(fn):
    b=open(fn,'rb').read()
    parts=b.split(None,4)
    assert parts[0]==b'P5'
    w,h=int(parts[1]),int(parts[2]); data=parts[4] if False else b[len(b)-w*h:]
    return np.frombuffer(data,dtype=np.uint8).reshape(h,w)
def erode(m,r):
    out=m.copy()
    for dy in range(-r,r+1):
        for dx in range(-r,r+1):
            if dx*dx+dy*dy<=r*r:
                out&=np.roll(np.roll(m,dy,0),dx,1)
    return out
def comps(m):
    h,w=m.shape; seen=np.zeros_like(m); res=[]
    for y,x in zip(*np.nonzero(m)):
        if seen[y,x]: continue
        st=[(y,x)]; seen[y,x]=1; pts=[]
        while st:
            a,b=st.pop(); pts.append((a,b))
            for da,db in((1,0),(-1,0),(0,1),(0,-1)):
                c,d=a+da,b+db
                if 0<=c<h and 0<=d<w and m[c,d] and not seen[c,d]:
                    seen[c,d]=1; st.append((c,d))
        p=np.array(pts); res.append((p[:,0].mean(),p[:,1].mean(),len(p),p[:,0].min(),p[:,0].max(),p[:,1].min(),p[:,1].max()))
    return res
def tcdf_p(t,df):
    # two-sided p by numeric integration of t pdf
    c=math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2))/math.sqrt(df*math.pi)
    xs=np.linspace(0,abs(t),200001); ys=c*(1+xs*xs/df)**(-(df+1)/2)
    return 1-2*np.trapezoid(ys,xs) if hasattr(np,'trapezoid') else 1-2*np.trapz(ys,xs)
def ttest(a,b):
    a=np.array(a);b=np.array(b);n1,n2=len(a),len(b)
    sp=((n1-1)*a.var(ddof=1)+(n2-1)*b.var(ddof=1))/(n1+n2-2)
    t=(a.mean()-b.mean())/math.sqrt(sp*(1/n1+1/n2)); return t,tcdf_p(t,n1+n2-2)
def welch(a,b):
    a=np.array(a);b=np.array(b);v1=a.var(ddof=1)/len(a);v2=b.var(ddof=1)/len(b)
    t=(a.mean()-b.mean())/math.sqrt(v1+v2); df=(v1+v2)**2/(v1**2/(len(a)-1)+v2**2/(len(b)-1)); return t,tcdf_p(t,df)
if __name__=='__main__':
    name=sys.argv[1]; ticks=[float(v) for v in sys.argv[2].split(',')]  # top to bottom labels
    g=readpgm(name+'.pgm'); dark=(g<110)
    h,w=dark.shape
    # vertical axis: leftmost column in x 40..140 with long dark run
    col=dark[:, :200].sum(0); ax=int(np.argmax(col)); 
    # x axis row: row with longest dark run
    row=dark.sum(1); xr=int(np.argmax(row))
    # ticks: rows where pixels left of axis are dark
    strip=dark[:, ax-14:ax-5].all(1) if ax>=14 else None
    ys=np.nonzero(strip)[0]; groups=[]
    for y in ys:
        if groups and y-groups[-1][-1]<=2: groups[-1].append(y)
        else: groups.append([y])
    tc=[np.mean(gp) for gp in groups]
    print(name,'axis x',ax,'xaxis row',xr,'tick rows',[round(t,1) for t in tc])
    tc=tc[:len(ticks)]
    A=np.polyfit(tc,ticks,1); resid=np.polyval(A,tc)-np.array(ticks)
    print(' px per unit',round(-1/A[0],2),'max tick resid',round(abs(resid).max(),4))
    # plot region only
    reg=dark.copy(); reg[:, :ax+8]=0; reg[xr-6:,:]=0; reg[:int(tc[0])-20,:]=0
    er=erode(reg,5)
    cs=[c for c in comps(er) if c[2]>=8]
    areas=sorted(c[2] for c in cs); med=np.median(areas)
    mid=(ax+w)/2
    out={'L':[],'R':[]}; pts_full=[]; hl_full=[]
    # x midpoint between groups: use gap
    xsall=sorted(c[1] for c in cs); gaps=[(xsall[i+1]-xsall[i],i) for i in range(len(xsall)-1)]; gp=max(gaps); split=(xsall[gp[1]]+xsall[gp[1]+1])/2
    for c in sorted(cs,key=lambda c:(c[1]>split,c[0])):
        val=np.polyval(A,c[0]); side='L' if c[1]<split else 'R'
        flag='' if c[2]<1.6*med else '  <-- large blob, maybe merged (area %d vs med %d, h=%d w=%d)'%(c[2],med,c[4]-c[3]+1,c[6]-c[5]+1)
        out[side].append(float(val)); pts_full.append({'side':side,'value':float(val),'x':float(c[1]),'area':int(c[2])}); print('  %s y=%.1f x=%.1f area=%d val=%.3f%s'%(side,c[0],c[1],c[2],val,flag))
    # mean / sd lines: long horizontal dark runs in plot region
    lines=[]
    for y in range(int(tc[0])-20,xr-8):
        r=reg[y]; 
        # longest run
        best=0;cur=0;st=0;bs=0
        for x in range(w):
            if r[x]:
                if cur==0: st=x
                cur+=1
                if cur>best: best=cur;bs=st
            else: cur=0
        if best>=90: lines.append((y,best,bs))
    grp=[]
    for y,b,s in lines:
        if grp and y-grp[-1][-1][0]<=2 and abs(s-grp[-1][-1][2])<40: grp[-1].append((y,b,s))
        else: grp.append([(y,b,s)])
    for gq in grp:
        yy=np.mean([q[0] for q in gq]); b=max(q[1] for q in gq); s=gq[0][2]
        print('  hline val=%.3f len=%d side=%s'%(np.polyval(A,yy),b,'L' if s+b/2<split else 'R')); hl_full.append({'value':float(np.polyval(A,yy)),'len':int(b),'side':'L' if s+b/2<split else 'R'})
    for k in 'LR':
        a=np.array(out[k]); print(' ',k,'n=%d mean=%.3f sd=%.3f sem=%.3f'%(len(a),a.mean(),a.std(ddof=1),a.std(ddof=1)/math.sqrt(len(a))))
    t,p=ttest(out['L'],out['R']); t2,p2=welch(out['L'],out['R'])
    print('  Student t=%.3f p=%.4f | Welch p=%.4f'%(t,p,p2))
    json.dump({'values':out,'points':pts_full,'hlines':hl_full,'px_per_unit':float(-1/A[0]),'tick_resid':float(abs(resid).max()),'split_x':float(split)},open(name+'_pts.json','w'))
