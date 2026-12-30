import h5py,numpy as np,os,re,sys,struct,glob
from multiprocessing import Pool
R='/usr/WS2/lsd/sungwoo/SU4_sdm/run_getflowobs/'; O='/p/lustre5/matsumoto5/finiteT_flow_tables_claude/'
TS=(1.0,1.4,2.0); NS=24**3
HD='''# {s}  (24^3x8, m={m}, beta={b}, start={c})
# source: {src}
# t is the time label of the source code (Grid flow with WilsonGaugeAction(3.0) at Nc=4): t_std = 0.75*t; T0 = (4/3)*[t^2 E]_std(t_std), plaquette form
# L = volume-averaged (1/Nc) tr P after flow; Q = clover charge, not rounded
# traj''' + ''.join(f'  ReL({t})  ImL({t})  Q({t})  T0({t})' for t in TS)
def wr(s,src,rows):
    m='0.05' if s.endswith('0p0500') else '0.01'; q=re.search(r'_b(\d+p\d+)(c?)_',s)
    p=f'{O}m{"0p0500" if m=="0.05" else "0p0100"}/{s}.txt'
    with open(p,'x') as f:
        f.write(HD.format(s=s,m=m,b=q[1].replace('p','.'),c='c (cold)' if q[2] else 'h (no suffix; hot start inferred)',src=src)+'\n')
        for t in sorted(rows): f.write(f'{t:6d} '+' '.join('%.10g'%x for x in rows[t])+'\n')
def A(d):
    s=os.path.basename(d); rows={}; bad=[]
    for f in glob.glob(d+'/*.h5'):
        tr=int(os.path.basename(f)[len(s):-3])
        try:
            h=h5py.File(f); t=h['t'][:]; P=h['polyakov'][:]; Q=h['Q'][:]; T=h['T0'][:]; r=[]
            for x in TS:
                i=int(np.where(abs(t-x)<1e-6)[0][0]); r+=[P[i]['re'],P[i]['im'],Q[i],T[i]]
            rows[tr]=r
        except Exception as e: bad.append((tr,repr(e)[:60]))
    wr(s,d+'/*.h5',rows); return s,rows,dict(bad=bad)
NUM=r'(-?[\d.]+(?:e[-+]?\d+)?|-?nan)'
RE=[(re.compile(r'charge\s+: (100|140|200)  '+NUM),'Q'),(re.compile(r'Polyakov loop\s+: (100|140|200)  \('+NUM+','+NUM+r'\)'),'L'),(re.compile(r'\(plaq\) : (100|140|200)  \S+  '+NUM),'T')]
def B(d):
    s=os.path.basename(d); D={}; dup=0; dif=0.
    for f in glob.glob(d+'/out.*'):
        cur=None
        for l in open(f,errors='replace'):
            if l.startswith('read '): cur=int(l.rsplit('.',1)[1]); tmp={}
            elif cur is not None and 'WilsonFlow' in l:
                for r,k in RE:
                    m=r.search(l)
                    if m:
                        tmp[k,int(m[1])]=[float(x) for x in m.groups()[1:]]
                        if len(tmp)==9:
                            row=[]
                            for n in(100,140,200): row+=tmp['L',n]+tmp['Q',n]+tmp['T',n]
                            if cur in D: dup+=1; dif=max(dif,max(abs(a-b) for a,b in zip(D[cur],row)))
                            D[cur]=row
    nb=0;mx=0.;only=[]
    for f in glob.glob(d+'/*flow_polyakov_re*.bin'):
        tr=int(re.search(r'_re(\d+)\.bin',f)[1]); g=f.replace('_re%d'%tr,'_im%d'%tr)
        if os.path.getsize(f)<8 or not os.path.exists(g): continue
        L=[struct.unpack('<d',open(x,'rb').read()[-8:])[0] for x in(f,g)]; nb+=1
        if tr in D: mx=max(mx,abs(L[0]-D[tr][8]),abs(L[1]-D[tr][9]))
        else: only.append(tr); D[tr]=[np.nan]*8+L+[np.nan]*2
    wr(s,d+'/out.* (all columns); L(2.0) cross-checked against flow_polyakov_{re,im}*.bin',D)
    return s,D,dict(bins=nb,maxdiff_bin_log=mx,bin_without_log=len(only),dup=dup,dupdiff=dif)
def jk(x,f,nb=20):
    n=len(x); k=np.array_split(np.arange(n),min(nb,n)); v=np.array([f(np.delete(x,i,0)) for i in k]); return f(x),np.sqrt((len(k)-1)*np.var(v))
if __name__=='__main__':
    os.mkdir(O); os.mkdir(O+'m0p0500'); os.mkdir(O+'m0p0100')
    a=sorted(glob.glob(R+'m0p0500/conf*')); b=sorted(glob.glob(R+'old/m0p0100/conf*'))
    with Pool(4) as p: res=p.map(A,a,1)+p.map(B,b,1)
    out=['| m | beta | start | N | traj | <|L|>(1.4) | chi_L(1.4) | <Q_r^2>(1.4) | <Q_r^2>(2.0) | <Q^2> raw (2.0) | mean|Q-round|(2.0) |','|---|---|---|---|---|---|---|---|---|---|---|']
    for s,D,info in res:
        t=np.array(sorted(D)); X=np.array([D[i] for i in t],float); ok=~np.isnan(X[:,6]); X=X[ok]; t2=t[ok]
        L=np.hypot(X[:,4],X[:,5]); l=jk(L,np.mean); c=jk(L,lambda x:NS*(np.mean(x**2)-np.mean(x)**2)); q=[jk(z,lambda x:np.mean(x**2)) for z in(np.rint(X[:,6]),np.rint(X[:,10]),X[:,10])]
        m=re.search(r'_b(\d+p\d+)(c?)_m(\S+)',s)
        out.append(f"| {m[3][:4].replace('p','.')} | {m[1].replace('p','.')} | {m[2] or 'h'} | {len(t2)} | {t2[0]}-{t2[-1]} | {l[0]:.4f}({l[1]:.4f}) | {c[0]:.2f}({c[1]:.2f}) | {q[0][0]:.2f}({q[0][1]:.2f}) | {q[1][0]:.2f}({q[1][1]:.2f}) | {q[2][0]:.2f}({q[2][1]:.2f}) | {np.abs(X[:,10]-np.rint(X[:,10])).mean():.3f} |")
        print(s,len(D),'spacing',np.unique(np.diff(t2))[:5],info)
    open(O+'summary.md','x').write('\n'.join(out)+'\n'); print('\n'.join(out))
