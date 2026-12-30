import sys,os,glob,re,shutil,tempfile; S=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,S)
import tab,numpy as np
from multiprocessing import Pool
F='/p/lustre5/matsumoto5/finiteT_flow_tables_claude/'; NS=24**3
def tau(t,x):
    d=np.diff(t); g=int(np.gcd.reduce(d)); u,c=np.unique(d,return_counts=True); dt=int(u[c.argmax()])
    y=np.full((t[-1]-t[0])//g+1,np.nan); y[(t-t[0])//g]=x-x.mean(); v=np.nanmean(y*y)
    if v==0: return np.nan,dt
    s=.5; st=dt//g
    for k in range(1,len(y)//st//2):
        p=y[:-k*st]*y[k*st:]
        if np.isfinite(p).sum()<5: break
        s+=np.nanmean(p)/v
        if k>=5*max(s,.5): break
    return max(s,.5)*dt,dt
def jk(t,X,f,bl):
    b=np.unique((t-t[0])//bl,return_inverse=True)[1]; n=b.max()+1
    # merge a short last block
    if n>2 and (b==n-1).sum()<0.5*len(t)/n: b[b==n-1]=n-2; n-=1
    if n<3: return f(X),np.nan,n
    v=np.array([f(X[b!=i]) for i in range(n)]); return f(X),np.sqrt((n-1)*np.var(v)),n
fL=lambda x:np.mean(x[:,0]); fc=lambda x:NS*np.var(x[:,0]); fr=lambda x:np.mean(np.rint(x[:,1])**2); fq=lambda x:np.mean(x[:,2]**2)
def p(r,n=2): return f'{r[0]:.{n}f}({r[1]:.{n}f})' if np.isfinite(r[1]) else f'{r[0]:.{n}f}(-)'
def nsig(a,b): 
    e=np.hypot(a[1],b[1]); return f'{(b[0]-a[0])/e:+.1f}' if np.isfinite(e) and e>0 else '-'
if __name__=='__main__':
    tab.O=tempfile.mkdtemp()+'/'; os.mkdir(tab.O+'m0p0500')
    src=sorted(glob.glob(tab.R+'old/m0p0500/conf*'))
    with Pool(4) as P: res=P.map(tab.B,src,1)
    for s,D,i in res: print(s,len(D),i)
    shutil.copytree(tab.O+'m0p0500',F+'m0p0500_full')
    main=['| m | beta | start | N | traj | dt | tau_L | tau_Q | block | nblk | <abs L>(1.4) | chi_L(1.4) | <Q_r^2>(1.4) | raw <Q^2>(2.0) |','|'+'---|'*14]
    half=['| m | beta | start | <abs L> 1st | <abs L> 2nd | diff/sigma | raw <Q^2> 1st | raw <Q^2> 2nd | diff/sigma |','|'+'---|'*9]
    for d in('m0p0500_full','m0p0100'):
        for f in sorted(glob.glob(F+d+'/*.txt')):
            A=np.loadtxt(f); A=A[~np.isnan(A[:,7])]; t=A[:,0].astype(int); q=re.search(r'_b(\d+p\d+)(c?)_m(\d+p\d\d)',f); key=f"| {q[3].replace('p','.')} | {float(q[1].replace('p','.')):.2f} | {q[2] or 'h'} "
            X=np.c_[np.hypot(A[:,5],A[:,6]),A[:,7],A[:,11]]
            tL,dt=tau(t,X[:,0]); tQ,_=tau(t,X[:,2]); m=np.nanmax([tL,tQ]); span=t[-1]-t[0]+dt; bl=int(np.ceil(max(4*m,span/40)/dt)*dt)
            r=[jk(t,X,g,bl) for g in(fL,fc,fr,fq)]; n=r[0][2]
            main.append(key+f"| {len(t)} | {t[0]}-{t[-1]} | {dt} | {tL:.0f} | {tQ:.0f} | {bl} | {n}{'*' if n<10 else ''} | {p(r[0],4)} | {p(r[1])} | {p(r[2])} | {p(r[3])} |")
            h=len(t)//2; a=[jk(t[:h],X[:h],g,bl) for g in(fL,fq)]; b=[jk(t[h:],X[h:],g,bl) for g in(fL,fq)]
            half.append(key+f"| {p(a[0],4)} | {p(b[0],4)} | {nsig(a[0],b[0])} | {p(a[1])} | {p(b[1])} | {nsig(a[1],b[1])} |")
    txt='tau_int, dt, block in trajectories; windowed sum, W>=5 tau; block=max(4*max(tau_L,tau_Q), span/40); * = fewer than 10 blocks. L at label t=1.4, Q tau from raw Q at t=2.0.\nN/2 split by config count; (-) = fewer than 3 blocks.\n\n'+'\n'.join(main)+'\n\n'+'\n'.join(half)+'\n'
    open(F+'summary_full.md','x').write(txt); print(txt)
