import h5py,numpy as np,os
Z='/usr/WS2/lsd/sungwoo/SU4_sdm/run_getflowobs_zeroT/'; W='/p/lustre5/matsumoto5/wflow_nc4nf1_2448_h5/'
np.set_printoptions(precision=6,suppress=True,linewidth=200)
V=24**3*48
for m,b in(('0p2000','10p990'),('0p3000','11p035')):
    print('#### m',m,'b',b)
    best={}
    for c in('','c'):
        d=f'{Z}m{m}/conf_nc4nf1_2448_b{b}{c}_m{m}/'; pre=f'conf_nc4nf1_2448_b{b}{c}_m{m}'
        tr=sorted(int(f[len(pre):-3]) for f in os.listdir(d) if f.startswith(pre) and f.endswith('.h5'))
        com=[t for t in tr if os.path.exists(f'{W}b{b}_m{m}/wflow.{t}.h5')]
        dp=[];r=[];dq=[]
        for t in com:
            a=h5py.File(f'{d}{pre}{t}.h5'); w=h5py.File(f'{W}b{b}_m{m}/wflow.{t}.h5')
            E=a['obs'].attrs['energy'] if 'energy' in a['obs'].attrs else a['obs/energy'][()]
            P=1-float(np.ravel(E)[0])/(6*V); dp.append(P-float(np.ravel(w.attrs['plaq0'])[0]))
            ta,T,Q=a['t'][:],a['T0'][:],a['Q'][:]; tw=w['t'][:]
            for i,x in enumerate(ta):
                j=np.where(abs(tw-.75*x)<1e-6)[0]
                if len(j): r.append(T[i]/w['t2E_plaq'][j[0]]*.75-1); dq.append(Q[i]-w['Q_clover'][j[0]])
        print('stream','c' if c else 'h','common',len(com),'max|dplaq|',np.abs(dp).max(),'max|T0/((4/3)t2E_plaq(.75t))-1|',np.abs(r).max(),'max|dQ(.75t)|',np.abs(dq).max(),'n',len(r))
    if m=='0p2000':
        d=f'{Z}m{m}/conf_nc4nf1_2448_b{b}_m{m}/'
        for t in com[:5]:
            a=h5py.File(f'{d}conf_nc4nf1_2448_b{b}_m{m}{t}.h5'); w=h5py.File(f'{W}b{b}_m{m}/wflow.{t}.h5')
            print('traj',t); [print(' A',k,a[k][:]) for k in('t','T0','Q')]; [print(' W',k,w[k][:]) for k in('t','t2E_plaq','t2E_clover','Q_clover','Q5Li')]
        print(dict(a['obs'].attrs))
