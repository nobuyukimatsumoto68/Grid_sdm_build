import tarfile,re,sys,collections
def g(t,k):
    m=re.search(r'<%s>\s*([^<\s]+)\s*</%s>'%(k,k),t); return m[1] if m else '-'
R=collections.defaultdict(lambda:collections.defaultdict(list))
with tarfile.open(sys.argv[1],'r|gz') as T:
    for m in T:
        if not m.isfile() or not m.name.endswith('.xml') or 'base' in m.name.split('/')[-1]: continue
        q=re.search(r'(conf_nc4n\w+)/',m.name)
        t=re.sub(r'<!--.*?-->','',T.extractfile(m).read().decode(errors='replace'),flags=re.S)
        s=g(t,'StartTrajectory'); s=int(s) if s.isdigit() else -1
        nm=g(t,'config_prefix').replace('_lat','')
        R[q[1] if q else m.name][(g(t,'gauge_beta'),g(t,'mass'),g(t,'M5'),g(t,'Ls'),g(t,'b'),g(t,'c'))].append((s,g(t,'StartingType')))
for k in sorted(R):
    print(k,' || '.join('%s n=%d traj %d-%d'%(','.join(v),len(l),min(l)[0],max(l)[0]) for v,l in R[k].items()), 'start:',min((x for l in R[k].values() for x in l))[1])
