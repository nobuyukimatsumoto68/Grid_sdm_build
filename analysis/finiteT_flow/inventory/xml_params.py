import re,os,sys,collections
def g(t,k):
    m=re.search(r'<%s>\s*([^<\s]+)\s*</%s>'%(k,k),t); return m.group(1) if m else '-'
R=collections.defaultdict(collections.Counter)
for root in sys.argv[1:]:
    for dp,_,fs in os.walk(root):
        for f in fs:
            if not f.endswith('.xml') or 'base' in f: continue
            t=re.sub(r'<!--.*?-->','',open(os.path.join(dp,f),errors='replace').read(),flags=re.S)
            rel=os.path.relpath(dp,root).split('/')
            key=(root.split('matsumoto5/')[-1],rel[0])
            R[key][tuple(g(t,k) for k in('gauge_beta','mass','M5','Ls','b','c','saveInterval','trajL'))]+=1
for k in sorted(R):
    print(*k,' | '.join('%s x%d'%(','.join(v),n) for v,n in R[k].items()))
