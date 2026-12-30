import re,os,collections,sys
d=sys.argv[1]; L=collections.defaultdict(set); G=collections.Counter()
for f in os.listdir(d):
    for l in open(os.path.join(d,f),errors='replace'):
        m=re.search(r'(conf_nc4nf1_\w+?)_lat\.(\d+)\s*$',l)
        if m: L[m[1]].add(int(m[2]))
        m=re.search(r'(conf_nc4nf1_\w+?)_rng\.(\d+)\s*$',l)
        if m: G[m[1]]+=1
def key(s):
    m=re.match(r'conf_nc4nf1_(\d+)_b(\d+p\d+)([a-z]*\d?)_m(\d+p\d+)',s); return (m[1],m[4],float(m[2].replace('p','.')),m[3])
for s in sorted(L,key=key):
    t=sorted(L[s]); st=collections.Counter(b-a for a,b in zip(t,t[1:]))
    v,m,b,c=key(s)
    print('|',v,'|',m,'|',b,'|',c or '(none)','|',len(t),'|',t[0],'|',t[-1],'|',' '.join(f'{k}x{n}' for k,n in st.most_common(4)),'|')
