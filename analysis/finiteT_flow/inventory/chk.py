import re,glob,collections
X={}
for f in glob.glob('tx_*.txt'):
    for l in open(f):
        m=re.match(r'(conf_nc4nf1_(\w+?)_b(\d+p\d+)\w*?_m(\d+p\d+)) (.*)',l)
        if not m: continue
        ps=re.findall(r'([\d.]+),([\d.]+),([\d.]+),(\d+),([\d.]+),([\d.]+) n=',m[5])
        for p in ps:
            if abs(float(p[0])-float(m[3].replace('p','.')))>1e-9 or abs(float(p[1])-float(m[4].replace('p','.')))>1e-9: print('NAME/XML MISMATCH',l[:150])
        if len(ps)>1: print('MIXED',l[:200])
        X.setdefault((m[1]),set()).update((p[2],p[3]) for p in ps)
C=[l.split() for l in open('counts.txt')]
miss=collections.Counter(); bad=[]; ms=collections.defaultdict(list)
for s,n,*_ in C:
    want='1.8' if s.startswith('M5_1.8') else None
    if n not in X: miss[s]+=1; ms[s].append(n)
    elif want and X[n]!={('1.8','16')}: bad.append((s,n,X[n]))
    elif not want and not s.endswith('2448') and X[n]!={('1.5','16')}: bad.append((s,n,X[n]))
print('streams per set',collections.Counter(c[0] for c in C)); print('no XML in fetched backups',miss); print('unexpected M5',bad[:20])
for s in ms:
    if 'M5' not in s: print(s,ms[s])
