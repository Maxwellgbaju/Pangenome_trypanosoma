import sys,re
def read(p):
    n=None;b=[]
    for l in open(p):
        if l.startswith('>'):
            if n: yield n,''.join(b).upper()
            n=l[1:].split()[0];b=[]
        else: b.append(l.strip())
    if n: yield n,''.join(b).upper()
for a in sys.argv[1:]:
    name,fa=a.split('=')
    S=[x for x in read(fa) if len(x[1])>=1000000]
    t=0
    for n,s in S:
        t+=bool(re.search(r'(?:CCCTAA){5,}',s[:20000]))+bool(re.search(r'(?:TTAGGG){5,}',s[-20000:]))
    print(f'{name}\tseqs>=1Mb={len(S)}\tends={2*len(S)}\ttandem5={t}')
