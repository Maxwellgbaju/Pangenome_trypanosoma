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
    S=sorted(read(fa),key=lambda x:-len(x[1]))[:11]
    A=Bt=0;det=[]
    for n,s in S:
        for side,w,mo,ta in (('L',s[:20000],'CCCTAA',r'(?:CCCTAA){5,}'),('R',s[-20000:],'TTAGGG',r'(?:TTAGGG){5,}')):
            a_=len(re.findall(mo,w))>=5; b_=bool(re.search(ta,w))
            A+=a_;Bt+=b_
            if b_: det.append(n+side)
    print(f'{name}\tends=22\tany5={A}\ttandem5={Bt}\t'+','.join(det))
