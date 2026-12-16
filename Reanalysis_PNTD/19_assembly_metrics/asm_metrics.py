import sys, re, gzip, os
MINGAP=int(os.environ.get('MINGAP','1'))
CHROM=int(os.environ.get('CHROM','1000000'))
END=20000; NMIN=5
def opn(p): return gzip.open(p,'rt') if p.endswith('.gz') else open(p)
def read(p):
    n=None;buf=[]
    with opn(p) as f:
        for l in f:
            if l.startswith('>'):
                if n is not None: yield n,''.join(buf).upper()
                n=l[1:].split()[0];buf=[]
            else: buf.append(l.strip())
    if n is not None: yield n,''.join(buf).upper()
def n50(L):
    L=sorted(L,reverse=True);t=sum(L);c=0
    for x in L:
        c+=x
        if c*2>=t: return x
    return 0
def gffcount(p):
    g=ps=0
    with opn(p) as f:
        for l in f:
            if l.startswith('#'): continue
            c=l.split('\t')
            if len(c)<9: continue
            if c[2]=='gene': g+=1
            elif c[2]=='pseudogene': ps+=1
    return g,ps
print('genome\tseqs\ttotal_Mb\tscaffold_N50_Mb\tcontig_N50_Mb\tgaps\tbases_outside_chrom_Mb\tchrom_seqs\ttel_ends\tgenes\tpseudogenes')
for a in sys.argv[1:]:
    parts=a.split('=')
    name,fa=parts[0],parts[1]; gff=parts[2] if len(parts)>2 else None
    S=[];C=[];gaps=0;out=0;nch=0;tel=0
    for n,s in read(fa):
        L=len(s);S.append(L)
        runs=[m for m in re.finditer(r'N+',s) if len(m.group())>=MINGAP]
        gaps+=len(runs);pos=0
        for m in runs:
            if m.start()>pos: C.append(m.start()-pos)
            pos=m.end()
        if L>pos: C.append(L-pos)
        if L>=CHROM:
            nch+=1
            if len(re.findall('CCCTAA',s[:END]))>=NMIN: tel+=1
            if len(re.findall('TTAGGG',s[-END:]))>=NMIN: tel+=1
        else: out+=L
    g=ps='NA'
    if gff and os.path.exists(gff): g,ps=gffcount(gff)
    print(f'{name}\t{len(S)}\t{sum(S)/1e6:.2f}\t{n50(S)/1e6:.2f}\t{n50(C)/1e6:.2f}\t{gaps}\t{out/1e6:.2f}\t{nch}\t{tel} of {2*nch}\t{g}\t{ps}')
