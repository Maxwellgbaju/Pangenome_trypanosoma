import os
RE = '/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD'
p = RE + '/scripts_revision_dec2026/final14.py'
print('=== final14.py ===')
k = 0
for line in open(p, errors='ignore'):
    k += 1
    if line.strip() and k <= 220:
        print(k, line.rstrip()[:170])
print('=== gc_final_checks.py (simulation lines) ===')
k = 0
shown = 0
for line in open(RE + '/scripts_revision_dec2026/gc_final_checks.py', errors='ignore'):
    k += 1
    low = line.lower()
    if any(s in low for s in ('sim', 'minimap2', 'mappab', 'wgsim', 'mapq', 'n_reads', 'read_len')) and shown < 60:
        print(k, line.rstrip()[:170])
        shown += 1
print('=== mappability read-simulation script candidates ===')
SKIP = ('bam', 'fastq', 'reads', 'sra', 'tmp', 'work', 'scratch', 'zenodo', 'github')
def walk(d, depth):
    try:
        names = sorted(os.listdir(d))
    except OSError:
        return
    for n in names:
        q = d + '/' + n
        if os.path.isdir(q):
            if depth < 2 and not any(s in n.lower() for s in SKIP):
                walk(q, depth + 1)
        elif n.endswith(('.py', '.sh')) and os.path.getsize(q) < 200000:
            t = open(q, errors='ignore').read()
            if 'sim_reads' in t or 'wgsim' in t.lower() or ('521491' in t) or ('521,491' in t):
                print(' ', q[len(RE) + 1:], os.path.getsize(q))
walk(RE, 0)
