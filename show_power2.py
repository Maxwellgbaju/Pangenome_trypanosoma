import os
RE = '/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD'
p = RE + '/08_rhs_dde_spatial/2l_power_analysis_FINAL.py'
print('=== 2l_power_analysis_FINAL.py ===')
k = 0
for line in open(p, errors='ignore'):
    k += 1
    if line.strip():
        print(k, line.rstrip())
print('=== files by content ===')
want = {'unit-level test (unit midpoint / clustering gap)': ('gap', 'unit'), 'read simulation (mappability)': ('sim_reads', 'wgsim', 'simulate')}
for d in ('scripts_revision_dec2026', '08_rhs_dde_spatial'):
    for n in sorted(os.listdir(RE + '/' + d)):
        if not n.endswith(('.py', '.sh')):
            continue
        t = open(RE + '/' + d + '/' + n, errors='ignore').read().lower()
        tags = []
        if 'clustering' in t and 'unit' in t:
            tags.append('unit-test')
        if 'sim_reads' in t or 'wgsim' in t or 'simulate' in t:
            tags.append('read-sim')
        if 'units' in t and 'leave' in t:
            tags.append('leave-one-unit-out')
        if tags:
            print(d + '/' + n, tags)
