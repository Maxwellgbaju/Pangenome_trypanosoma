#!/bin/bash
cd /shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD/02_qc_busco

for genome in TREU927 DAL972 IVM-t1; do
  echo "=== $genome ==="
  summary=$(find busco_${genome} -name "short_summary*.txt" 2>/dev/null | head -1)
  if [ -z "$summary" ]; then
    echo "  BUSCO short_summary not found -- may need to locate under a different path"
    continue
  fi
  grep -E "C:|Complete BUSCOs|Complete and single-copy|Complete and duplicated" "$summary"
  echo ""
done
