sed -i 's#if IV7 in txt and "Target=" not in txt:#if "IVM-t1" in f and "Target=" not in txt[:200000]:#' /tmp/c7_orth.py
python3 /tmp/c7_orth.py 2>&1 | head -12
