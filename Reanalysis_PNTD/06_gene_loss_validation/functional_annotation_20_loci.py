#!/usr/bin/env python3
import re

TREU_GFF = "../01_genomes_annotations/TREU927/TREU927.gff"

# Final classification from the consolidated synteny table (confirmed earlier)
final_calls = {
    "XP_844160.1": ("Tb927.3.5700", "TRUE_DELETION", "moderate"),
    "XP_844476.1": ("Tb927.4.3260", "TRUE_DELETION", "moderate"),
    "XP_845254.1": ("Tb927.6.1320", "TRUE_DELETION", "high"),
    "XP_846367.1": ("Tb927.7.7470", "TRUE_DELETION", "moderate"),
    "XP_846369.1": ("Tb927.7.7490", "TRUE_DELETION", "high"),
    "XP_846371.1": ("Tb927.7.7510", "TRUE_DELETION", "high"),
    "XP_846372.1": ("Tb927.7.7520", "RELOCATED_NOT_DELETED", "high"),
    "XP_846373.1": ("Tb927.7.7530", "RELOCATED_NOT_DELETED", "high"),
    "XP_846886.1": ("Tb927.8.480",  "TRUE_DELETION", "moderate"),
    "XP_846887.1": ("Tb927.8.490",  "TRUE_DELETION", "moderate"),
    "XP_846888.1": ("Tb927.8.500",  "TRUE_DELETION", "high"),
    "XP_846889.1": ("Tb927.8.510",  "TRUE_DELETION", "high"),
    "XP_846890.1": ("Tb927.8.520",  "TRUE_DELETION", "high"),
    "XP_827133.1": ("Tb09.v1.0480", "TRUE_DELETION", "moderate"),
    "XP_827136.1": ("Tb09.v1.0510", "TRUE_DELETION", "moderate"),
    "XP_827139.1": ("Tb09.v1.0540", "TRUE_DELETION", "moderate"),
    "XP_827706.1": ("Tb09.244.2330","INCONCLUSIVE", "low"),
    "XP_827710.1": ("Tb09.244.2270","TRUE_DELETION", "high"),
    "XP_827716.1": ("Tb09.244.2190","TRUE_DELETION", "high"),
    "XP_827757.1": ("Tb09.244.0810","RELOCATED_NOT_DELETED", "high"),
}

# Build protein_id -> product from CDS lines (product= field)
products = {}
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9 or cols[2] != "CDS": continue
        m_pid = re.search(r"protein_id=([^;]+)", cols[8])
        m_prod = re.search(r"product=([^;]+)", cols[8])
        if m_pid and m_prod:
            products[m_pid.group(1)] = m_prod.group(1).replace("%2C", ",")

print(f"{'Locus':<16}{'Final call':<25}{'Confidence':<12}Product annotation")
print("-"*110)
for xp, (locus, call, conf) in final_calls.items():
    prod = products.get(xp, "[not found in GFF]")
    print(f"{locus:<16}{call:<25}{conf:<12}{prod}")

# Simple thematic tally
print("\n=== Keyword scan across all 20 product annotations ===")
all_products = " | ".join(products.get(xp, "") for xp in final_calls)
keywords = ["hypothetical", "conserved", "surface", "glycoprotein", "kinase",
            "transporter", "retrotransposon", "RHS", "ingi", "flagellar",
            "membrane", "ribosomal", "transcription", "metabolic", "protease"]
for kw in keywords:
    n = all_products.lower().count(kw.lower())
    if n > 0:
        print(f"  '{kw}': {n} occurrence(s)")
