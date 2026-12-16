final_calls = {
    "XP_827710.1": ("Tb09.244.2270", "NO_HIT_ANYWHERE", "TRUE_DELETION", "high"),
    "XP_827716.1": ("Tb09.244.2190", "NO_HIT_ANYWHERE", "TRUE_DELETION", "high"),
    "XP_845254.1": ("Tb927.6.1320",  "NO_HIT_ANYWHERE", "TRUE_DELETION", "high"),
    "XP_846369.1": ("Tb927.7.7490",  "NO_HIT_ANYWHERE", "TRUE_DELETION", "high"),
    "XP_846371.1": ("Tb927.7.7510",  "NO_HIT_ANYWHERE", "TRUE_DELETION", "high"),
    "XP_846888.1": ("Tb927.8.500",   "NO_HIT_ANYWHERE", "TRUE_DELETION", "high"),
    "XP_846889.1": ("Tb927.8.510",   "NO_HIT_ANYWHERE", "TRUE_DELETION", "high"),
    "XP_846890.1": ("Tb927.8.520",   "NO_HIT_ANYWHERE", "TRUE_DELETION", "high"),
    "XP_827133.1": ("Tb09.v1.0480",  "DIVERGED_PARALOG_ONLY (44%)", "TRUE_DELETION", "moderate"),
    "XP_827136.1": ("Tb09.v1.0510",  "DIVERGED_PARALOG_ONLY (49%)", "TRUE_DELETION", "moderate"),
    "XP_827139.1": ("Tb09.v1.0540",  "DIVERGED_PARALOG_ONLY (49%)", "TRUE_DELETION", "moderate"),
    "XP_844476.1": ("Tb927.4.3260",  "DIVERGED_PARALOG_ONLY (55%)", "TRUE_DELETION", "moderate"),
    "XP_846886.1": ("Tb927.8.480",   "DIVERGED_PARALOG_ONLY (57%)", "TRUE_DELETION", "moderate"),
    "XP_846887.1": ("Tb927.8.490",   "DIVERGED_PARALOG_ONLY (46%)", "TRUE_DELETION", "moderate"),
    "XP_846367.1": ("Tb927.7.7470",  "DIVERGED_PARALOG_ONLY (67%, fs)", "TRUE_DELETION", "moderate"),
    "XP_844160.1": ("Tb927.3.5700",  "PARALOG_FAMILY (75% x4, all fs=3)", "TRUE_DELETION", "moderate"),
    "XP_827706.1": ("Tb09.244.2330", "WEAK_UNPLACED (54%, scaffold)", "INCONCLUSIVE", "low"),
    "XP_846372.1": ("Tb927.7.7520",  "TRANSLOCATED (86%, CM010675.1, non-syntenic)", "RELOCATED_NOT_DELETED", "high"),
    "XP_846373.1": ("Tb927.7.7530",  "TRANSLOCATED (86%, CM010675.1, non-syntenic)", "RELOCATED_NOT_DELETED", "high"),
    "XP_827757.1": ("Tb09.244.0810", "INTACT_ELSEWHERE (98%, CM010681.1, clean stop)", "RELOCATED_NOT_DELETED", "high"),
}

print(f"{'Locus':<16}{'Synteny evidence':<45}{'Final call':<25}Confidence")
print("-"*100)
from collections import Counter
counts = Counter()
for xp, (locus, evidence, call, conf) in final_calls.items():
    print(f"{locus:<16}{evidence:<45}{call:<25}{conf}")
    counts[call] += 1

print(f"\n=== FINAL SUMMARY (n=20) ===")
for call, n in counts.items():
    print(f"  {call}: {n}")
