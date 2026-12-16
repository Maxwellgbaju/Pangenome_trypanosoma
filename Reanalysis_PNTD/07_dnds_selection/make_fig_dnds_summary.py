import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import binomtest
import math

total_genes = 5614
raw_sig = 344
fdr_sig = 253
null_prop = 0.05
expected_by_chance = total_genes * null_prop

result = binomtest(raw_sig, total_genes, null_prop, alternative='greater')
p_value = result.pvalue

se = math.sqrt(null_prop * (1-null_prop) / total_genes)
ci_lower = (null_prop - 1.96*se) * total_genes
ci_upper = (null_prop + 1.96*se) * total_genes
ci_halfwidth = ci_upper - expected_by_chance

categories = ["Expected by\nchance alone\n(5% of tests)", "Raw significant\n(p<0.05,\nuncorrected)", "FDR-corrected\nsignificant\n(q<0.05)"]
values = [expected_by_chance, raw_sig, fdr_sig]
colors = ["#999999", "#E08214", "#2166AC"]

fig, ax = plt.subplots(figsize=(8.5, 6))
bars = ax.bar(categories, values, color=colors, edgecolor="black", linewidth=0.8, width=0.55, zorder=3)

ax.errorbar(0, expected_by_chance, yerr=ci_halfwidth, fmt='none', ecolor='black',
            elinewidth=1.5, capsize=6, zorder=4)

for i, (bar, val) in enumerate(zip(bars, values)):
    pct = 100 * val / total_genes
    ax.text(bar.get_x() + bar.get_width()/2, val + 14, f"{int(round(val))}\n({pct:.1f}%)",
            ha='center', fontsize=10, fontweight='bold')

y_bracket = max(values) * 1.12
ax.plot([0, 0, 1, 1], [expected_by_chance+25, y_bracket, y_bracket, raw_sig+25],
        color='black', linewidth=1.2, zorder=2)
sig_label = "***" if p_value < 0.001 else ("**" if p_value < 0.01 else "*")
ax.text(0.5, y_bracket + 8, f"{sig_label}\n(binomial test,\np = {p_value:.2e})",
        ha='center', fontsize=9, fontweight='bold')

ax.set_ylabel("Number of genes (of 5,614 tested)", fontsize=11)
ax.set_title("Codon-based selection analysis (M1a vs. M2a likelihood-ratio test)\nRaw vs. FDR-corrected significant orthologs",
              fontsize=12, fontweight='bold')
ax.set_ylim(0, max(values)*1.45)

plt.tight_layout()
plt.savefig("Fig_dNdS_Selection_Summary.png", dpi=300, bbox_inches="tight")
plt.savefig("Fig_dNdS_Selection_Summary.eps", format="eps", bbox_inches="tight")
print(f"Binomial test p-value: {p_value:.4e}")
print("Figure saved with statistical annotation.")
