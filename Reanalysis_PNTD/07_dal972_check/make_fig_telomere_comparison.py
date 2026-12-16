import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

lineages = ["DAL972\n(n=298 candidates)", "IVM-t1\n(n=20 confirmed loci)"]
observed = [475447, 403181]
null = [664841, 718310]
ratios = [0.715, 0.561]
p_values = ["<0.001", "<0.001"]

x = np.arange(len(lineages))
width = 0.35

fig, ax = plt.subplots(figsize=(8.5, 6))
bars1 = ax.bar(x - width/2, [o/1000 for o in observed], width, label="Observed mean distance from telomere",
                color="#2166AC", edgecolor="black", linewidth=0.7)
bars2 = ax.bar(x + width/2, [n/1000 for n in null], width, label="Null (random) expected distance",
                color="#999999", edgecolor="black", linewidth=0.7)

for i, (bar1, bar2) in enumerate(zip(bars1, bars2)):
    ax.text(bar1.get_x()+bar1.get_width()/2, bar1.get_height()+15, f"{observed[i]/1000:.0f} kb",
            ha='center', fontsize=9, fontweight='bold')
    ax.text(bar2.get_x()+bar2.get_width()/2, bar2.get_height()+15, f"{null[i]/1000:.0f} kb",
            ha='center', fontsize=9, fontweight='bold')
    y_top = max(bar1.get_height(), bar2.get_height()) + 60
    ax.plot([bar1.get_x()+bar1.get_width()/2, bar1.get_x()+bar1.get_width()/2, bar2.get_x()+bar2.get_width()/2, bar2.get_x()+bar2.get_width()/2],
            [bar1.get_height()+30, y_top, y_top, bar2.get_height()+30], color='black', linewidth=1)
    ax.text(x[i], y_top+15, f"ratio={ratios[i]}\np{p_values[i]}", ha='center', fontsize=9, fontweight='bold')

ax.set_xticks(x)
ax.set_xticklabels(lineages, fontsize=10)
ax.set_ylabel("Mean distance from nearest chromosome end (kb)", fontsize=11)
ax.set_title("Both DAL972 and IVM-t1 structural-change candidates show\nsignificant telomere-proximal enrichment relative to chance",
              fontsize=12, fontweight='bold')
ax.legend(fontsize=9, loc='upper right')
ax.set_ylim(0, max(null)/1000 * 1.3)

plt.tight_layout()
plt.savefig("Fig_Telomere_Proximity_Comparison.png", dpi=300, bbox_inches="tight")
plt.savefig("Fig_Telomere_Proximity_Comparison.eps", format="eps", bbox_inches="tight")
print("Figure saved.")
