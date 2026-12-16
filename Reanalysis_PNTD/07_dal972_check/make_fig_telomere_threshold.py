import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

near_data = [0.0078, 0.0093, 0.0000, 0.0000, 0.0006, 0.0276, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0053]
far_data  = [0.0302, 0.0045, 0.0249, 0.0153, 0.0004, 0.0259, 0.0073, 0.0059]

fig, ax = plt.subplots(figsize=(7.5, 6))

np.random.seed(1)
x_near = np.random.normal(0, 0.05, len(near_data))
x_far = np.random.normal(1, 0.05, len(far_data))

ax.scatter(x_near, near_data, s=90, color="#B22222", edgecolor="black", linewidth=0.6, zorder=3, label="Near-telomere (<250 kb)")
ax.scatter(x_far, far_data, s=90, color="#2166AC", edgecolor="black", linewidth=0.6, zorder=3, label="Far-from-telomere (\u2265250 kb)")

ax.plot([-0.2, 0.2], [np.mean(near_data)]*2, color="#B22222", linewidth=2.5, zorder=4)
ax.plot([0.8, 1.2], [np.mean(far_data)]*2, color="#2166AC", linewidth=2.5, zorder=4)

y_top = max(max(near_data), max(far_data)) * 1.25
ax.plot([0, 0, 1, 1], [max(near_data)+0.002, y_top, y_top, max(far_data)+0.002], color='black', linewidth=1)
ax.text(0.5, y_top+0.001, "Mann-Whitney U,\np = 0.010", ha='center', fontsize=10, fontweight='bold')

ax.set_xticks([0, 1])
ax.set_xticklabels(["Near-telomere\n(n=12)", "Far-from-telomere\n(n=8)"], fontsize=10)
ax.set_ylabel("Depth fraction (observed / genome-wide mean depth)\nLower = stronger depletion", fontsize=10)
ax.set_title("Telomere-proximal loci show significantly stronger depletion\nthan telomere-distal loci among the 20 confirmed structural-change loci",
              fontsize=11.5, fontweight='bold')
ax.legend(fontsize=9, loc='upper left')
ax.set_xlim(-0.5, 1.5)
ax.set_ylim(-0.003, y_top*1.15)

plt.tight_layout()
plt.savefig("Fig_Telomere_Threshold_Effect.png", dpi=300, bbox_inches="tight")
plt.savefig("Fig_Telomere_Threshold_Effect.eps", format="eps", bbox_inches="tight")
print("Figure saved.")
