import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.image as mpimg, shutil
img = mpimg.imread("figures/Fig3_composite.png")
h, w = img.shape[:2]
fig = plt.figure(figsize=(w / 300, h / 300), dpi=300)
ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(img); ax.axis("off")
fig.savefig("figures/Fig3_composite.pdf", dpi=300)
shutil.copy("figures/FigB_absence_classes.png", "figures/Fig4_genomewide.png")
shutil.copy("figures/FigB_absence_classes.eps", "figures/Fig4_genomewide.eps")
print("Done:", w, "x", h)
