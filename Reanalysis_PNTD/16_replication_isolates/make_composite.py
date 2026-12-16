from PIL import Image, ImageDraw, ImageFont
import shutil
a = Image.open("figures/FigA_loci_heatmap.png").convert("RGB")
c = Image.open("figures/FigC_chr7_profile.png").convert("RGB")
W = max(a.width, c.width)
rs = lambda im: im.resize((W, int(im.height * W / im.width)), Image.LANCZOS)
a, c = rs(a), rs(c)
pad = 160
canvas = Image.new("RGB", (W, a.height + c.height + 2 * pad), "white")
canvas.paste(a, (0, pad)); canvas.paste(c, (0, a.height + 2 * pad))
d = ImageDraw.Draw(canvas)
try: f = ImageFont.truetype("DejaVuSans-Bold.ttf", 110)
except Exception: f = ImageFont.load_default()
d.text((20, 10), "A", fill="black", font=f); d.text((20, a.height + pad + 10), "B", fill="black", font=f)
canvas.save("figures/Fig3_composite.png", dpi=(300, 300)); canvas.save("figures/Fig3_composite.pdf", resolution=300)
shutil.copy("figures/FigB_absence_classes.png", "figures/Fig4_genomewide.png")
shutil.copy("figures/FigB_absence_classes.eps", "figures/Fig4_genomewide.eps")
print("Wrote figures/Fig3_composite.png/.pdf and figures/Fig4_genomewide.png/.eps", canvas.size)
