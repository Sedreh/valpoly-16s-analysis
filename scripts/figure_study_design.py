import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import sys

N_CONTROLS = None   # set to an integer once verified from the run sheet / phyloseq
plt.rcParams.update({"font.family": "Liberation Sans", "pdf.fonttype": 42, "svg.fonttype": "none"})

W, H = 174, 150  # mm
fig = plt.figure(figsize=(W/25.4, H/25.4))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

NAVY = "#1F3B5C"; POS = "#DCE7F3"; POS2 = "#EEF3FA"; NEG = "#E6E6E6"; EDGE = "#3A4A5C"; GREY = "#555555"
LW = 0.7

def box(x, y, w, h, title, sub=None, fc="white", ec=EDGE, tc="black", ts=7.5, ss=7, lw=LW, dashed=False):
    p = FancyBboxPatch((x-w/2, y-h/2), w, h, boxstyle="round,pad=0,rounding_size=1.2",
                       fc=fc, ec=ec, lw=lw, ls=(0, (3, 2)) if dashed else "-")
    ax.add_patch(p)
    if sub:
        nt = title.count("\n") + 1; ns = sub.count("\n") + 1
        lh = 3.0
        total = nt*lh*1.05 + ns*lh
        top = y + total/2
        ax.text(x, top, title, ha="center", va="top", fontsize=ts, weight="bold", color=tc, linespacing=1.1)
        ax.text(x, top - nt*lh*1.05 - 0.6, sub, ha="center", va="top", fontsize=ss, color=tc, linespacing=1.15)
    else:
        ax.text(x, y, title, ha="center", va="center", fontsize=ts, weight="bold", color=tc, linespacing=1.15)

def line(pts, arrow=True, color=EDGE):
    xs, ys = zip(*pts)
    ax.plot(xs[:-1] + (xs[-1],), ys[:-1] + (ys[-1],), color=color, lw=LW, solid_capstyle="butt",
            solid_joinstyle="miter")
    if arrow:
        ax.annotate("", xy=pts[-1], xytext=pts[-2],
                    arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.22", color=color, lw=LW, mutation_scale=10,
                                    shrinkA=0, shrinkB=0), annotation_clip=False)

c = [18, 54, 90, 126]; bw = 33

# Row 1: cohort + controls
y1, h1 = 138, 15
box(60, y1, 86, h1, "Normally sterile-site specimens with ePCR/Sanger request\n2017–2022",
    "269 specimens from 197 patients")
ctrl_txt = ("n = " + str(N_CONTROLS)) if N_CONTROLS else "n = [to be confirmed]"
box(158, y1, 28, h1+4, "Technical negative\ncontrols", "extraction and\nlibrary blanks\n" + ctrl_txt,
    fc="white", dashed=True, ts=7, ss=6.5)

# Row 2
y2, h2 = 114, 11
xpos = (c[0] + (c[1]+c[2])/2)/2
box(xpos, y2, 58, h2, "ePCR-positive", "185 specimens (135 patients)", fc=POS)
box(c[3], y2, bw, h2, "ePCR-negative", "84 specimens (69 patients)", fc=NEG)
ytop = y1 - h1/2
line([(60, ytop), (60, ytop-4), (xpos, ytop-4), (xpos, y2+h2/2)])
line([(60, ytop-4), (c[3], ytop-4), (c[3], y2+h2/2)])

# Row 3
y3, h3 = 92, 11
xmix = (c[1]+c[2])/2
box(c[0], y3, bw, h3, "Monomicrobial", "134 specimens (100 patients)", fc=POS, ss=6.5)
box(xmix, y3, 58, h3, "Mixed/polymicrobial", "51 specimens (43 patients)", fc=POS)
yb = y2 - h2/2
line([(xpos, yb), (xpos, yb-3.5), (c[0], yb-3.5), (c[0], y3+h3/2)])
line([(xpos, yb-3.5), (xmix, yb-3.5), (xmix, y3+h3/2)])

# Row 4
y4, h4 = 70, 13
box(c[1], y4, bw, h4, "With reportable\nreference organism", "13 specimens (10 patients)", fc=POS2, ss=6.5)
box(c[2], y4, bw, h4, "Without reportable\nreference organism", "38 specimens (33 patients)", fc=POS2, ss=6.5)
yb = y3 - h3/2
line([(xmix, yb), (xmix, yb-3.5), (c[1], yb-3.5), (c[1], y4+h4/2)])
line([(xmix, yb-3.5), (c[2], yb-3.5), (c[2], y4+h4/2)])

# Sequencing band
yS, hS = 50, 10
p = FancyBboxPatch((3, yS-hS/2), W-6, hS, boxstyle="round,pad=0,rounding_size=1.2", fc=NAVY, ec=NAVY, lw=LW)
ax.add_patch(p)
ax.text(W/2, yS+1.9, "16S rRNA gene V3–V4 amplicon sequencing", ha="center", va="center",
        fontsize=7.5, weight="bold", color="white")
ax.text(W/2, yS-2.2, "Illumina MiSeq, 2 × 300 bp; zAMP (DADA2-based) processing", ha="center", va="center",
        fontsize=7, color="white")
st = yS + hS/2
line([(c[0], y3-h3/2), (c[0], st)])
line([(c[1], y4-h4/2), (c[1], st)])
line([(c[2], y4-h4/2), (c[2], st)])
line([(c[3], y2-h2/2), (c[3], st)])
line([(164, y1-(h1+4)/2), (164, st)], color=GREY)

# Retained row
yR, hR = 30, 12
ret = [("122/134 (91.0%)", "12 without retained reads"),
       ("13/13 (100%)", "0 without retained reads"),
       ("28/38 (73.7%)", "10 without retained reads"),
       ("44/84 (52.4%)", "40 without retained reads")]
for i, (a, b) in enumerate(ret):
    box(c[i], yR, bw, hR, "≥1 retained read\n" + a, b, ts=7, ss=6.2)
    line([(c[i], yS-hS/2), (c[i], yR+hR/2)])
box(158, yR, 28, hR, "Contamination\nassessment only", "not in diagnostic\nanalysis set", ts=6.5, ss=6.2,
    dashed=True)
line([(164, yS-hS/2), (164, yR+hR/2)], color=GREY)

# Analysis set
yA, hA = 9, 9
box(72, yA, 100, hA, "Analysis set: 207/269 specimens (77.0%)",
    "ePCR-positive 163/185 (88.1%) · ePCR-negative 44/84 (52.4%)", fc=POS2, ts=7.5, ss=6.8)
yr = yR - hR/2
for i in range(4):
    line([(c[i], yr), (c[i], yr-3)], arrow=False)
line([(c[0], yr-3), (c[3], yr-3)], arrow=False)
line([(72, yr-3), (72, yA+hA/2)])

out = sys.argv[1]
for ext, kw in [("png", dict(dpi=600)), ("pdf", {}), ("svg", {}), ("tiff", dict(dpi=600, pil_kwargs={"compression": "tiff_lzw"}))]:
    fig.savefig(f"{out}.{ext}", facecolor="white", **kw)
