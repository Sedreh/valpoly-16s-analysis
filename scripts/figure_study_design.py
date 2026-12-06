import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import sys

N_CONTROLS = 46   # set to an integer once verified from the run sheet / phyloseq
plt.rcParams.update({"font.family": "Liberation Sans", "pdf.fonttype": 42, "svg.fonttype": "none"})

W, H = 174, 175  # mm
fig = plt.figure(figsize=(W/25.4, H/25.4))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

NAVY = "#1F3B5C"; POS = "#DCE7F3"; POS2 = "#EEF3FA"; NEG = "#E6E6E6"; EDGE = "#3A4A5C"; GREY = "#555555"
LW = 0.7

def box(x, y, w, h, title, sub=None, fc="white", ec=EDGE, tc="black", ts=9, ss=8.5, lw=LW, dashed=False):
    p = FancyBboxPatch((x-w/2, y-h/2), w, h, boxstyle="round,pad=0,rounding_size=1.2",
                       fc=fc, ec=ec, lw=lw, ls=(0, (3, 2)) if dashed else "-")
    ax.add_patch(p)
    if sub:
        nt = title.count("\n") + 1; ns = sub.count("\n") + 1
        lh = ss*0.42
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

c = [17, 51, 85, 119]; bw = 32

# Row 1: cohort + controls
y1, h1 = 160, 19
box(56, y1, 80, h1, "Normally sterile-site specimens\nwith ePCR/Sanger request, 2017–2022",
    "269 specimens from 197 patients")
ctrl_txt = ("n = " + str(N_CONTROLS)) if N_CONTROLS else "n = [to be confirmed]"
box(155, y1, 36, h1+2, "Technical\nnegative controls", "extraction and\nlibrary blanks\n" + ctrl_txt,
    fc="white", dashed=True, ts=8.5, ss=8)

# Row 2
y2, h2 = 133, 15
xpos = (c[0] + (c[1]+c[2])/2)/2
box(xpos, y2, 58, h2, "ePCR-positive", "185 specimens (135 patients)", fc=POS)
box(c[3], y2, bw, h2, "ePCR-negative", "84 specimens\n(69 patients)", fc=NEG)
ytop = y1 - h1/2
line([(56, ytop), (56, ytop-4), (xpos, ytop-4), (xpos, y2+h2/2)])
line([(56, ytop-4), (c[3], ytop-4), (c[3], y2+h2/2)])

# Row 3
y3, h3 = 108, 15
xmix = (c[1]+c[2])/2
box(c[0], y3, bw, h3, "Monomicrobial", "134 specimens\n(100 patients)", fc=POS)
box(xmix, y3, 58, h3, "Mixed/polymicrobial", "51 specimens (43 patients)", fc=POS)
yb = y2 - h2/2
line([(xpos, yb), (xpos, yb-3.5), (c[0], yb-3.5), (c[0], y3+h3/2)])
line([(xpos, yb-3.5), (xmix, yb-3.5), (xmix, y3+h3/2)])

# Row 4
y4, h4 = 81, 20
box(c[1], y4, bw, h4, "With reportable\nreference organism", "13 specimens\n(10 patients)", fc=POS2, ts=8.5)
box(c[2], y4, bw, h4, "Without reportable\nreference organism", "38 specimens\n(33 patients)", fc=POS2, ts=8.5)
yb = y3 - h3/2
line([(xmix, yb), (xmix, yb-3.5), (c[1], yb-3.5), (c[1], y4+h4/2)])
line([(xmix, yb-3.5), (c[2], yb-3.5), (c[2], y4+h4/2)])

# Sequencing band
yS, hS = 57, 12
p = FancyBboxPatch((3, yS-hS/2), W-6, hS, boxstyle="round,pad=0,rounding_size=1.2", fc=NAVY, ec=NAVY, lw=LW)
ax.add_patch(p)
ax.text(W/2, yS+2.4, "16S rRNA gene V3–V4 amplicon sequencing", ha="center", va="center",
        fontsize=9.5, weight="bold", color="white")
ax.text(W/2, yS-2.8, "Illumina MiSeq, 2 × 300 bp; zAMP (DADA2-based) processing", ha="center", va="center",
        fontsize=8.5, color="white")
st = yS + hS/2
line([(c[0], y3-h3/2), (c[0], st)])
line([(c[1], y4-h4/2), (c[1], st)])
line([(c[2], y4-h4/2), (c[2], st)])
line([(c[3], y2-h2/2), (c[3], st)])
line([(162, y1-(h1+2)/2), (162, st)], color=GREY)

# Retained row
yR, hR = 33, 16
ret = [("122/134 (91.0%)", "12 without reads"),
       ("13/13 (100%)", "0 without reads"),
       ("28/38 (73.7%)", "10 without reads"),
       ("44/84 (52.4%)", "40 without reads")]
for i, (a, b) in enumerate(ret):
    box(c[i], yR, bw, hR, "≥1 retained read\n" + a, b, ts=8.5, ss=8)
    line([(c[i], yS-hS/2), (c[i], yR+hR/2)])
box(155, yR, 36, hR, "Contamination\nassessment only", "not in\nanalysis set", ts=8.5, ss=8,
    dashed=True)
line([(162, yS-hS/2), (162, yR+hR/2)], color=GREY)

# Analysis set
yA, hA = 9, 13
box(68, yA, 112, hA, "Analysis set: 207/269 specimens (77.0%)",
    "ePCR-positive 163/185 (88.1%) · ePCR-negative 44/84 (52.4%)", fc=POS2, ts=9.5, ss=8.5)
yr = yR - hR/2
for i in range(4):
    line([(c[i], yr), (c[i], yr-3)], arrow=False)
line([(c[0], yr-3), (c[3], yr-3)], arrow=False)
line([(68, yr-3), (68, yA+hA/2)])

out = sys.argv[1]
for ext, kw in [("png", dict(dpi=600)), ("pdf", {}), ("svg", {}), ("tiff", dict(dpi=600, pil_kwargs={"compression": "tiff_lzw"}))]:
    fig.savefig(f"{out}.{ext}", facecolor="white", **kw)
