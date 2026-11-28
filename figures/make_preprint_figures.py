#!/usr/bin/env python3
"""Figures 1-3 of the preprint, drawn only from result tables (Q1 layout).

  Fig. 1  (a) karyogram of selenoprotein loci   analyses/integrate/table2_catalog_v2.tsv,
                                                 table_s1_all_predictions.tsv, genome .fai,
                                                 analyses/secmarker/trnasec_result.tsv
          (b) Sec/Cys status in four mammals     degu from table2_catalog_v2.tsv; human, mouse
                                                 and rat from Kryukov et al. 2003 (Science)
  Fig. 2  SECIS evidence                         analyses/secis/table_s3_secis_cmsearch.tsv
  Fig. 3  missense variants                      analyses/snp_analysis/table4_variants_v2.tsv,
                                                 analyses/rnaseq/table_rnaseq_ieb_variants.tsv
  Fig. 4  brain RNA-seq                          analyses/rnaseq/table_rnaseq_expression.tsv,
                                                 table_rnaseq_selenop_depth.tsv,
                                                 table_rnaseq_ieb_variants.tsv

Style and export: sci-writer sciplot kit (Nature double column, 183 mm; Arial; PDF with
TrueType fonts + 600-dpi PNG and TIFF) written to latex/figures/.

Run: <venv with matplotlib>/bin/python -I figures/make_preprint_figures.py
"""
import csv
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402,F401
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

sys.path.insert(0, os.path.expanduser(
    "~/Desktop/PAPERS/_plugins/sci-writer/skills/sci-figures/assets/py"))
import sciplot as sp  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
OUT = os.path.join(ROOT, "latex", "figures")
FAI = os.path.join(ROOT, "..", "DEGUS GENOME 2.0",
                   "assembly_final.sorted.headerRenamed.chrAssigned."
                   "contamFiltered.fasta.fai")

sp.setup("nature", out_dir=OUT)
INK, INK2, INK3, RULE, WASH = sp.INK, sp.INK2, sp.INK3, sp.RULE, sp.WASH
BLUE, ORANGE, TEAL, GREY = sp.CAT[0], sp.CAT[1], sp.CAT[2], sp.CAT[3]
BAR = "#E4E4E1"           # chromosome / protein body
MM = 1 / 25.4

CYS = {"Gpx5", "Gpx6", "Gpx7", "Gpx8"}
MACHINERY = {"Secisbp2", "Eefsec", "tRNA-Sec"}

# one style per entity class, used in every figure
STYLE = {
    "sec": dict(marker="o", face=BLUE, edge="white", label="Sec-encoding gene"),
    "unresolved": dict(marker="D", face="white", edge=INK,
                       label="Unresolved (Selenos)"),
    "cys": dict(marker="s", face=ORANGE, edge="white", label="Cys homolog"),
    "machinery": dict(marker="^", face=GREY, edge="white",
                      label="Sec machinery"),
    "retro": dict(marker="v", face=TEAL, edge="white",
                  label="Sec-labelled hit outside annotated genes"),
}


def tsv(path, skip_comments=False):
    lines = [l for l in open(path)
             if l.strip() and not (skip_comments and l.startswith("#"))]
    return list(csv.DictReader(lines, delimiter="\t"))


def category(gene, label):
    if gene in MACHINERY:
        return "machinery"
    if gene in CYS:
        return "cys"
    if label == "selenocysteine":
        return "sec"
    return "unresolved"


def handle(cat, size=5):
    s = STYLE[cat]
    return Line2D([], [], ls="none", marker=s["marker"], ms=size,
                  mfc=s["face"], mec=s["edge"], mew=0.6, label=s["label"])


def dot(ax, x, y, cat, s=22, z=4, **kw):
    st = STYLE[cat]
    ax.scatter(x, y, s=s, marker=st["marker"], facecolor=st["face"],
               edgecolor=st["edge"], linewidth=0.6, zorder=z, **kw)


def tag(fig, letter, x_mm, y_mm):
    """Bold panel tag at absolute position (mm from top-left)."""
    W, H = (v / MM for v in fig.get_size_inches())
    fig.text(x_mm / W, 1 - y_mm / H, letter, fontsize=8, fontweight="bold",
             ha="left", va="top")


def axes_mm(fig, x, y, w, h):
    """Axes from a box in mm measured from the top-left corner."""
    W, H = (v / MM for v in fig.get_size_inches())
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def repel(xs, widths, lo, hi, gap=0.8):
    """1-D label placement: keep order, separate centres by half widths + gap."""
    n = len(xs)
    pos = list(xs)
    for _ in range(200):
        moved = False
        for i in range(n - 1):
            need = (widths[i] + widths[i + 1]) / 2 + gap
            d = pos[i + 1] - pos[i]
            if d < need:
                push = (need - d) / 2
                pos[i] -= push
                pos[i + 1] += push
                moved = True
        for i in range(n):
            pos[i] = min(max(pos[i], lo + widths[i] / 2),
                         hi - widths[i] / 2)
        if not moved:
            break
    return pos


def text_w_mm(s, pt=5.5):
    return len(s) * pt * 0.52 * 25.4 / 72 + 0.6


# ---------------------------------------------------------------- Figure 1
SPECIES = ["Homo sapiens", "Octodon degus", "Mus musculus",
           "Rattus norvegicus"]
COLUMNS = [("GPX", ["GPX1", "GPX2", "GPX3", "GPX4", "GPX5", "GPX6", "GPX7",
                    "GPX8"]),
           ("TXNRD", ["TXNRD1", "TXNRD2", "TXNRD3"]),
           ("DIO", ["DIO1", "DIO2", "DIO3"]),
           ("", ["MSRB1"]),
           ("SELENO", ["SELENOF", "SELENOH", "SELENOI", "SELENOK", "SELENOM",
                       "SELENON", "SELENOO", "SELENOP", "SELENOS", "SELENOT",
                       "SELENOV", "SELENOW"]),
           ("", ["SEPHS2"])]
# Kryukov et al. 2003: 25 human, 24 mouse and rat selenoprotein genes; GPX6 is
# Sec in human and Cys in murids. GPX5, GPX7 and GPX8 are Cys in all four.
LIT = {"Homo sapiens": {"GPX6": "Sec"},
       "Mus musculus": {"GPX6": "Cys"},
       "Rattus norvegicus": {"GPX6": "Cys"}}


def lit_status(species, gene):
    if gene in ("GPX5", "GPX7", "GPX8"):
        return "Cys"
    return LIT[species].get(gene, "Sec")


def degu_status(catalog):
    st = {}
    for r in catalog:
        g = r["gene"].upper()
        if g in ("SECISBP2", "EEFSEC"):
            continue
        cat = category(r["gene"], r["label"])
        st[g] = {"sec": "Sec", "cys": "Cys", "unresolved": "n.r."}[cat]
    return st


def figure1():
    lengths = {}
    for line in open(FAI):
        name, length = line.split("\t")[:2]
        if name.startswith("chr"):
            lengths[name] = int(length) / 1e6
    order = [f"chr{i}" for i in range(1, 29)] + ["chrX", "chrY"]
    catalog = tsv(os.path.join(ROOT, "analyses", "integrate",
                               "table2_catalog_v2.tsv"))
    loci = [(r["gene"], r["chrom"], (int(r["start"]) + int(r["end"])) / 2e6,
             category(r["gene"], r["label"])) for r in catalog]
    for r in tsv(os.path.join(ROOT, "analyses", "secmarker",
                              "trnasec_result.tsv"), skip_comments=True):
        loci.append(("tRNA-Sec", r["Chromosome"],
                     (int(r["Start"]) + int(r["End"])) / 2e6, "machinery"))
    retro = [(r["chrom"], (int(r["start"]) + int(r["end"])) / 2e6)
             for r in tsv(os.path.join(ROOT, "analyses", "integrate",
                                       "table_s1_all_predictions.tsv"))
             if r["label"] == "selenocysteine" and not r["assigned_gene"]]

    W, H = 183, 168
    fig = plt.figure(figsize=(W * MM, H * MM))
    rows = 15
    top, row_h = 8, 7.4
    xmax = 200.0
    for col, chroms in enumerate((order[:rows], order[rows:])):
        x0 = 8 + col * 89
        ax = axes_mm(fig, x0, top, 84, rows * row_h)
        ax.set_xlim(-3, xmax)
        ax.set_ylim(rows - 0.35, -0.75)
        mm_per_mb = 84 / (xmax + 3)
        for y, c in enumerate(chroms):
            L = lengths[c]
            ax.plot([0, L], [y, y], color=BAR, lw=4.6,
                    solid_capstyle="round", zorder=1)
            ax.text(-4, y, c.replace("chr", ""), ha="right", va="center",
                    fontsize=6, color=INK)
            for ch, x in retro:
                if ch == c:
                    dot(ax, x, y + 0.24, "retro", s=11, z=3)
            here = sorted([l for l in loci if l[1] == c], key=lambda l: l[2])
            if not here:
                continue
            names = [g for g, _, _, _ in here]
            ws = [text_w_mm(n) / mm_per_mb for n in names]
            lx = repel([x for _, _, x, _ in here], ws, -3, xmax,
                       gap=0.8 / mm_per_mb)
            # markers closer than 1.8 mm are stacked vertically, x stays exact
            dy, prev = [], None
            for _, _, x, _ in here:
                close = prev is not None and (x - prev) * mm_per_mb < 1.8
                dy.append((0.14 if dy and dy[-1] <= 0 else -0.14)
                          if close else 0.0)
                if close and len(dy) > 1 and dy[-2] == 0:
                    dy[-2] = -dy[-1]
                prev = x
            for (g, _, x, cat), tx, d in zip(here, lx, dy):
                dot(ax, x, y + d, cat, s=18)
                ax.plot([x, x, tx], [y + min(d, 0) - 0.12, y - 0.3, y - 0.42],
                        color=INK3, lw=0.4, zorder=2,
                        solid_joinstyle="round")
                ax.text(tx, y - 0.46, g, ha="center", va="bottom",
                        fontsize=5.5, color=INK,
                        style="normal" if g == "tRNA-Sec" else "italic")
        ax.axis("off")
        # scale bar
        if col == 1:
            yb = rows - 0.55
            ax.plot([150, 200], [yb, yb], color=INK, lw=0.6,
                    solid_capstyle="butt")
            ax.text(175, yb - 0.12, "50 Mb", ha="center", va="bottom",
                    fontsize=5.5, color=INK)
    tag(fig, "a", 1, 1)
    fig.legend(handles=[handle(k) for k in STYLE], loc="upper left",
               bbox_to_anchor=(8 / W, 1 - 1.2 / H), ncol=5,
               fontsize=5.8, handletextpad=0.2, columnspacing=1.2,
               borderaxespad=0)

    # ---- panel b: Sec/Cys status across four mammals
    degu = degu_status(catalog)
    genes = [g for _, gs in COLUMNS for g in gs]
    ytop = top + rows * row_h + 12
    tag(fig, "b", 1, ytop - 7)
    cell_w, cell_h = 4.25, 5.2
    x_m = 49
    ax = axes_mm(fig, x_m, ytop + 4, cell_w * len(genes), cell_h * 4)
    ax.set_xlim(0, len(genes))
    ax.set_ylim(4, 0)
    ax.axis("off")
    colors = {"Sec": BLUE, "Cys": ORANGE}
    for i, sp_name in enumerate(SPECIES):
        for j, g in enumerate(genes):
            if sp_name == "Octodon degus":
                s = degu.get(g, "n.s.")
            else:
                s = lit_status(sp_name, g)
            if s in colors:
                ax.add_patch(Rectangle((j + 0.06, i + 0.08), 0.88, 0.84,
                                       facecolor=colors[s], edgecolor="none"))
            else:
                ax.add_patch(Rectangle((j + 0.06, i + 0.08), 0.88, 0.84,
                                       facecolor="white", edgecolor=INK3,
                                       lw=0.5, ls=(0, (2, 1.2))))
                ax.text(j + 0.5, i + 0.5, s, ha="center", va="center",
                        fontsize=5, color=INK2)
        n_sec = sum(1 for g in genes if (degu.get(g, "n.s.") if sp_name ==
                    "Octodon degus" else lit_status(sp_name, g)) == "Sec")
        lab = f"{n_sec} (+2)" if sp_name == "Octodon degus" else f"{n_sec}"
        ax.text(len(genes) + 0.4, i + 0.5, lab, ha="left", va="center",
                fontsize=6, color=INK,
                fontweight="bold" if sp_name == "Octodon degus" else "normal")
        ax.text(-0.35, i + 0.5, sp_name, ha="right", va="center",
                fontsize=6, style="italic", color=INK,
                fontweight="bold" if sp_name == "Octodon degus" else "normal")
    ax.text(len(genes) + 0.4, -0.25, "Sec\ngenes", ha="left", va="bottom",
            fontsize=5.5, color=INK2, linespacing=1.0)
    # gene names (bottom) and family brackets (top)
    for j, g in enumerate(genes):
        ax.text(j + 0.5, 4.12, g, rotation=90, ha="center", va="top",
                fontsize=5.5, color=INK)
    j0 = 0
    for fam, gs in COLUMNS:
        if fam:
            ax.plot([j0 + 0.1, j0 + len(gs) - 0.1], [-0.12, -0.12],
                    color=INK2, lw=0.5, clip_on=False)
            ax.text(j0 + len(gs) / 2, -0.22, fam, ha="center", va="bottom",
                    fontsize=5.5, color=INK2)
        j0 += len(gs)
    gx = genes.index("GPX6")
    ax.add_patch(Rectangle((gx, 0), 1, 4, facecolor="none", edgecolor=INK,
                           lw=0.7, clip_on=False, zorder=5))
    # cladogram (topology only)
    tr = axes_mm(fig, x_m - 31, ytop + 4, 6, cell_h * 4)
    tr.set_xlim(0, 3)
    tr.set_ylim(4, 0)
    tr.axis("off")
    yH, yD, yM, yR = 0.5, 1.5, 2.5, 3.5
    kw = dict(color=INK2, lw=0.6, solid_capstyle="butt")
    tr.plot([2, 3], [yM, yM], **kw); tr.plot([2, 3], [yR, yR], **kw)
    tr.plot([2, 2], [yM, yR], **kw)
    tr.plot([1, 2], [3.0, 3.0], **kw); tr.plot([1, 3], [yD, yD], **kw)
    tr.plot([1, 1], [yD, 3.0], **kw)
    tr.plot([0, 1], [2.25, 2.25], **kw); tr.plot([0, 3], [yH, yH], **kw)
    tr.plot([0, 0], [yH, 2.25], **kw)
    # legend for panel b
    # legend for panel b: one row next to the tag
    lg = axes_mm(fig, 8, ytop - 6.2, 100, 3.2)
    lg.set_xlim(0, 100); lg.set_ylim(1, 0); lg.axis("off")
    xx = 0
    for lab, fc in (("Sec", BLUE), ("Cys", ORANGE),
                    ("n.r., found but not resolved", None),
                    ("n.s., not searched", None)):
        if fc:
            lg.add_patch(Rectangle((xx, 0.1), 2.4, 0.8, facecolor=fc))
        else:
            lg.add_patch(Rectangle((xx, 0.1), 2.4, 0.8, facecolor="white",
                                   edgecolor=INK3, lw=0.5, ls=(0, (2, 1.2))))
        lg.text(xx + 3.2, 0.5, lab, va="center", fontsize=5.8)
        xx += 3.2 + len(lab) * 1.02 + 4
    sp.save_fig(fig, "fig1_ideogram", formats=("pdf", "png", "tiff"))
    plt.close(fig)


# ---------------------------------------------------------------- Figure 2
def figure2():
    rows = tsv(os.path.join(ROOT, "analyses", "secis",
                            "table_s3_secis_cmsearch.tsv"))
    genes = [r for r in rows if r["gene"] != "unassigned"]
    retro = [r for r in rows if r["gene"] == "unassigned"]

    def score(r):
        return -math.log10(float(r["evalue"])) if r["evalue"] else None

    def cat(r):
        return category(r["gene"], r["label"])

    groups = [("sec", "Sec-encoding"), ("unresolved", ""),
              ("cys", "Cys homologs"), ("machinery", "Machinery")]
    ordered = []
    for g, _ in groups:
        sub = [r for r in genes if cat(r) == g]
        sub.sort(key=lambda r: -(score(r) or -1))
        ordered.append((g, sub))

    W, H = 183, 106
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = axes_mm(fig, 15, 11, 64, 86)
    y, ticks, labels, spans = 0, [], [], []
    for g, sub in ordered:
        y0 = y
        for r in sub:
            s = score(r)
            if s is None:
                dot(ax, 0, y, cat(r), s=18)
                ax.annotate("no hit", (0, y), xytext=(5, 0),
                            textcoords="offset points", va="center",
                            fontsize=5.2, color=INK3)
            else:
                ax.plot([0, s], [y, y], color=RULE, lw=0.8, zorder=1,
                        solid_capstyle="butt")
                dot(ax, s, y, cat(r), s=22)
            ticks.append(y)
            labels.append(r["gene"])
            y += 1
        spans.append((g, y0, y - 1))
        y += 0.6
    ax.set_yticks(ticks, labels, style="italic", fontsize=6)
    ax.set_ylim(y - 0.4, -0.8)
    ax.set_xlim(-0.3, 9.6)
    ax.axvline(3, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=0)
    ax.text(3.15, -0.7, "E = 10$^{-3}$", fontsize=5.5, color=INK2,
            va="center")
    ax.tick_params(axis="y", length=0, pad=2)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("SECIS evidence, $-$log$_{10}$ E (cmsearch)")
    names = dict(groups)
    for g, a, b in spans:
        if not names[g]:
            continue
        ax.plot([9.9, 9.9], [a - 0.3, b + 0.3], color=INK2, lw=0.6,
                clip_on=False)
        ax.text(10.2, (a + b) / 2, names[g], ha="left",
                va="center", fontsize=5.5, color=INK2, clip_on=False)
    tag(fig, "a", 1, 7.5)

    # ---- panel b: exon count vs SECIS
    bx = axes_mm(fig, 112, 11, 68, 78)
    pts = [(int(r["n_exons"]), score(r), cat(r), r["gene"]) for r in genes]
    pts += [(int(r["n_exons"]), score(r), "retro", r["prediction"])
            for r in retro]
    from collections import defaultdict
    seen = defaultdict(int)
    bx.axhspan(-0.2, 3, color=WASH, zorder=0, lw=0)
    bx.axhline(3, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=0)
    drawn = []
    for n, s, c, name in sorted(pts, key=lambda p: (p[2] != "retro",
                                                     p[1] or 0)):
        yv = 0 if s is None else s
        k = (n, round(yv * 2))
        jit = [0, -0.22, 0.22, -0.44, 0.44, -0.66, 0.66][seen[k] % 7]
        seen[k] += 1
        dot(bx, math.log2(n) + jit * 0.35, yv, c, s=22,
            z=5 if c == "retro" else 4)
        drawn.append((n, yv, c, name))
    xt = [1, 2, 4, 8, 16]
    bx.set_xticks([math.log2(v) for v in xt], [str(v) for v in xt])
    bx.set_xlim(-0.5, 4.5)
    bx.set_ylim(-0.6, 9.6)
    bx.set_xlabel("Coding exons in the prediction")
    bx.set_ylabel("SECIS evidence, $-$log$_{10}$ E")
    n_retro = len(retro)
    single = sum(1 for r in retro if int(r["n_exons"]) == 1)
    with_secis = sum(1 for r in retro if (score(r) or 0) >= 3)
    bx.annotate(f"{single} of {n_retro} single-exon,\n{with_secis} with a SECIS",
                xy=(0.05, 8.3), xytext=(0.9, 9.2), fontsize=5.5, color=INK,
                va="center", ha="left",
                arrowprops=dict(arrowstyle="-", color=INK3, lw=0.5,
                                shrinkA=1, shrinkB=3))
    bx.text(4.4, 0.35, "no hit plotted at 0", ha="right", va="center",
            fontsize=5.2, color=INK3)
    tag(fig, "b", 101, 7.5)
    fig.legend(handles=[handle(k) for k in STYLE], loc="upper left",
               bbox_to_anchor=(8 / W, 1 - 1.2 / H), ncol=5, fontsize=5.8,
               handletextpad=0.2, columnspacing=1.2, borderaxespad=0)
    sp.save_fig(fig, "fig2_secis")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 3
LOC = {"Maipu": dict(marker="o", face=INK, edge="white", label="Maipú"),
       "Bocatoma": dict(marker="^", face="white", edge=INK,
                        label="Bocatoma")}
ONE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
       "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
       "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
       "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}


def figure3():
    rows = tsv(os.path.join(ROOT, "analyses", "snp_analysis",
                            "table4_variants_v2.tsv"))
    genes = []
    for r in rows:
        if r["gene"] not in genes:
            genes.append(r["gene"])
    info = {g: next(r for r in rows if r["gene"] == g) for g in genes}
    seen = brain_support()
    n = len(genes)
    row_h = 10.0
    W, H = 183, 12 + n * row_h + 12
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = axes_mm(fig, 18, 10, 118, n * row_h)
    xmax = max(int(info[g]["ref_length"]) for g in genes) + 10
    ax.set_xlim(-5, xmax)
    ax.set_ylim(n - 0.45, -0.75)
    mm_per_res = 118 / (xmax + 5)
    for y, g in enumerate(genes):
        L = int(info[g]["ref_length"])
        ax.plot([1, L], [y, y], color=BAR, lw=4.2, solid_capstyle="round",
                zorder=1)
        ax.text(L + 14, y, f"{L} aa", va="center", fontsize=5.2, color=INK3)
        for s in filter(None, info[g]["sec_positions"].split(",")):
            s = int(s)
            ax.scatter([s], [y], s=20, marker="D", facecolor=BLUE,
                       edgecolor="white", linewidth=0.5, zorder=4)
            ax.text(s, y + 0.15, f"U{s}", ha="center", va="top",
                    fontsize=5.2, color=BLUE, fontweight="bold")
        vs = sorted((r for r in rows if r["gene"] == g),
                    key=lambda r: int(r["pos"]))
        xs = [int(r["pos"]) for r in vs]
        labs = [f"{ONE[r['aa_from']]}{r['pos']}{ONE[r['aa_to']]}"
                + ("*" if r["label_matches_ref"] == "no" else "")
                + ("\u2020" if (r["gene"], r["variant"]) in seen else "")
                for r in vs]
        ws = [text_w_mm(l, 5.5) / mm_per_res for l in labs]
        lx = repel(xs, ws, -5, xmax, gap=1.0 / mm_per_res)
        for r, x, tx, lab in zip(vs, xs, lx, labs):
            st = LOC[r["population"]]
            ax.plot([x, x, tx], [y - 0.08, y - 0.28, y - 0.33], color=INK3,
                    lw=0.45, zorder=2)
            ax.scatter([x], [y - 0.28], s=16, marker=st["marker"],
                       facecolor=st["face"], edgecolor=st["edge"],
                       linewidth=0.6, zorder=3)
            ax.text(tx, y - 0.37, lab, ha="center", va="bottom",
                    fontsize=5.5, color=INK)
    ax.set_yticks(range(n), [g.upper() for g in genes], fontsize=6)
    ax.tick_params(axis="y", length=0, pad=3)
    for s in ("left", "top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("Residue position in the reference protein")
    tag(fig, "a", 1, 2)

    # ---- panel b: distance to the nearest Sec, same rows
    bx = axes_mm(fig, 146, 10, 34, n * row_h)
    bx.set_ylim(n - 0.45, -0.75)
    bx.set_xscale("log")
    bx.set_xlim(7, 800)
    for y, g in enumerate(genes):
        vs = [r for r in rows if r["gene"] == g]
        if not info[g]["sec_positions"]:
            bx.text(9, y, "no Sec in reference protein", fontsize=5.2,
                    color=INK3, va="center")
            continue
        bx.axhline(y, color=RULE, lw=0.4, zorder=0)
        for r in vs:
            st = LOC[r["population"]]
            d = int(r["distance_to_sec"])
            yy = y + (-0.13 if r["population"] == "Maipu" else 0.13)
            bx.scatter([d], [yy], s=18, marker=st["marker"],
                       facecolor=st["face"], edgecolor=st["edge"],
                       linewidth=0.6, zorder=3)
            if d < 30:
                bx.annotate(f"{ONE[r['aa_from']]}{r['pos']}{ONE[r['aa_to']]}",
                            (d, yy), xytext=(0, 4), textcoords="offset points",
                            ha="center", va="bottom", fontsize=5.2,
                            color=INK)
    bx.set_yticks([])
    for s in ("left", "top", "right"):
        bx.spines[s].set_visible(False)
    bx.set_xticks([10, 100], ["10", "100"])
    bx.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    bx.set_xlabel("Residues to nearest Sec")
    tag(fig, "b", 139, 2)
    handles = [Line2D([], [], ls="none", marker=s["marker"], ms=4.5,
                      mfc=s["face"], mec=s["edge"], mew=0.6,
                      label=f"{s['label']} individual")
               for s in LOC.values()]
    handles.append(Line2D([], [], ls="none", marker="D", ms=4, mfc=BLUE,
                          mec="white", label="Sec residue (U)"))
    handles.append(Line2D([], [], ls="none", marker="$\u2020$", ms=4,
                          mfc=INK, mec=INK,
                          label="also in brain RNA-seq (\u2265 2 reads)"))
    fig.legend(handles=handles, loc="upper left", ncol=4, fontsize=5.8,
               bbox_to_anchor=(18 / W, 1 - 1.5 / H), borderaxespad=0,
               handletextpad=0.3, columnspacing=1.2)
    sp.save_fig(fig, "fig3_variants")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 4
RNASEQ = os.path.join(ROOT, "analyses", "rnaseq")
LIBS = ["gb1", "gb2", "gb3", "pb1", "pb2", "pb3", "pb4"]


def brain_support(min_alt=2):
    """IEB variants with >= min_alt non-reference reads in one brain library."""
    out = set()
    for r in tsv(os.path.join(RNASEQ, "table_rnaseq_ieb_variants.tsv")):
        if any(r[l] and int(r[l].split("/")[0]) >= min_alt for l in LIBS):
            out.add((r["gene"], r["variant_ieb"]))
    return out


def locus_cat(name):
    if name.startswith("retro_"):
        return "retro"
    if name == "Selenos":
        return "unresolved"
    return category(name, "selenocysteine")


def figure4():
    rows = tsv(os.path.join(RNASEQ, "table_rnaseq_expression.tsv"))
    mapped = {}
    runs = {"gb1": "SRR6324455", "gb2": "SRR6324454", "gb3": "SRR6324453",
            "pb1": "SRR6324452", "pb2": "SRR6324458", "pb3": "SRR6324457",
            "pb4": "SRR6324456"}
    for l, r in runs.items():
        mapped[l] = int(open(os.path.expanduser(
            f"~/seleno_analysis/rnaseq/bam/{r}.mapped")).read())
    FLOOR = 0.03

    def rpkm(r, l):
        return int(r[l]) / (int(r["cds_bp"]) / 1e3) / (mapped[l] / 1e6)

    def med(r):
        v = sorted(rpkm(r, l) for l in LIBS)
        return v[len(v) // 2]

    rows.sort(key=lambda r: (-med(r), -int(r["total"])))
    n = len(rows)
    row_h = 2.45
    W, H = 183, 14 + n * row_h + 11
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = axes_mm(fig, 24, 12, 62, n * row_h)
    for y, r in enumerate(rows):
        vals = [max(rpkm(r, l), FLOOR) for l in LIBS]
        ax.plot([min(vals), max(vals)], [y, y], color=RULE, lw=0.8,
                zorder=1, solid_capstyle="butt")
        ax.scatter(vals, [y] * len(vals), s=3, color=INK3, zorder=2,
                   linewidth=0)
        dot(ax, max(med(r), FLOOR), y, locus_cat(r["locus"]), s=16, z=4)
    names = [r["locus"].replace("retro_", "") + (" (copy)" if
             r["locus"].startswith("retro_") else "") for r in rows]
    ax.set_yticks(range(n), names, fontsize=5.5)
    for t, r in zip(ax.get_yticklabels(), rows):
        if not r["locus"].startswith("retro_"):
            t.set_style("italic")
    ax.set_ylim(n - 0.4, -0.8)
    ax.set_xscale("log")
    ax.set_xlim(FLOOR * 0.7, 300)
    ax.set_xticks([FLOOR, 0.1, 1, 10, 100], ["0", "0.1", "1", "10", "100"])
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.axvspan(FLOOR * 0.7, FLOOR * 1.6, color=WASH, lw=0, zorder=0)
    ax.tick_params(axis="y", length=0, pad=2)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Reads per kb of CDS per million mapped reads")
    tag(fig, "a", 1, 8)

    # ---- panel b: Selenop last exon and 3' end
    dep = tsv(os.path.join(RNASEQ, "table_rnaseq_selenop_depth.tsv"))
    xs = [int(d["pos"]) for d in dep]
    ys = [int(d["depth"]) for d in dep]
    x0 = 52403152                       # end of the Selenoprofiles prediction
    rel = [(x - x0) / 1e3 for x in xs]
    bx = axes_mm(fig, 110, 12, 70, 34)
    bx.fill_between(rel, ys, step="mid", color=BAR, lw=0, zorder=1)
    bx.plot(rel, ys, color=INK2, lw=0.5, drawstyle="steps-mid", zorder=2)
    top = max(ys) * 1.05
    bx.set_ylim(-top * 0.38, top)
    yb = -top * 0.2
    bx.plot([(52402598 - x0) / 1e3, 0], [yb, yb], color=BLUE, lw=3.2,
            solid_capstyle="butt", zorder=3)
    bx.plot([0, (52403197 - x0) / 1e3], [yb, yb], color=BLUE, lw=3.2,
            alpha=0.45, solid_capstyle="butt", zorder=3)
    for u in (52403150, 52403156, 52403177, 52403183):
        bx.plot([(u - x0) / 1e3] * 2, [yb - top * 0.07, yb + top * 0.07],
                color=INK, lw=0.6, zorder=4)
    sec_x = (x0 + 301 - x0) / 1e3
    bx.plot([sec_x, sec_x + 0.07], [yb, yb], color=ORANGE, lw=3.2,
            solid_capstyle="butt", zorder=3)
    bx.text(sec_x + 0.035, yb + top * 0.06, "SECIS", fontsize=5.2,
            color=INK2, va="bottom", ha="center")
    bx.annotate("4 in-frame UGA, then UAA", ((52403183 - x0) / 1e3,
                yb - top * 0.07), xytext=(0.09, -top * 0.31), fontsize=5.2,
                color=INK, va="center", ha="left",
                arrowprops=dict(arrowstyle="-", color=INK3, lw=0.5,
                                shrinkA=1, shrinkB=1))
    bx.text((52402598 - x0) / 1e3 + 0.02, yb + top * 0.11,
            "last coding exon (predicted)", fontsize=5.2, color=BLUE,
            va="bottom")
    bx.set_xlim((52402598 - x0) / 1e3 - 0.03, 1.0)
    bx.set_yticks([0, 500, 1000])
    bx.spines["left"].set_bounds(0, top)
    bx.set_ylabel("Read depth (7 libraries)")
    bx.set_xlabel("kb from the end of the Selenoprofiles prediction "
                  "(chr23)")
    tag(fig, "b", 99, 8)

    # ---- panel c: SELENOP Pro249Ala (Maipú) in the brain libraries
    v = next(r for r in tsv(os.path.join(
        RNASEQ, "table_rnaseq_ieb_variants.tsv"))
        if r["gene"] == "Selenop" and r["variant_ieb"] == "Pro249Ala")
    cx = axes_mm(fig, 110, 68, 70, 40)
    alt = [int(v[l].split("/")[0]) for l in LIBS]
    tot = [int(v[l].split("/")[1]) for l in LIBS]
    ref = [t - a for t, a in zip(tot, alt)]
    xs = range(len(LIBS))
    cx.bar(xs, ref, width=0.62, color=BAR, edgecolor="white", lw=0.6,
           label="Pro codon (CCT)")
    cx.bar(xs, alt, bottom=ref, width=0.62, color=BLUE, edgecolor="white",
           lw=0.6, label="Ala codon (GCT)")
    for x, a, t in zip(xs, alt, tot):
        cx.text(x, t + 1, f"{a}/{t}", ha="center", va="bottom",
                fontsize=5.2, color=INK)
    cx.set_xticks(list(xs), LIBS)
    cx.set_ylim(0, max(tot) * 1.22)
    cx.set_ylabel("Reads")
    cx.set_title("SELENOP Pro249Ala (Maipú) in brain RNA-seq",
                 fontsize=6, loc="left", pad=3, color=INK)
    cx.legend(loc="upper left", fontsize=5.5, frameon=False, ncol=2,
              handlelength=1, borderaxespad=0.2)
    tag(fig, "c", 99, 61)
    cats = ["sec", "unresolved", "cys", "machinery", "retro"]
    hs = [handle(k) for k in cats]
    hs[-1].set_label("Retrocopy (Sec-labelled hit)")
    fig.legend(handles=hs, loc="upper left", ncol=5, fontsize=5.8,
               bbox_to_anchor=(8 / W, 1 - 1.2 / H), handletextpad=0.2,
               columnspacing=1.2, borderaxespad=0)
    sp.save_fig(fig, "fig4_rnaseq")
    plt.close(fig)


if __name__ == "__main__":
    figure1()
    figure2()
    figure3()
    figure4()
