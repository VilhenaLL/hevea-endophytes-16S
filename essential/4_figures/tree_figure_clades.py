# -*- coding: utf-8 -*-
"""
tree_figure_clades.py
=====================
16S rRNA maximum-likelihood tree (IQ-TREE) drawn as "expanded clade" panels
(Supplementary Figure S1 of the paper). Everything stays a phylogram (branch
lengths to scale), but each panel has its own scale bar:

  A  the complete tree, with each genus collapsed into a triangle
  B… each genus (or group of genera) expanded, with the isolates and the type
     strains, the support values and the metadata

At nodes: SH-aLRT (%) / bootstrap (%), shown when bootstrap is >= 50
(SUPPORT_RULE changes this: "or" = SH-aLRT >= 80 or bootstrap >= 70; "and" = both).

USAGE
    python tree_figure_clades.py arvore_16S_normal.treefile [output_folder]

Writes Figure_tree_16S_clades_EN and _PT as .jpg (600 dpi), .pdf and .svg (the
last two are vector files with editable text). Requires Biopython and matplotlib.
"""

import copy
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon
from Bio import Phylo

# --------------------------------------------------------------------------
# Settings
# --------------------------------------------------------------------------
OUTGROUP = "Thermotoga_maritima_MSB8_T_M21774.1"
GENOME_ISOLATE = "204B16R-AC"
SCREENED = {"7", "18", "33", "67", "93", "139", "140", "142", "147", "149",
            "150", "151", "174", "190", "201", "204", "209", "221"}
SELECTED = {"7", "149", "150", "151", "174"}

# groups collapsed in panel A and expanded in the other panels (value: genera)
GROUPS = {
    "Bacillus": ["Bacillus"], "Paenibacillus": ["Paenibacillus"],
    "Tsukamurella": ["Tsukamurella"], "Brucella": ["Brucella"],
    "Stenotrophomonas": ["Stenotrophomonas"], "Achromobacter": ["Achromobacter"],
    "Burkholderia": ["Burkholderia"], "Pseudomonas": ["Pseudomonas"],
    "Enterobacter, Lelliottia and Serratia": ["Enterobacter", "Lelliottia", "Serratia"],
}
NAME_PT = {"Enterobacter, Lelliottia and Serratia": "Enterobacter, Lelliottia e Serratia"}

SH_MIN, BS_MIN = 80, 70
SUPPORT_RULE = "bs50"
COLLAPSE_BELOW = 1e-5
OUTGROUP_LENGTH = 0.05

WIDTH_MM, HEIGHT_MM = 180, 240
FONT = "Liberation Sans"
SIZE_TIP, SIZE_SUP, SIZE_TITLE, SIZE_LEG = 5.4, 4.3, 6.5, 5.8
LINE_WIDTH = 0.4
STEP = 2.25                     # mm between tips in the expanded panels
STEP_A = 3.4                    # mm between tips in panel A (nodes closer together)
HEADER = 4.2                    # height of the header of each panel (mm)
GAP = 3.0                       # space between panels (mm)
X_COL = (2.0, 92.0)
COL_WIDTH = 86.0

GENUS_COLOURS = {
    "Stenotrophomonas": "#4C8C4A", "Pseudomonas": "#2F7FA8", "Enterobacter": "#C46A2A",
    "Lelliottia": "#A0522D", "Serratia": "#B23A48", "Burkholderia": "#7A5BA6",
    "Achromobacter": "#3E6FB0", "Brucella": "#B8902A", "Bacillus": "#C0392B",
    "Paenibacillus": "#8E5A9B", "Tsukamurella": "#5D6D7E", "Thermotoga": "#7F7F7F",
}
ORGAN_COLOUR = {"R": "#8C5A2B", "C": "#D9A441", "F": "#3D8B3D"}   # isolate codes: R root, C stem, F leaf
STATE_COLOUR = {"AC": "#1F4E79", "AM": "#9BC2E6"}

TEXTS = {
    "EN": dict(organ={"R": "Root", "C": "Stem", "F": "Leaf"},
               state={"AC": "Acre", "AM": "Amazonas"},
               t_organ="Organ", t_state="State",
               title_a="Complete tree, with genera collapsed",
               isol=lambda n: "%d isolate%s" % (n, "" if n == 1 else "s"),
               support={"bs50": "SH-aLRT (%) / bootstrap (%) at nodes, when bootstrap ≥ 50",
                        "or": "SH-aLRT (%) / bootstrap (%) at nodes, when SH-aLRT ≥ 80 or bootstrap ≥ 70",
                        "and": "SH-aLRT (%) / bootstrap (%) at nodes, when SH-aLRT ≥ 80 and bootstrap ≥ 70"},
               scale_note="Each panel has its own scale bar (substitutions per site)",
               screened=r"$\mathit{Bacillus}$ evaluated in the screening",
               selected="Selected for the assays",
               bold="Isolates in bold; ᵀ, type strain; †, 16S rRNA gene from the complete genome",
               dec="."),
    "PT": dict(organ={"R": "Raiz", "C": "Caule", "F": "Folha"},
               state={"AC": "Acre", "AM": "Amazonas"},
               t_organ="Órgão", t_state="Estado",
               title_a="Árvore completa, com os gêneros recolhidos",
               isol=lambda n: "%d isolado%s" % (n, "" if n == 1 else "s"),
               support={"bs50": "SH-aLRT (%) / bootstrap (%) nos nós, quando bootstrap ≥ 50",
                        "or": "SH-aLRT (%) / bootstrap (%) nos nós, quando SH-aLRT ≥ 80 ou bootstrap ≥ 70",
                        "and": "SH-aLRT (%) / bootstrap (%) nos nós, quando SH-aLRT ≥ 80 e bootstrap ≥ 70"},
               scale_note="Cada painel tem sua própria barra de escala (substituições por sítio)",
               screened=r"$\mathit{Bacillus}$ avaliados na triagem",
               selected="Selecionados para os ensaios",
               bold="Isolados em negrito; ᵀ, linhagem-tipo; †, 16S do genoma completo",
               dec=","),
}
SHORT_STRAIN = {"DSM_21245_BCRC_17751": "DSM 21245", "KCTC_3763_DSM_8320": "KCTC 3763",
                "ATCC_13880_DSM_30121": "ATCC 13880", "F-279_208": "F-279,208"}
GROUP_PREFIX = "__GROUP__"


# --------------------------------------------------------------------------
# Utilities
# --------------------------------------------------------------------------
def reference_label(name):
    left = name.split("_T_", 1)[0]
    p = left.split("_")
    if len(p) > 3 and p[2] == "subsp.":
        species = r"\mathit{%s\ %s}\ \mathrm{subsp.}\,\mathit{%s}" % (p[0], p[1], p[3])
        rest = p[4:]
    else:
        species = r"\mathit{%s\ %s}" % (p[0], p[1])
        rest = p[2:]
    raw = "_".join(rest)
    strain = SHORT_STRAIN.get(raw, raw.replace("_", " "))
    return r"$%s$ %s$^{\mathrm{T}}$" % (species, strain)


def code(name):
    return name.split("_", 2)[2].replace("_", "-")


def number(name):
    return str(int(name.split("_")[1]))


def support(c):
    lab = c.name if c.name else (str(c.confidence) if c.confidence is not None else "")
    if "/" not in lab:
        return None
    a, b = lab.split("/")
    return float(a), float(b)


def fmt(v):
    r = round(v)
    return "%.1f" % v if (r == 100 and v < 100) else "%d" % r


def show_support(s):
    if not s:
        return False
    if SUPPORT_RULE == "and":
        return s[0] >= SH_MIN and s[1] >= BS_MIN
    if SUPPORT_RULE == "or":
        return s[0] >= SH_MIN or s[1] >= BS_MIN
    return s[1] >= 50


def round_bar(depth, width_mm):
    """'Round' scale-bar length, close to 1/5 of the depth."""
    target = depth / 5.0
    for v in (0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1):
        if v >= target:
            return v
    return 0.1


def fmt_scale(v, dec):
    s = ("%.4f" % v).rstrip("0").rstrip(".")
    return s.replace(".", dec)


def prepare(path):
    t = Phylo.read(path, "newick")
    t.root_with_outgroup(OUTGROUP)
    parents = {ch: p for p in t.find_clades() for ch in p.clades}

    def collapse(c):
        if c.is_terminal() or c is t.root or c.branch_length is None:
            return False
        if c.branch_length >= COLLAPSE_BELOW:
            return False
        s = support(c)
        return not (s and s[0] >= SH_MIN and s[1] >= BS_MIN)

    for c in [c for c in t.find_clades(order="postorder") if collapse(c)]:
        p = parents[c]
        i = p.clades.index(c)
        for ch in c.clades:
            ch.branch_length = (ch.branch_length or 0.0) + c.branch_length
            parents[ch] = p
        p.clades[i:i + 1] = c.clades
    t.ladderize(reverse=True)
    return t


def group_clade(t, genera):
    refs = [x for x in t.get_terminals() if x.name.split("_")[0] in genera]
    return t.common_ancestor(refs)


def leaf_genus(sub):
    leaves = sub.get_terminals()
    refs = {}
    for f in leaves:
        if not f.name.startswith("ISO_"):
            refs.setdefault(f.name.split("_")[0], []).append(f)
    clades = []
    for g, lst in refs.items():
        ca = sub.common_ancestor(lst) if len(lst) > 1 else lst[0]
        clades.append((len(ca.get_terminals()) if not ca.is_terminal() else 1, g,
                       {x.name for x in (ca.get_terminals() if not ca.is_terminal() else [ca])}))
    clades.sort()
    gen = {}
    for f in leaves:
        if not f.name.startswith("ISO_"):
            gen[f.name] = f.name.split("_")[0]
        else:
            gen[f.name] = next((g for _, g, names in clades if f.name in names), None)
    return gen


# --------------------------------------------------------------------------
# Drawing one panel (tree rooted at `root`, starting at (x0, y0))
# --------------------------------------------------------------------------
def draw_panel(ax, fig, root, x0, y0, T, letter, title, title_italic,
               groups_info=None, broken_outgroup=False, step=STEP):
    sub = Phylo.BaseTree.Tree(root=root, rooted=True)
    leaves = sub.get_terminals()
    parents = {ch: p for p in sub.find_clades() for ch in p.clades}
    gen = leaf_genus(sub) if groups_info is None else {}

    ytop = y0 + HEADER + 1.6
    y = {f: ytop + i * step for i, f in enumerate(leaves)}
    for c in sub.find_clades(order="postorder"):
        if not c.is_terminal():
            y[c] = (y[c.clades[0]] + y[c.clades[-1]]) / 2
    x = {sub.root: 0.0}
    for c in sub.find_clades(order="preorder"):
        if c is sub.root:
            continue
        bl = c.branch_length or 0.0
        if broken_outgroup and c.is_terminal() and c.name == OUTGROUP:
            bl = OUTGROUP_LENGTH
        x[c] = x[parents[c]] + bl
    end = {}
    for f in leaves:
        extra = groups_info[f.name]["depth"] if (groups_info and f.name in groups_info) else 0.0
        end[f] = x[f] + extra

    # labels
    lab = {}
    for f in leaves:
        if groups_info and f.name in groups_info:
            gi = groups_info[f.name]
            lab[f] = (r"$%s$  %s (%s)" % (gi["name_tex"], gi["n"], gi["letter"]), "normal")
        elif f.name.startswith("ISO_"):
            cod = code(f.name)
            lab[f] = (cod + ("†" if cod == GENOME_ISOLATE else ""), "bold")
        else:
            lab[f] = (reference_label(f.name), "normal")
    rend = fig.canvas.get_renderer()
    width = 0.0
    for f, (txt, weight) in lab.items():
        tt = ax.text(0, 0, txt, fontsize=SIZE_TIP, fontweight=weight)
        width = max(width, tt.get_window_extent(renderer=rend).width / fig.dpi * 25.4)
        tt.remove()

    has_iso = any(f.name.startswith("ISO_") for f in leaves)
    x_mark = x0 + COL_WIDTH - 1.8
    x_state = x_mark - 3.0
    x_organ = x_state - 2.4
    x_label_end = (x_organ - 2.0) if has_iso else (x0 + COL_WIDTH - 1.0)
    x_lab = x_label_end - width
    x_tree1 = x_lab - 1.0
    depth = max(end.values())
    scale = (x_tree1 - (x0 + 2.0)) / depth
    X = lambda v: x0 + 2.0 + v * scale

    # header: letter, title and scale bar
    ax.text(x0, y0 + HEADER / 2, letter, fontsize=8.5, fontweight="bold", va="center")
    tt = ax.text(x0 + 4.0, y0 + HEADER / 2, title, fontsize=SIZE_TITLE, va="center",
                 style="italic" if title_italic else "normal")
    title_width = tt.get_window_extent(renderer=rend).width / fig.dpi * 25.4
    bar = round_bar(depth, x_tree1 - x0)
    xb = x0 + 4.0 + title_width + 4.0
    ax.plot([xb, xb + bar * scale], [y0 + HEADER / 2, y0 + HEADER / 2], color="black", lw=0.8)
    ax.text(xb + bar * scale + 1.0, y0 + HEADER / 2, fmt_scale(bar, T["dec"]),
            fontsize=SIZE_LEG - 0.6, va="center")

    # background coloured by genus (expanded panels only)
    if groups_info is None:
        seq = [gen[f.name] for f in leaves]
        i = 0
        while i < len(leaves):
            j = i
            while j + 1 < len(leaves) and seq[j + 1] == seq[i]:
                j += 1
            colour = GENUS_COLOURS.get(seq[i], "#999999")
            ax.add_patch(Rectangle((x0 + 0.5, y[leaves[i]] - step / 2), COL_WIDTH - 0.5,
                                   y[leaves[j]] - y[leaves[i]] + step, facecolor=colour,
                                   alpha=0.08, lw=0, zorder=0))
            i = j + 1

    # branches
    for c in sub.find_clades():
        if c is sub.root:
            continue
        ax.plot([X(x[parents[c]]), X(x[c])], [y[c], y[c]], color="black", lw=LINE_WIDTH,
                solid_capstyle="butt", zorder=4)
    for c in sub.find_clades():
        if c.clades:
            ax.plot([X(x[c]), X(x[c])], [y[c.clades[0]], y[c.clades[-1]]], color="black",
                    lw=LINE_WIDTH, solid_capstyle="butt", zorder=4)
    ax.plot([X(0) - 1.5, X(0)], [y[sub.root], y[sub.root]], color="black", lw=LINE_WIDTH)

    # support values ---------------------------------------------------------
    # Each label goes to the left of its node, just above (or below) the branch
    # leading to it, without touching any tree line or another label (clearance
    # of CLEARANCE mm). If there is no free space next to the node, the label
    # goes to the nearest free space, linked to the node by a thin grey
    # inclined line.
    CLEARANCE = 0.15
    half = LINE_WIDTH * 0.3528 / 2
    obstacles = []
    for c in sub.find_clades():
        if c is sub.root:
            continue
        obstacles.append((X(x[parents[c]]), y[c] - half, X(x[c]), y[c] + half))
        if c.clades:
            obstacles.append((X(x[c]) - half, y[c.clades[0]], X(x[c]) + half, y[c.clades[-1]]))
    obstacles.append((X(0) - 1.5, y[sub.root] - half, X(0), y[sub.root] + half))
    if groups_info:
        for f in leaves:
            if f.name in groups_info:
                obstacles.append((X(x[f]), y[f] - 0.95, X(end[f]), y[f] + 0.95))
    boxes = []
    # grey leader lines already drawn, stored as points every 0.05 mm: no label
    # may sit on a leader line, and a leader line may not cross a label or
    # another leader line
    leader_pts = []

    def touches_leader(b, clearance=None):
        c_ = CLEARANCE if clearance is None else clearance
        return any(b[0] - c_ <= px <= b[2] + c_ and b[1] - c_ <= py <= b[3] + c_ for px, py in leader_pts)

    def store_leader(xa_, ya_, xb_, yb_):
        n_ = max(2, int(((xb_ - xa_) ** 2 + (yb_ - ya_) ** 2) ** 0.5 / 0.05))
        leader_pts.extend((xa_ + (xb_ - xa_) * k_ / n_, ya_ + (yb_ - ya_) * k_ / n_) for k_ in range(n_ + 1))

    def n_touch(b, items):
        return sum(1 for o in items if not (b[2] + CLEARANCE <= o[0] or b[0] - CLEARANCE >= o[2] or
                                            b[3] + CLEARANCE <= o[1] or b[1] - CLEARANCE >= o[3]))

    height = SIZE_SUP * 0.3528 * 0.73          # height of the digits
    items = []
    for c in sub.get_nonterminals():
        if c is sub.root:
            continue
        sp = support(c)
        if show_support(sp):
            items.append(("%s/%s" % (fmt(sp[0]), fmt(sp[1])), X(x[c]), y[c], X(x[parents[c]])))
    if groups_info:
        for f in leaves:
            gi = groups_info.get(f.name)
            if gi and gi.get("sup") and gi["sup"][1] >= 50:
                items.append(("%s/%s" % (fmt(gi["sup"][0]), fmt(gi["sup"][1])), X(x[f]), y[f], X(x[parents[f]])))
    for txt, nx, ny, px in sorted(items, key=lambda it: -it[1]):     # shallower nodes first
        tt = ax.text(0, 0, txt, fontsize=SIZE_SUP)
        width = tt.get_window_extent(renderer=rend).width / fig.dpi * 25.4
        tt.remove()
        best = None
        dx_max = max(0.0, min(4.0, nx - px - 1.0))
        for dx in [i_ * 0.25 for i_ in range(int(dx_max / 0.25) + 1)]:
            for k in (0, 1, 2):
                for side in ("above", "below"):
                    x1 = nx - 0.3 - dx
                    if side == "above":
                        base = ny - half - CLEARANCE - 0.05 - k * (height + 0.3)
                    else:
                        base = ny + half + CLEARANCE + 0.05 + height + k * (height + 0.3)
                    box = (x1 - width, base - height, x1, base)
                    cost = 10 * n_touch(box, boxes) + 10 * touches_leader(box) + 3 * n_touch(box, obstacles) + 0.5 * dx + 1.0 * k
                    if best is None or cost < best[0]:
                        best = (cost, box, base, x1)
        cost, box, base, x1 = best
        if n_touch(box, boxes) or n_touch(box, obstacles) or touches_leader(box):
            cands = []
            for dist in [i_ * 0.2 for i_ in range(0, 50)]:
                for dy in [j_ * 0.2 for j_ in range(-25, 26)]:
                    xx1 = nx - 0.3 - dist
                    bb = ny + dy
                    xa, ya = xx1 + 0.2, bb - height / 2
                    cands.append((((nx - xa) ** 2 + (ny - ya) ** 2) ** 0.5, xx1, bb, xa, ya))
            cands.sort()
            found = None
            for length, xx1, bb, xa, ya in cands:
                if found is not None and length > found[0]:
                    break
                if abs(ny - ya) < 0.47 * abs(nx - xa) or abs(ny - ya) < 0.4:
                    continue
                cx = (xx1 - width, bb - height, xx1, bb)
                if n_touch(cx, boxes) or n_touch(cx, obstacles) or touches_leader(cx):
                    continue
                if n_touch((xa - 0.12, ya - 0.12, xa + 0.12, ya + 0.12), obstacles):
                    continue
                n_pts = max(8, int(length / 0.05))
                ok, crossed = True, set()
                for kk in range(1, n_pts):
                    tx = xa + (nx - xa) * kk / n_pts; ty = ya + (ny - ya) * kk / n_pts
                    if n_touch((tx, ty, tx, ty), boxes) or (((tx - nx) ** 2 + (ty - ny) ** 2) ** 0.5 >= 0.3
                                                            and touches_leader((tx, ty, tx, ty), 0.12)):
                        ok = False; break
                    if ((tx - nx) ** 2 + (ty - ny) ** 2) ** 0.5 < 0.3:
                        continue
                    for idx, o in enumerate(obstacles):
                        if o[0] - 0.05 <= tx <= o[2] + 0.05 and o[1] - 0.05 <= ty <= o[3] + 0.05:
                            crossed.add(idx)
                if not ok:
                    continue
                ct = length + 4.0 * len(crossed)
                if found is None or ct < found[0]:
                    found = (ct, cx, bb, xx1, xa, ya)
            if found:
                _, box, base, x1, xa, ya = found
                ax.plot([xa, nx], [ya, ny], color="#8C8C8C", lw=0.25, zorder=5.5)
                store_leader(xa, ya, nx, ny)
                print("   panel %s: %s with leader line" % (letter, txt))
            else:
                print("   panel %s: %s still touching" % (letter, txt))
        boxes.append(box)
        ax.text(x1, base, txt, fontsize=SIZE_SUP, ha="right", va="baseline", color="#222222", zorder=6)

    # tips
    for f in leaves:
        yy = y[f]
        if groups_info and f.name in groups_info:
            gi = groups_info[f.name]
            xa, xb2 = X(x[f]), X(end[f])
            colour = gi["colour"]
            ax.add_patch(Polygon([(xa, yy), (xb2, yy - 0.95), (xb2, yy + 0.95)], closed=True,
                                 facecolor=colour, alpha=0.55, edgecolor=colour, lw=LINE_WIDTH, zorder=4))
            ax.plot([xb2 + 0.4, x_lab - 0.4], [yy, yy], color="#BBBBBB", lw=0.25,
                    ls=(0, (1, 1.5)), zorder=1)
            ax.text(x_lab, yy, lab[f][0], fontsize=SIZE_TIP, va="center", zorder=6)
            continue
        if f.name == OUTGROUP and broken_outgroup:
            xm = (X(x[parents[f]]) + X(x[f])) / 2
            for d in (-0.4, 0.4):
                ax.plot([xm + d - 0.45, xm + d + 0.45], [yy + 0.8, yy - 0.8], color="black",
                        lw=0.5, zorder=5)
            ax.add_patch(Rectangle((xm - 0.38, yy - 0.3), 0.76, 0.6, facecolor="white", lw=0,
                                   zorder=4.5))
        ax.plot([X(x[f]) + 0.3, x_lab - 0.4], [yy, yy], color="#BBBBBB", lw=0.25,
                ls=(0, (1, 1.5)), zorder=1)
        ax.text(x_lab, yy, lab[f][0], fontsize=SIZE_TIP, fontweight=lab[f][1], va="center", zorder=6)
        if f.name.startswith("ISO_"):
            cod = code(f.name)
            o, e = re.match(r"^\d+B\d+([RCF])-(A[CM])$", cod).groups()
            for xx, colour in ((x_organ, ORGAN_COLOUR[o]), (x_state, STATE_COLOUR[e])):
                ax.add_patch(Rectangle((xx - 0.95, yy - 0.9), 1.9, 1.8, facecolor=colour, lw=0, zorder=6))
            num = number(f.name)
            if num in SELECTED:
                ax.plot(x_mark, yy, marker="*", ms=4.4, color="black", mec="none", zorder=6)
            elif num in SCREENED:
                ax.plot(x_mark, yy, marker="^", ms=2.5, color="black", mec="none", zorder=6)
    return y[leaves[-1]] + step / 2 + GAP


# --------------------------------------------------------------------------
def draw(path, language, folder):
    T = TEXTS[language]
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [FONT, "Arial", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": FONT,
        "mathtext.it": FONT + ":italic", "mathtext.bf": FONT + ":bold",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })
    t = prepare(path)

    # panel A: copy of the tree with the groups collapsed
    a = copy.deepcopy(t)
    info = {}
    for name, genera in GROUPS.items():
        ca = group_clade(a, genera)
        depth = max(a.distance(ca, f) for f in ca.get_terminals())
        n_iso = sum(1 for f in ca.get_terminals() if f.name.startswith("ISO_"))
        key = GROUP_PREFIX + name
        info[key] = dict(name=name, depth=depth, sup=support(ca), colour=GENUS_COLOURS[genera[0]],
                         n=T["isol"](n_iso), genera=genera)
        ca.clades = []
        ca.name = key
    order = [f.name for f in a.get_terminals() if f.name.startswith(GROUP_PREFIX)]
    letters = "BCDEFGHIJ"
    for i, key in enumerate(order):
        info[key]["letter"] = letters[i]
        name = info[key]["name"] if language == "EN" else NAME_PT.get(info[key]["name"], info[key]["name"])
        info[key]["name_shown"] = name
        info[key]["name_tex"] = r"\mathit{%s}" % name.replace(", ", ",#").replace(" ", r"\ ").replace("#", r"\,").replace(r"\ e\ ", r"}\ \mathrm{e}\ \mathit{").replace(r"\ and\ ", r"}\ \mathrm{and}\ \mathit{")

    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH_MM)
    ax.set_ylim(HEIGHT_MM, 0)
    ax.axis("off")

    # distribution of the panels over the two columns, keeping the tree order
    sizes = {k: len(group_clade(t, info[k]["genera"]).get_terminals()) for k in order}
    total = len(a.get_terminals()) + sum(sizes.values())
    # column 1 gets panel A and the groups, in order, until it passes half of the total
    col = [[("A", None)], []]
    used = len(a.get_terminals())
    for k in order:
        target = 0 if (not col[1] and used + sizes[k] / 2 <= total / 2) else 1
        col[target].append((info[k]["letter"], k))
        if target == 0:
            used += sizes[k]

    yend = []
    for ci, panels in enumerate(col):
        yy = 3.0
        for letter, k in panels:
            if k is None:
                yy = draw_panel(ax, fig, copy.deepcopy(a.root), X_COL[ci], yy, T, "A",
                                T["title_a"], False, groups_info=info, broken_outgroup=True,
                                step=STEP_A)
            else:
                root = copy.deepcopy(group_clade(t, info[k]["genera"]))
                root.branch_length = 0.0
                yy = draw_panel(ax, fig, root, X_COL[ci], yy, T, letter,
                                info[k]["name_shown"], True)
        yend.append(yy)

    # legend in the shorter column
    ci = 0 if yend[0] < yend[1] else 1
    xl, yl = X_COL[ci] + 1, yend[ci] + 2
    ax.text(xl, yl, T["t_organ"], fontsize=SIZE_LEG, fontweight="bold", va="center")
    for i, k in enumerate(("R", "C", "F")):
        ax.add_patch(Rectangle((xl + 13 + i * 13, yl - 1.0), 2.0, 2.0, facecolor=ORGAN_COLOUR[k], lw=0))
        ax.text(xl + 13 + i * 13 + 3.0, yl, T["organ"][k], fontsize=SIZE_LEG, va="center")
    yl += 4.5
    ax.text(xl, yl, T["t_state"], fontsize=SIZE_LEG, fontweight="bold", va="center")
    for i, k in enumerate(("AC", "AM")):
        ax.add_patch(Rectangle((xl + 13 + i * 13, yl - 1.0), 2.0, 2.0, facecolor=STATE_COLOUR[k], lw=0))
        ax.text(xl + 13 + i * 13 + 3.0, yl, T["state"][k], fontsize=SIZE_LEG, va="center")
    yl += 4.8
    ax.plot(xl + 1.0, yl, marker="^", ms=2.5, color="black", mec="none")
    tt = ax.text(xl + 3.4, yl, T["screened"], fontsize=SIZE_LEG, va="center")
    rend = fig.canvas.get_renderer()
    xs = xl + 3.4 + tt.get_window_extent(renderer=rend).width / fig.dpi * 25.4 + 4.0
    ax.plot(xs + 1.0, yl, marker="*", ms=4.4, color="black", mec="none")
    ax.text(xs + 3.4, yl, T["selected"], fontsize=SIZE_LEG, va="center")
    yl += 4.4
    for txt in (T["support"][SUPPORT_RULE], T["scale_note"], T["bold"]):
        ax.text(xl, yl, txt, fontsize=SIZE_LEG - 1.0, va="center")
        yl += 3.3
    if max(yend[0], yl) > HEIGHT_MM:
        print("  warning: the figure is taller than the page (%.0f mm)" % max(yend[0], yl))

    os.makedirs(folder, exist_ok=True)
    out = os.path.join(folder, "Figure_tree_16S_clades_%s" % language)
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".svg")
    fig.savefig(out + ".jpg", dpi=600, pil_kwargs={"quality": 95})
    plt.close(fig)
    print("written:", out, "| columns end at %.0f and %.0f mm" % tuple(yend))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    folder = sys.argv[2] if len(sys.argv) > 2 else "."
    for language in ("PT", "EN"):
        draw(sys.argv[1], language, folder)
