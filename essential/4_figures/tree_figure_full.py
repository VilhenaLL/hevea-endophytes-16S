# -*- coding: utf-8 -*-
"""
tree_figure_full.py
===================
Draws the 16S rRNA maximum-likelihood tree (IQ-TREE) as a journal figure:
rectangular tree rooted with Thermotoga maritima, shaded genus clades, phyla on
the right, plant organ and sampling state of each isolate, and SH-aLRT/bootstrap
support values at the nodes (Figure 1 of the paper).

USAGE
    python tree_figure_full.py arvore_16S_normal.treefile [output_folder]

Writes, in English (EN) and Portuguese (PT):
    Figure_tree_16S_full_EN.pdf / .svg / .jpg (600 dpi)
    Figure_tree_16S_full_PT.pdf / .svg / .jpg (600 dpi)
The PDF and SVG files are vector files with editable text (Inkscape,
Illustrator, CorelDRAW).

Requires Biopython and matplotlib. The font is Liberation Sans (same metrics as
Arial); if it is not installed, matplotlib falls back to its default sans-serif.
"""

import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from Bio import Phylo

# --------------------------------------------------------------------------
# General settings
# --------------------------------------------------------------------------
OUTGROUP = "Thermotoga_maritima_MSB8_T_M21774.1"
GENOME_ISOLATE = "ISO_204_204B16R_AC"     # 16S rRNA gene taken from the genome (marked with †)

SH_MIN, BS_MIN = 80, 70        # support thresholds
SUPPORT_RULE = "bs50"          # "bs50": show when bootstrap >= 50 (same as the other figures)
                               # "and": SH-aLRT >= 80 AND bootstrap >= 70; "or": at least one of the two
SCREENED = {"7", "18", "33", "67", "93", "139", "140", "142", "147", "149",
            "150", "151", "174", "190", "201", "204", "209", "221"}   # Bacillus in the screening (▲)
SELECTED = {"7", "149", "150", "151", "174"}                           # selected for the assays (★)
WIDTH_MM, HEIGHT_MM = 180, 250
FONT = "Liberation Sans"
SIZE_TIP, SIZE_SUP, SIZE_LAB = 4.5, 4.0, 6.0   # font sizes (pt)

# Positions (mm). The tree width is computed to fill the space left after the
# labels and the columns on the right.
X0_TREE = 3
TOP, BOTTOM = 11, 21          # top and bottom margins (legend at the bottom)
X_PHYLUM_BAR = WIDTH_MM - 15.5
GENUS_SPACE = 21.5            # from the genus bar to the phylum bar
OUTGROUP_LENGTH = 0.07        # drawn length of the Thermotoga branch
COLLAPSE_BELOW = 1e-5         # internal branches shorter than this (zero length:
                              # IQ-TREE uses 1e-6 as the minimum) become polytomies
BRANCH_WIDTH = 0.3            # line width of the tree (pt)

# Genus colours (light shade for the background; the bar uses the same colour, solid)
GENUS_COLOURS = {
    "Stenotrophomonas": "#4C8C4A",
    "Pseudomonas":      "#2F7FA8",
    "Enterobacter":     "#C46A2A",
    "Lelliottia":       "#A0522D",
    "Serratia":         "#B23A48",
    "Burkholderia":     "#7A5BA6",
    "Achromobacter":    "#3E6FB0",
    "Brucella":         "#B8902A",
    "Bacillus":         "#C0392B",
    "Paenibacillus":    "#8E5A9B",
    "Tsukamurella":     "#5D6D7E",
    "Thermotoga":       "#7F7F7F",
}
PHYLUM = {
    "Stenotrophomonas": "Pseudomonadota", "Pseudomonas": "Pseudomonadota",
    "Enterobacter": "Pseudomonadota", "Lelliottia": "Pseudomonadota",
    "Serratia": "Pseudomonadota", "Burkholderia": "Pseudomonadota",
    "Achromobacter": "Pseudomonadota", "Brucella": "Pseudomonadota",
    "Bacillus": "Bacillota", "Paenibacillus": "Bacillota",
    "Tsukamurella": "Actinomycetota", "Thermotoga": "Thermotogota",
}

ORGAN_COLOUR = {"R": "#8C5A2B", "C": "#D9A441", "F": "#3D8B3D"}   # isolate codes: R root, C stem, F leaf
STATE_COLOUR = {"AC": "#1F4E79", "AM": "#9BC2E6"}

TEXTS = {
    "EN": dict(
        organ={"R": "Root", "C": "Stem", "F": "Leaf"},
        state={"AC": "Acre", "AM": "Amazonas"},
        col_organ="Organ", col_state="State",
        title_organ="Plant organ", title_state="Sampling state",
        support={"and": "Node labels: SH-aLRT (%) / bootstrap (%), shown when "
                        "SH-aLRT ≥ 80 and bootstrap ≥ 70",
                 "or": "Node labels: SH-aLRT (%) / bootstrap (%), shown when "
                       "SH-aLRT ≥ 80 or bootstrap ≥ 70",
                 "bs50": "Node labels: SH-aLRT (%) / bootstrap (%), shown when "
                         "bootstrap ≥ 50"},
        screened=r"$\mathit{Bacillus}$ evaluated in the screening", selected="selected for the assays",
        isolate="Isolates from this study in bold; ",
        type_strain="ᵀ, type strain; ",
        genome="†, 16S rRNA gene from the complete genome",
        scale="substitutions per site",
    ),
    "PT": dict(
        organ={"R": "Raiz", "C": "Caule", "F": "Folha"},
        state={"AC": "Acre", "AM": "Amazonas"},
        col_organ="Órgão", col_state="Estado",
        title_organ="Órgão de origem", title_state="Estado de coleta",
        support={"and": "Valores nos nós: SH-aLRT (%) / bootstrap (%), mostrados quando "
                        "SH-aLRT ≥ 80 e bootstrap ≥ 70",
                 "or": "Valores nos nós: SH-aLRT (%) / bootstrap (%), mostrados quando "
                       "SH-aLRT ≥ 80 ou bootstrap ≥ 70",
                 "bs50": "Valores nos nós: SH-aLRT (%) / bootstrap (%), mostrados quando "
                         "bootstrap ≥ 50"},
        screened=r"$\mathit{Bacillus}$ avaliados na triagem", selected="selecionados para os ensaios",
        isolate="Isolados deste estudo em negrito; ",
        type_strain="ᵀ, linhagem-tipo; ",
        genome="†, 16S obtido do genoma completo",
        scale="substituições por sítio",
    ),
}

# Strains with two culture-collection designations: show only the first one
SHORT_STRAIN = {
    "DSM_21245_BCRC_17751": "DSM 21245",
    "KCTC_3763_DSM_8320": "KCTC 3763",
    "ATCC_13880_DSM_30121": "ATCC 13880",
    "F-279_208": "F-279,208",
}


# --------------------------------------------------------------------------
# Labels
# --------------------------------------------------------------------------
def reference_info(name):
    """'Genus_species_STRAIN_T_ACCESSION' -> (genus, epithet, strain, accession)."""
    left, accession = name.split("_T_", 1)
    parts = left.split("_")
    genus = parts[0]
    if len(parts) > 3 and parts[2] == "subsp.":
        epithet = "%s subsp. %s" % (parts[1], parts[3])
        rest = parts[4:]
    else:
        epithet = parts[1]
        rest = parts[2:]
    raw_strain = "_".join(rest)
    strain = SHORT_STRAIN.get(raw_strain, raw_strain.replace("_", " "))
    return genus, epithet, strain, accession


def reference_mathtext(name):
    genus, epithet, strain, accession = reference_info(name)
    # italic parts; "subsp." stays upright
    def it(s):
        return r"\mathit{%s}" % s.replace(" ", r"\ ")
    if " subsp. " in epithet:
        a, b = epithet.split(" subsp. ")
        species = r"%s\ %s\ \mathrm{subsp.}\,%s" % (it(genus), it(a), it(b))
    else:
        species = r"%s\ %s" % (it(genus), it(epithet))
    return r"$%s$ %s$^{\mathrm{T}}$" % (species, strain)   # accession numbers go in the supplementary table


def isolate_code(name):
    return name.split("_", 2)[2]            # ISO_003_3B28C_AM -> 3B28C_AM


def organ_state(code):
    m = re.match(r"^\d+B\d+([RCF])_(A[CM])$", code)
    return (m.group(1), m.group(2)) if m else (None, None)


# --------------------------------------------------------------------------
# Tree
# --------------------------------------------------------------------------
def support_label(node):
    lab = node.name if node.name else (str(node.confidence) if node.confidence is not None else "")
    if "/" not in lab:
        return None
    sh, bs = (float(v) for v in lab.split("/"))
    return sh, bs


def fmt(v):
    r = round(v)
    if r == 100 and v < 100:
        return "%.1f" % v
    return "%d" % r


def prepare_tree(path):
    t = Phylo.read(path, "newick")
    t.root_with_outgroup(OUTGROUP)
    # Zero-length internal branches are not supported by any substitution: they
    # are true polytomies. Collapsing them avoids a "staircase" of overlapping
    # vertical lines. A well-supported node is never collapsed.
    def collapse(c):
        if c.is_terminal() or c is t.root or c.branch_length is None:
            return False
        if c.branch_length >= COLLAPSE_BELOW:
            return False
        s = support_label(c)
        return not (s and s[0] >= SH_MIN and s[1] >= BS_MIN)
    # collapse bottom-up: the children move to the parent node and inherit the
    # length of the removed branch (~0), so no distance changes
    targets = [c for c in t.find_clades(order="postorder") if collapse(c)]
    parents = {ch: p for p in t.find_clades() for ch in p.clades}
    for c in targets:
        p = parents[c]
        i = p.clades.index(c)
        for ch in c.clades:
            ch.branch_length = (ch.branch_length or 0.0) + c.branch_length
            parents[ch] = p
        p.clades[i:i + 1] = c.clades
    print("  zero-length branches collapsed:", len(targets))
    t.ladderize(reverse=True)               # larger clades on top
    return t


def coordinates(t):
    """x (substitutions/site, with the outgroup branch shortened) and y (order)."""
    parents = {}
    for c in t.find_clades(order="level"):
        for ch in c.clades:
            parents[ch] = c
    x = {t.root: 0.0}
    for c in t.find_clades(order="preorder"):
        if c is t.root:
            continue
        bl = c.branch_length or 0.0
        if c.is_terminal() and c.name == OUTGROUP:
            bl = OUTGROUP_LENGTH
        x[c] = x[parents[c]] + bl
    leaves = t.get_terminals()
    y = {f: i for i, f in enumerate(leaves)}
    for c in t.find_clades(order="postorder"):
        if not c.is_terminal():
            y[c] = (y[c.clades[0]] + y[c.clades[-1]]) / 2.0
    return x, y, parents, leaves


def leaf_genus(t, leaves):
    """Genus of each leaf: references by name; isolates by the smallest genus
    clade (common ancestor of the references of the genus) that contains them."""
    refs = {}
    for f in leaves:
        if not f.name.startswith("ISO_"):
            refs.setdefault(f.name.split("_")[0], []).append(f)
    clades = []
    for g, lst in refs.items():
        if len(lst) > 1:
            ca = t.common_ancestor(lst)
            clades.append((len(ca.get_terminals()), g, set(x.name for x in ca.get_terminals())))
    clades.sort()
    gen = {}
    for f in leaves:
        if not f.name.startswith("ISO_"):
            gen[f.name] = f.name.split("_")[0]
            continue
        for _, g, names in clades:
            if f.name in names:
                gen[f.name] = g
                break
    return gen


def blocks(sequence):
    """Groups consecutive indices with the same value: [(value, i0, i1), ...]."""
    out = []
    for i, v in enumerate(sequence):
        if out and out[-1][0] == v and out[-1][2] == i - 1:
            out[-1] = (v, out[-1][1], i)
        else:
            out.append((v, i, i))
    return out


# --------------------------------------------------------------------------
# Drawing
# --------------------------------------------------------------------------
def draw(path, language, folder):
    T = TEXTS[language]
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [FONT, "Arial", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": FONT,
        "mathtext.it": FONT + ":italic",
        "mathtext.bf": FONT + ":bold",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })
    t = prepare_tree(path)
    x, y, parents, leaves = coordinates(t)
    n = len(leaves)
    gen = leaf_genus(t, leaves)

    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH_MM)
    ax.set_ylim(HEIGHT_MM, 0)               # y grows downwards
    ax.axis("off")

    step = (HEIGHT_MM - TOP - BOTTOM) / (n - 1)

    # columns on the right, from the outside in
    x_phylum_bar = X_PHYLUM_BAR
    x_genus_bar = x_phylum_bar - GENUS_SPACE
    x_state = x_genus_bar - 3.2
    x_organ = x_state - 3.0

    # measure the widest label (mm) to know where the labels start
    labels = {}
    for f in leaves:
        if f.name.startswith("ISO_"):
            labels[f] = (isolate_code(f.name) + ("†" if f.name == GENOME_ISOLATE else ""), "bold")
        else:
            labels[f] = (reference_mathtext(f.name), "normal")
    rend = fig.canvas.get_renderer()
    max_width = 0.0
    for f, (txt, weight) in labels.items():
        tt = ax.text(0, 0, txt, fontsize=SIZE_TIP, fontweight=weight)
        bb = tt.get_window_extent(renderer=rend)
        max_width = max(max_width, bb.width / fig.dpi * 25.4)
        tt.remove()
    x_mark = x_organ - 2.8
    x_label = x_mark - 2.0 - max_width
    tree_width = x_label - 1.2 - X0_TREE

    xmax = max(x[f] for f in leaves if f.name != OUTGROUP)
    scale = tree_width / xmax
    X = lambda c: X0_TREE + x[c] * scale
    Y = lambda c: TOP + y[c] * step

    # --- genus bands (background) ------------------------------------------
    genus_seq = [gen[f.name] for f in leaves]
    for g, i0, i1 in blocks(genus_seq):
        colour = GENUS_COLOURS.get(g, "#999999")
        y0 = TOP + (i0 - 0.5) * step
        y1 = TOP + (i1 + 0.5) * step
        # light background: from the start of the clade to the state column
        nodes = [f for f in leaves[i0:i1 + 1]]
        xi = min(X(parents[f]) for f in nodes) if len(nodes) > 1 else X(parents[nodes[0]])
        if len(nodes) > 1:
            xi = X(t.common_ancestor(nodes)) - 0.6
        ax.add_patch(Rectangle((xi, y0), x_state + 1.6 - xi, y1 - y0,
                               facecolor=colour, alpha=0.10, lw=0, zorder=0))
        # genus bar and name
        ax.plot([x_genus_bar, x_genus_bar], [y0 + 0.25, y1 - 0.25], color=colour,
                lw=2.2, solid_capstyle="butt", zorder=2)
        ax.text(x_genus_bar + 1.2, (y0 + y1) / 2, g, fontsize=SIZE_LAB,
                style="italic", va="center", ha="left", color=colour, zorder=3)

    # --- phyla -------------------------------------------------------------
    phylum_seq = [PHYLUM.get(g, "") for g in genus_seq]
    for ph, i0, i1 in blocks(phylum_seq):
        y0 = TOP + (i0 - 0.5) * step + 0.4
        y1 = TOP + (i1 + 0.5) * step - 0.4
        ax.plot([x_phylum_bar, x_phylum_bar], [y0, y1], color="#333333", lw=0.8)
        for yy in (y0, y1):
            ax.plot([x_phylum_bar - 0.8, x_phylum_bar], [yy, yy], color="#333333", lw=0.8)
        if i1 - i0 >= 3:
            ax.text(x_phylum_bar + 1.2, (y0 + y1) / 2, ph, fontsize=SIZE_LAB,
                    rotation=270, va="center", ha="left", color="#333333")
        else:
            ax.text(x_phylum_bar + 1.2, (y0 + y1) / 2, ph, fontsize=SIZE_LAB - 0.6,
                    va="center", ha="left", color="#333333")

    # --- branches ----------------------------------------------------------
    lw = BRANCH_WIDTH
    for c in t.find_clades():
        if c is t.root:
            continue
        p = parents[c]
        ax.plot([X(p), X(c)], [Y(c), Y(c)], color="black", lw=lw,
                solid_capstyle="butt", zorder=4)
    for c in t.find_clades():
        if c.clades:
            ax.plot([X(c), X(c)], [Y(c.clades[0]), Y(c.clades[-1])],
                    color="black", lw=lw, solid_capstyle="butt", zorder=4)

    # break on the outgroup branch
    ext = [f for f in leaves if f.name == OUTGROUP][0]
    xm = (X(parents[ext]) + X(ext)) / 2
    for dx in (-0.45, 0.45):
        ax.plot([xm + dx - 0.5, xm + dx + 0.5], [Y(ext) + 0.9, Y(ext) - 0.9],
                color="black", lw=0.5, zorder=5)
    ax.add_patch(Rectangle((xm - 0.42, Y(ext) - 0.3), 0.84, 0.6,
                           facecolor="white", lw=0, zorder=4.5))

    # --- support values ----------------------------------------------------
    # Each label goes to the left of its node, just above (or below) the branch
    # leading to it. The chosen position may not touch another label or any line
    # of the tree (horizontal branches, vertical lines and the dotted lines to
    # the names), with a clearance of CLEARANCE mm. If there is no free space
    # next to the node, the label goes to the nearest free space, linked to the
    # node by a thin grey diagonal line (all tree lines are orthogonal, so the
    # leader line cannot be mistaken for a branch).
    CLEARANCE = 0.15                           # minimum gap between a label and any line (mm)
    half = lw * 0.3528 / 2
    obstacles = []                             # boxes (x0, y0, x1, y1) of the tree lines
    for c in t.find_clades():
        if c is t.root:
            continue
        obstacles.append((X(parents[c]), Y(c) - half, X(c), Y(c) + half))
        if c.clades:
            obstacles.append((X(c) - half, Y(c.clades[0]), X(c) + half, Y(c.clades[-1])))
    dotted = [(X(f), Y(f) - half, x_label - 0.4, Y(f) + half) for f in leaves]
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
        return sum(1 for c in items if not (b[2] + CLEARANCE <= c[0] or b[0] - CLEARANCE >= c[2] or
                                            b[3] + CLEARANCE <= c[1] or b[1] - CLEARANCE >= c[3]))
    # real height of the digits (cap height, ~0.72 of the font size)
    height = SIZE_SUP * 0.3528 * 0.73
    overlapping = 0
    for c in sorted(t.get_nonterminals(), key=lambda c: -x[c]):   # shallower nodes first (leaves fewer labels without a place)
        if c is t.root:
            continue
        s = support_label(c)
        if not s:
            continue
        sh, bs = s
        if SUPPORT_RULE == "bs50":
            show = bs >= 50
        elif SUPPORT_RULE == "and":
            show = sh >= SH_MIN and bs >= BS_MIN
        else:
            show = sh >= SH_MIN or bs >= BS_MIN
        if not show:
            continue
        txt = "%s/%s" % (fmt(sh), fmt(bs))
        tt = ax.text(0, 0, txt, fontsize=SIZE_SUP)
        width = tt.get_window_extent(renderer=rend).width / fig.dpi * 25.4
        tt.remove()
        # candidate positions: above/below the branch leading to the node, next
        # to the node and, if needed, a little further left or one row up/down
        best = None
        # the label only slides left along its own branch, so that it stays
        # connected to its node
        dx_max = max(0.0, min(4.0, X(c) - X(parents[c]) - 1.0))
        for dx in [i * 0.25 for i in range(int(dx_max / 0.25) + 1)]:
            for k in (0, 1, 2):
                for side in ("above", "below"):
                    x1 = X(c) - 0.3 - dx
                    if side == "above":
                        base = Y(c) - half - CLEARANCE - 0.05 - k * (height + 0.3)
                        box = (x1 - width, base - height, x1, base)
                    else:
                        base = Y(c) + half + CLEARANCE + 0.05 + height + k * (height + 0.3)
                        box = (x1 - width, base - height, x1, base)
                    cost = (10 * n_touch(box, boxes) + 10 * touches_leader(box) + 3 * n_touch(box, obstacles)
                            + 0.5 * n_touch(box, dotted) + 0.5 * dx + 1.0 * k)
                    if best is None or cost < best[0]:
                        best = (cost, box, base, x1)
        cost, box, base, x1 = best
        if n_touch(box, boxes) or n_touch(box, obstacles) or touches_leader(box):
            # No free space next to the node: the label goes to the nearest free
            # space, linked to the node by a thin grey diagonal line.
            found = None
            cands = []
            for dist in [i_ * 0.2 for i_ in range(0, 50)]:
                for dy in [j_ * 0.2 for j_ in range(-25, 26)]:
                    x1 = X(c) - 0.3 - dist
                    base = Y(c) + dy
                    xa, ya = x1 + 0.2, base - height / 2
                    length = ((X(c) - xa) ** 2 + (Y(c) - ya) ** 2) ** 0.5
                    cands.append((length, x1, base, xa, ya))
            cands.sort()
            best_leader = None
            for length, x1, base, xa, ya in cands:
                if best_leader is not None and length > best_leader[0]:
                    break                 # no longer candidate can be better
                cx = (x1 - width, base - height, x1, base)
                # inclined leader line (>= 25 degrees), so it does not look like a branch
                if abs(Y(c) - ya) < 0.47 * abs(X(c) - xa) or abs(Y(c) - ya) < 0.4:
                    continue
                if n_touch(cx, boxes) or n_touch(cx, obstacles) or touches_leader(cx):
                    continue
                if n_touch((xa - 0.12, ya - 0.12, xa + 0.12, ya + 0.12), obstacles):
                    continue              # the leader line may not start right on a tree line
                n_pts = max(8, int(length / 0.05))
                ok, crossed = True, set()
                for kk in range(1, n_pts):
                    tx = xa + (X(c) - xa) * kk / n_pts; ty = ya + (Y(c) - ya) * kk / n_pts
                    pb = (tx, ty, tx, ty)
                    if n_touch(pb, boxes) or (((tx - X(c)) ** 2 + (ty - Y(c)) ** 2) ** 0.5 >= 0.3
                                              and touches_leader(pb, 0.12)):
                        ok = False; break
                    if ((tx - X(c)) ** 2 + (ty - Y(c)) ** 2) ** 0.5 < 0.3:
                        continue
                    for idx, o in enumerate(obstacles):
                        if o[0] - 0.05 <= tx <= o[2] + 0.05 and o[1] - 0.05 <= ty <= o[3] + 0.05:
                            crossed.add(idx)
                if not ok:
                    continue
                cost_l = length + 4.0 * len(crossed)
                if best_leader is None or cost_l < best_leader[0]:
                    best_leader = (cost_l, (cx, base, x1, xa, ya))
            if best_leader:
                found = best_leader[1]
            if found:
                box, base, x1, xa, ya = found
                ax.plot([xa, X(c)], [ya, Y(c)], color="#8C8C8C", lw=0.25, zorder=5.5)
                store_leader(xa, ya, X(c), Y(c))
                print("  with leader line:", txt, "y=%.1f mm" % Y(c))
            else:
                cost, box, base, x1 = best
                overlapping += 1
                print("  still touching:", txt, "y=%.1f mm" % Y(c))
        boxes.append(box)
        ax.text(x1, base, txt, fontsize=SIZE_SUP, ha="right", va="baseline",
                color="#222222", zorder=6)
    if overlapping:
        print("  warning: %d support labels still touch something" % overlapping)

    # --- leaf labels and metadata columns -----------------------------------
    for f in leaves:
        yy = Y(f)
        # dotted line from the tip to the label (easier to read)
        ax.plot([X(f) + 0.3, x_label - 0.4], [yy, yy], color="#BBBBBB",
                lw=0.25, ls=(0, (1, 1.5)), zorder=1)
        if f.name.startswith("ISO_"):
            code = isolate_code(f.name)
            txt = code.replace("_", "-") + ("†" if f.name == GENOME_ISOLATE else "")
            num = str(int(f.name.split("_")[1]))
            if num in SELECTED:
                ax.plot(x_mark, yy, marker="*", ms=3.6, color="black", mec="none", zorder=6)
            elif num in SCREENED:
                ax.plot(x_mark, yy, marker="^", ms=2.0, color="black", mec="none", zorder=6)
            ax.text(x_label, yy, txt, fontsize=SIZE_TIP, fontweight="bold",
                    va="center", ha="left", zorder=6)
            o, e = organ_state(code)
            if o:
                ax.add_patch(Rectangle((x_organ - 0.9, yy - 0.62), 1.8, 1.24,
                                       facecolor=ORGAN_COLOUR[o], lw=0, zorder=6))
                ax.add_patch(Rectangle((x_state - 0.9, yy - 0.62), 1.8, 1.24,
                                       facecolor=STATE_COLOUR[e], lw=0, zorder=6))
        else:
            ax.text(x_label, yy, reference_mathtext(f.name), fontsize=SIZE_TIP,
                    va="center", ha="left", zorder=6)

    # column headers
    for xx, txt in ((x_organ, T["col_organ"]), (x_state, T["col_state"])):
        ax.text(xx, TOP - 1.5, txt, fontsize=SIZE_LAB - 0.8, rotation=90,
                ha="center", va="bottom")

    # --- scale bar ---------------------------------------------------------
    yb = HEIGHT_MM - BOTTOM + 6
    bar = 0.05
    xb = X0_TREE + 2
    ax.plot([xb, xb + bar * scale], [yb, yb], color="black", lw=0.8)
    ax.text(xb, yb + 1.2, "0,05 " + T["scale"] if language == "PT" else "0.05 " + T["scale"],
            fontsize=SIZE_LAB - 0.6, ha="left", va="top")

    # --- legend ------------------------------------------------------------
    xl = X0_TREE + 38
    ax.text(xl, yb - 1.5, T["title_organ"], fontsize=SIZE_LAB, fontweight="bold", va="center")
    for i, k in enumerate(("R", "C", "F")):
        xx = xl + i * 13
        ax.add_patch(Rectangle((xx, yb + 0.6), 2.0, 1.4, facecolor=ORGAN_COLOUR[k], lw=0))
        ax.text(xx + 2.8, yb + 1.3, T["organ"][k], fontsize=SIZE_LAB, va="center")
    xl2 = xl + 46
    ax.text(xl2, yb - 1.5, T["title_state"], fontsize=SIZE_LAB, fontweight="bold", va="center")
    for i, k in enumerate(("AC", "AM")):
        xx = xl2 + i * 13
        ax.add_patch(Rectangle((xx, yb + 0.6), 2.0, 1.4, facecolor=STATE_COLOUR[k], lw=0))
        ax.text(xx + 2.8, yb + 1.3, T["state"][k], fontsize=SIZE_LAB, va="center")
    ax.text(xl, yb + 5.4, T["support"][SUPPORT_RULE], fontsize=SIZE_LAB - 0.6, va="center")
    ax.text(xl, yb + 8.4, T["isolate"] + T["type_strain"] + T["genome"],
            fontsize=SIZE_LAB - 0.6, va="center")
    ax.plot(xl + 0.8, yb + 11.6, marker="^", ms=2.0, color="black", mec="none")
    tt = ax.text(xl + 2.4, yb + 11.6, T["screened"] + ";", fontsize=SIZE_LAB - 0.6, va="center")
    xs = xl + 2.4 + tt.get_window_extent(renderer=rend).width / fig.dpi * 25.4 + 2.0
    ax.plot(xs + 0.8, yb + 11.6, marker="*", ms=3.6, color="black", mec="none")
    ax.text(xs + 2.4, yb + 11.6, T["selected"], fontsize=SIZE_LAB - 0.6, va="center")

    os.makedirs(folder, exist_ok=True)
    out = os.path.join(folder, "Figure_tree_16S_full_%s" % language)
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".svg")
    fig.savefig(out + ".jpg", dpi=600, pil_kwargs={"quality": 95})
    plt.close(fig)
    print("written:", out + ".pdf/.svg/.jpg")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    folder = sys.argv[2] if len(sys.argv) > 2 else "."
    for language in ("PT", "EN"):
        draw(sys.argv[1], language, folder)
