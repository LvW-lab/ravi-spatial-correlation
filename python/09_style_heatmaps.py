#!/usr/bin/env python3
"""
09_style_heatmaps.py

Publication-styled figures from the tables written by 07_geneset_correlations.R.
Reads only TSV output, so it never recomputes anything and can be re-run freely
while iterating on style.

Reads   results/tables/07_meta.tsv          (all pair statistics)
        results/tables/07_cor_matrix_*.tsv  (optional, for the primary set list)
Writes  results/figures/09_*.pdf / .png

Conventions kept identical to 08_correlation_heatmaps.R so the two agree:
  * dot AREA encodes |r|, dot FILL encodes signed r
  * ONE clustering, shared across panels, so a block that fades between panels
    is visibly the same block
  * gene-overlap pairs are drawn and marked, never hidden
  * each panel carries the significance test that belongs to it - raw and
    adjusted against zero across patients, delta against the compositional null
  * size and colour share one limit, so the two legends cannot contradict

What this adds over the R version, and why:
  * a family colour strip down the margin, so the reader sees at a glance
    whether a block is one family of gene sets correlating with itself - the
    single most common way these matrices mislead
  * dendrograms drawn to scale rather than as decoration
  * per-panel or shared colour limits, stated in the subtitle either way

Examples
    python3 09_style_heatmaps.py --matrices raw adj delta
    python3 09_style_heatmaps.py --matrices delta --triangle full --dpi 600
    python3 09_style_heatmaps.py --focus BIOCARTA_INTEGRIN_PATHWAY PROLIFERATION
    python3 09_style_heatmaps.py --drop-sets ITG_MYELOID --lim-mode informative
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

try:
    from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage
    from scipy.spatial.distance import squareform
    HAVE_SCIPY = True
except ImportError:  # ordering falls back to input order
    HAVE_SCIPY = False


# --------------------------------------------------------------------------
# estimands, and the test that belongs to each
# --------------------------------------------------------------------------
META_COL = {
    "raw": "mean_r_raw",
    "adj": "mean_r_adj",
    "delta": "delta_r",
    "smooth": "mean_smooth_raw",
    "smoothadj": "mean_smooth_adj",
    "local": "mean_local_raw",
    "localadj": "mean_local_adj",
    "disatt": "mean_r_raw_disatt",
}
PVAL_COL = {
    "raw": "p_raw_bh", "adj": "p_adj_bh", "delta": "p_vs_null_bh",
    "smooth": "p_raw_bh", "smoothadj": "p_adj_bh",
    "local": "p_raw_bh", "localadj": "p_adj_bh", "disatt": "p_raw_bh",
}
TITLES = {
    "raw": "Unadjusted",
    "adj": "Purity- and depth-adjusted",
    "delta": "Adjusted minus compositional null",
    "smooth": "Spatially smoothed, unadjusted",
    "smoothadj": "Spatially smoothed, adjusted",
    "local": "Geographically weighted local correlation",
    "disatt": "Unadjusted, disattenuated",
    "localadj": "Geographically weighted local, adjusted",
}

# Set families. Order matters: first match wins.
FAMILIES = [
    ("Integrin (curated)", r"^ITG_(TUMOUR_ECM|MYELOID)$", "#B2182B"),
    ("Integrin (pathway)", r"INTEGRIN", "#EF8A62"),
    ("Hallmark",           r"^HALLMARK_", "#7B3294"),
    ("Neftel state",       r"^(MES1|MES2|AC|OPC|NPC1|NPC2)$", "#2166AC"),
    ("Ravi regional",      r"^(Radial_Glia|Reactive_Immune|Reactive_Hypoxia|Regional_NPC|Regional_OPC)$", "#1B7837"),
    ("Proliferation",      r"PROLIFERATION", "#D6604D"),
    ("Other curated",      r".", "#7F7F7F"),
]

PALETTE = ["#2166AC", "#67A9CF", "#D1E5F0", "#F7F7F7",
           "#FDDBC7", "#EF8A62", "#B2182B"]
CMAP = LinearSegmentedColormap.from_list("corr", PALETTE, N=256)


def family_of(name: str):
    for label, pattern, colour in FAMILIES:
        if re.search(pattern, name):
            return label, colour
    return "Other", "#7F7F7F"


def stars(p) -> str:
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return ""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


# --------------------------------------------------------------------------
# data
# --------------------------------------------------------------------------
def to_matrix(meta: pd.DataFrame, column: str, sets: list[str]) -> np.ndarray:
    idx = {s: i for i, s in enumerate(sets)}
    m = np.full((len(sets), len(sets)), np.nan)
    np.fill_diagonal(m, 1.0)
    if column not in meta.columns:
        return None
    for a, b, v in zip(meta["set_a"], meta["set_b"], meta[column]):
        if a in idx and b in idx:
            m[idx[a], idx[b]] = v
            m[idx[b], idx[a]] = v
    return m


def order_sets(m: np.ndarray, sets: list[str]):
    """Ward linkage on 1 - r, so anticorrelated sets sit far apart rather than
    being folded together by an absolute value."""
    if not HAVE_SCIPY or len(sets) < 3:
        return list(range(len(sets))), None
    d = 1.0 - np.nan_to_num(m, nan=0.0)
    d = (d + d.T) / 2.0
    np.fill_diagonal(d, 0.0)
    d[d < 0] = 0.0
    Z = linkage(squareform(d, checks=False), method="ward")
    return list(leaves_list(Z)), Z


# --------------------------------------------------------------------------
# drawing
# --------------------------------------------------------------------------
def style_axes(ax, sets, rotation=45):
    n = len(sets)
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(sets, rotation=rotation, ha="right", fontsize=7)
    ax.set_yticklabels(sets, fontsize=7)
    ax.set_xlim(-0.6, n - 0.4)
    ax.set_ylim(n - 0.4, -0.6)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    ax.set_axisbelow(True)
    ax.grid(True, color="#EDEDED", linewidth=0.5)


def family_strip(axs, sets):
    """Colour bar naming each set's family, so a block that is really one family
    correlating with itself is identifiable without reading every label. Drawn
    in its own axes on the right, where the lower triangle leaves space, so it
    never collides with the tick labels on the left."""
    n = len(sets)
    for i, s in enumerate(sets):
        axs.add_patch(plt.Rectangle((0, i - 0.5), 1, 1.0,
                                    color=family_of(s)[1], lw=0))
    axs.set_xlim(0, 1)
    axs.set_ylim(n - 0.4, -0.6)
    axs.set_axis_off()


def legends(fig, ax, lim, brks, size_label, show_sig, glyph, sets_in_plot):
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=np.sqrt(area_for(b, lim)),
                      markerfacecolor="none", markeredgecolor="#444444",
                      label=f"{b:.2f}") for b in brks]
    leg1 = ax.legend(handles=handles, title=size_label, loc="upper left",
                     bbox_to_anchor=(1.13, 1.0), frameon=False,
                     labelspacing=1.1, fontsize=7, title_fontsize=8)
    ax.add_artist(leg1)

    fam_labels, seen = [], set()
    for s_ in sets_in_plot:
        lbl, col = family_of(s_)
        if lbl in seen:
            continue
        seen.add(lbl)
        fam_labels.append(Line2D([], [], marker="s", linestyle="none",
                                 markersize=6, markerfacecolor=col,
                                 markeredgecolor="none", label=lbl))
    extra = []
    if show_sig:
        extra.append(Line2D([], [], marker="o", linestyle="none", markersize=7,
                            markerfacecolor="none", markeredgecolor="black",
                            markeredgewidth=1.2, label="p$_{BH}$ < 0.05"))
    # A bare label rather than a marker: an arbitrary glyph like "#" is not a
    # valid mathtext marker and raises at draw time.
    extra.append(Patch(facecolor="none", edgecolor="none",
                       label=f"'{glyph}' = shared genes"))
    ax.legend(handles=fam_labels + extra, loc="lower left",
              bbox_to_anchor=(1.13, 0.0), frameon=False, fontsize=7)


def area_for(r, lim, max_area=260.0):
    """Dot AREA proportional to |r|, matching scale_size_area in the R version:
    a dot twice the area really is twice the correlation."""
    return max_area * np.clip(np.abs(r) / lim, 0, 1)


def dot_matrix(m, sets, pvals, overlap, lim, title, subtitle, out,
               triangle="lower", show_diagonal=False, glyph="#",
               show_sig=True, dpi=300, dendro=None):
    n = len(sets)
    side = max(6.0, 0.44 * n + 2.5)
    fig = plt.figure(figsize=(side + 2.4, side + 1.0))

    # Grid: optional dendrogram row on top, matrix, then a narrow family strip
    # column on the right. Sharing the gridspec column keeps the dendrogram
    # leaves aligned to the matrix columns.
    if dendro is not None:
        gs = fig.add_gridspec(2, 2, height_ratios=[0.14, 1],
                              width_ratios=[1, 0.022], hspace=0.015, wspace=0.012)
        axd = fig.add_subplot(gs[0, 0])
        dendrogram(dendro, ax=axd, color_threshold=0,
                   above_threshold_color="#9E9E9E", no_labels=True)
        # scipy places leaf i at x = 10i + 5; match the matrix limits exactly.
        axd.set_xlim(-0.6 * 10 + 5, (n - 0.4) * 10 + 5)
        axd.set_axis_off()
        ax = fig.add_subplot(gs[1, 0])
        axs = fig.add_subplot(gs[1, 1])
    else:
        gs = fig.add_gridspec(1, 2, width_ratios=[1, 0.022], wspace=0.012)
        ax = fig.add_subplot(gs[0, 0])
        axs = fig.add_subplot(gs[0, 1])

    xs, ys, rs, cs, edges, lws, ann = [], [], [], [], [], [], []
    for i in range(n):
        for j in range(n):
            if not show_diagonal and i == j:
                continue
            if triangle == "lower" and j > i:
                continue
            v = m[i, j]
            if not np.isfinite(v):
                continue
            xs.append(j); ys.append(i)
            rs.append(area_for(v, lim)); cs.append(np.clip(v, -lim, lim))
            sig = show_sig and np.isfinite(pvals[i, j]) and pvals[i, j] < 0.05
            edges.append("#111111" if sig else "#BBBBBB")
            lws.append(1.1 if sig else 0.4)
            if overlap[i, j]:
                ann.append((j, i))

    ax.scatter(xs, ys, s=rs, c=cs, cmap=CMAP, vmin=-lim, vmax=lim,
               edgecolors=edges, linewidths=lws, zorder=3)
    for (x, y) in ann:
        ax.text(x, y, glyph, ha="center", va="center", fontsize=6.5,
                color="#111111", fontweight="bold", zorder=4)

    style_axes(ax, sets)
    family_strip(axs, sets)

    sm = plt.cm.ScalarMappable(cmap=CMAP, norm=plt.Normalize(-lim, lim))
    cax = ax.inset_axes([1.09, 0.40, 0.018, 0.26])
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label("correlation", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    cb.outline.set_visible(False)

    brks = list(np.linspace(lim / 4, lim, 4))
    legends(fig, ax, lim, brks, "|r|", show_sig, glyph, sets)

    #fig.suptitle(title, fontsize=13, fontweight="bold", x=0.012, ha="left", y=0.985)
    #fig.text(0.012, 0.958, subtitle, fontsize=8.5, color="#555555", ha="left")
    fig.savefig(out, bbox_inches="tight", dpi=dpi)
    fig.savefig(str(out).replace(".pdf", ".png"), bbox_inches="tight", dpi=dpi)
    plt.close(fig)
    print(f"wrote {out.name}")


def focus_strip(meta, column, pcol, focus, sets, order_by, lim_mode, out,
                glyph="#", dpi=300, title="", jac_mark=0.1, ovl_mark=0.25):
    """Focus sets as rows, every other set as columns, ordered by one focus
    set's correlation. Answers 'what does X track?' directly."""
    cols = [s for s in sets if s not in focus]
    sub = {}
    for f in focus:
        vals, ps, ovl = [], [], []
        for c in cols:
            row = meta[((meta.set_a == f) & (meta.set_b == c)) |
                       ((meta.set_a == c) & (meta.set_b == f))]
            if row.empty:
                vals.append(np.nan); ps.append(np.nan); ovl.append(False); continue
            vals.append(float(row[column].iloc[0]))
            ps.append(float(row[pcol].iloc[0]) if pcol in row else np.nan)
            j = float(row["jaccard"].iloc[0]) if "jaccard" in row else 0.0
            o = float(row["overlap_coef"].iloc[0]) if "overlap_coef" in row else 0.0
            ovl.append((j > jac_mark) or (o > ovl_mark))
        sub[f] = (np.array(vals), np.array(ps), np.array(ovl))

    order = np.argsort(-np.nan_to_num(sub[order_by][0], nan=-9))
    cols = [cols[i] for i in order]
    for f in focus:
        v, p, o = sub[f]
        sub[f] = (v[order], p[order], o[order])

    pool = np.concatenate([sub[f][0] for f in focus])
    if lim_mode == "informative":
        keep = ~np.concatenate([sub[f][2] for f in focus])
        pool = pool[keep]
    pool = pool[np.isfinite(pool)]
    lim = max(0.05, float(np.ceil(np.nanmax(np.abs(pool)) * 50) / 50)) if pool.size else 1.0

    fig, ax = plt.subplots(figsize=(max(8, 0.3 * len(cols) + 3),
                                    1.6 + 0.4 * len(focus)))
    for yi, f in enumerate(focus):
        v, p, o = sub[f]
        y = len(focus) - 1 - yi
        sig = np.isfinite(p) & (p < 0.05)
        ax.scatter(range(len(cols)), [y] * len(cols), s=area_for(v, lim, 300),
                   c=np.clip(v, -lim, lim), cmap=CMAP, vmin=-lim, vmax=lim,
                   edgecolors=np.where(sig, "#111111", "#BBBBBB"),
                   linewidths=np.where(sig, 1.2, 0.4), zorder=3)
        for xi in np.where(o)[0]:
            ax.text(xi, y, glyph, ha="center", va="center", fontsize=6.5,
                    color="#111111", fontweight="bold", zorder=4)
        for xi in np.where(sig)[0]:
            ax.text(xi, y + 0.32, stars(p[xi]), ha="center", va="bottom", fontsize=6)

    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(focus)))
    ax.set_yticklabels(list(reversed(focus)), fontsize=8)
    ax.set_xlim(-0.7, len(cols) - 0.3)
    ax.set_ylim(-0.6, len(focus) - 0.4)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    ax.set_axisbelow(True)
    ax.grid(True, axis="x", color="#EDEDED", linewidth=0.5)

    sm = plt.cm.ScalarMappable(cmap=CMAP, norm=plt.Normalize(-lim, lim))
    cax = ax.inset_axes([1.01, 0.15, 0.012, 0.7])
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label("r", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    cb.outline.set_visible(False)

    #ax.set_title(title, fontsize=11, fontweight="bold", loc="left", pad=14)
    #ax.text(0, 1.02,
    #        f"ordered by {order_by} (most positive to most negative)  |  "
    #        f"scale ±{lim:g} (this panel)  |  '{glyph}' = shared genes",
   #         transform=ax.transAxes, fontsize=7.5, color="#555555", va="bottom")
    fig.savefig(out, bbox_inches="tight", dpi=dpi)
    fig.savefig(str(out).replace(".pdf", ".png"), bbox_inches="tight", dpi=dpi)
    plt.close(fig)
    print(f"wrote {out.name}")


# --------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", default=None, help="results/tables directory")
    ap.add_argument("--figures", default=None, help="results/figures directory")
    ap.add_argument("--adj-mode", default="both",
                    help="which 07 run to read (both|purity|depth|none)")
    ap.add_argument("--matrices", nargs="+", default=["raw", "adj", "delta"],
                    choices=list(META_COL))
    ap.add_argument("--sets", nargs="*", default=None, help="explicit whitelist")
    ap.add_argument("--add-sets", nargs="*", default=[])
    ap.add_argument("--drop-sets", nargs="*", default=[])
    ap.add_argument("--focus", nargs="*",
                    default=["BIOCARTA_INTEGRIN_PATHWAY", "PROLIFERATION"])
    ap.add_argument("--order-on", default="adj")
    ap.add_argument("--triangle", default="lower", choices=["lower", "full"])
    ap.add_argument("--show-diagonal", action="store_true")
    ap.add_argument("--lim-mode", default="full", choices=["full", "informative"])
    ap.add_argument("--jaccard-mark", type=float, default=0.10)
    ap.add_argument("--overlap-coef-mark", type=float, default=0.25)
    ap.add_argument("--glyph", default="#")
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--no-dendrogram", action="store_true")
    args = ap.parse_args()

    here = Path(__file__).resolve().parent
    proj = here.parent if here.name in ("R", "python", "scripts") else here
    tabs = Path(args.tables) if args.tables else proj / "results" / "tables"
    figs = Path(args.figures) if args.figures else proj / "results" / "figures"
    figs.mkdir(parents=True, exist_ok=True)

    sfx = "" if args.adj_mode == "both" else f"_{args.adj_mode}"
    meta_path = tabs / f"07_meta{sfx}.tsv"
    if not meta_path.exists():
        sys.exit(f"not found: {meta_path}\nRun 07_geneset_correlations.R first.")
    meta = pd.read_csv(meta_path, sep="\t")
    print(f"read {meta_path} ({len(meta)} pairs)")

    scored = sorted(set(meta.set_a) | set(meta.set_b))
    if args.sets:
        want = list(args.sets)
    else:
        prim = tabs / f"07_cor_matrix_adj{sfx}.tsv"
        want = (pd.read_csv(prim, sep="\t").iloc[:, 0].tolist()
                if prim.exists() else scored)
    want = [s for s in dict.fromkeys(want + list(args.add_sets))
            if s not in set(args.drop_sets)]
    missing = [s for s in want if s not in scored]
    if missing:
        print("NOT AVAILABLE (rerun 07): " + ", ".join(missing))
    want = [s for s in want if s in scored]
    if len(want) < 2:
        sys.exit("fewer than 2 usable sets")

    mats, pmats = {}, {}
    for nm in args.matrices:
        m = to_matrix(meta, META_COL[nm], want)
        if m is None:
            print(f"skipping '{nm}': {META_COL[nm]} not in 07_meta.tsv")
            continue
        mats[nm] = m
        pc = PVAL_COL.get(nm)
        pm = to_matrix(meta, pc, want) if pc in meta.columns else None
        pmats[nm] = pm if pm is not None else np.full_like(m, np.nan)
    if not mats:
        sys.exit("no matrices could be built")

    jac = to_matrix(meta, "jaccard", want)
    ovc = to_matrix(meta, "overlap_coef", want)
    overlap = np.zeros_like(mats[list(mats)[0]], dtype=bool)
    if jac is not None:
        overlap |= np.nan_to_num(jac, nan=0) > args.jaccard_mark
    if ovc is not None:
        overlap |= np.nan_to_num(ovc, nan=0) > args.overlap_coef_mark
    np.fill_diagonal(overlap, False)
    print(f"{int(overlap.sum() / 2)} pair(s) flagged as sharing genes")

    base = args.order_on if args.order_on in mats else list(mats)[0]
    idx, Z = order_sets(mats[base], want)
    sets_ord = [want[i] for i in idx]
    if Z is None and not HAVE_SCIPY:
        print("scipy unavailable - keeping input order, no dendrogram")
    print(f"ordering from '{base}'")
    pd.DataFrame({"position": range(1, len(sets_ord) + 1), "set": sets_ord,
                  "family": [family_of(s)[0] for s in sets_ord]}
                 ).to_csv(tabs / f"09_cluster_order{sfx}.tsv", sep="\t", index=False)

    def reorder(m):
        return m[np.ix_(idx, idx)]

    pool = np.concatenate([reorder(m)[~np.eye(len(want), dtype=bool)]
                           for m in mats.values()])
    if args.lim_mode == "informative":
        mask = np.concatenate([reorder(overlap)[~np.eye(len(want), dtype=bool)]
                               for _ in mats])
        pool = pool[~mask]
    pool = pool[np.isfinite(pool)]
    lim = min(1.0, max(0.05, float(np.ceil(np.nanmax(np.abs(pool)) * 20) / 20)))
    off = ~np.eye(len(want), dtype=bool)   # the diagonal is 1.0 by definition
    n_clip = int(sum(np.nansum(np.abs(reorder(m)[off]) > lim)
                     for m in mats.values()) / 2)
    print(f"scale limits ±{lim:g} (lim-mode={args.lim_mode})")
    if n_clip:
        print(f"NOTE: {n_clip} pair(s) clipped in both colour and size")

    for nm, m in mats.items():
        sub = (f"n = 12 patients  |  area = |r|, fill = signed r  |  "
               f"scale ±{lim:g}  |  '{args.glyph}' = shared genes"
               + ("  |  ring = p$_{BH}$ < 0.05" if np.isfinite(pmats[nm]).any() else ""))
        dot_matrix(reorder(m), sets_ord, reorder(pmats[nm]), reorder(overlap),
                   lim, TITLES.get(nm, nm), sub,
                   figs / f"09_dot_{nm}{sfx}.pdf",
                   triangle=args.triangle, show_diagonal=args.show_diagonal,
                   glyph=args.glyph, dpi=args.dpi,
                   dendro=None if args.no_dendrogram else Z)

    focus = [f for f in args.focus if f in want]
    if focus:
        for order_by in focus:
            for nm in mats:
                pcol = PVAL_COL.get(nm, "p_vs_null_bh")
                if pcol not in meta.columns:
                    pcol = "p_vs_null_bh"
                tag = re.sub(r"[^A-Za-z0-9]+", "", order_by).lower()
                focus_strip(meta, META_COL[nm], pcol, focus, sets_ord, order_by,
                            args.lim_mode, figs / f"09_focus_{tag}_{nm}{sfx}.pdf",
                            glyph=args.glyph, dpi=args.dpi,
                            title=TITLES.get(nm, nm),
                            jac_mark=args.jaccard_mark,
                            ovl_mark=args.overlap_coef_mark)
    elif args.focus:
        print("no focus sets present in the drawn matrix - skipping strips")

    print(f"done. figures in {figs}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
