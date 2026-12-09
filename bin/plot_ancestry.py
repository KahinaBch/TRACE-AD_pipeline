#!/usr/bin/env python3
"""Figures for one cohort run, from the files already in the results folder.

  <cohort>_<chr>.pca_global              PC1 vs PC2, coloured by global ancestry
  <cohort>_<protein>.pca_local_<variant> PC1 vs PC2, coloured by local ancestry at the variant
  <cohort>_<protein>.confusion_<variant> local ancestry of each haplotype at the variant
                                         vs global ancestry of its carrier
each as .png and .pdf.

Definitions (as in the earlier Preliminary_Analysis_* scripts):
  global ancestry  the ancestry with the highest proportion in FLARE's
                   global.anc.gz (an average over this chromosome only)
  local ancestry   per participant: the ancestry of both haplotypes if they
                   agree, "Mixed" if they differ, "NA" if not resolved

Participant IDs must be 1..N in every input (PSEUDONYMISE): the script stops,
writing nothing, if any table carries other IDs.
"""
import argparse
import csv
import gzip
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

# One colour and one marker per ancestry, the same in every figure and every
# cohort (the marker keeps groups apart for colour-blind readers and in print).
STYLE = {
    "AFR": ("#257de0", "o"), "AMR": ("#f47230", "s"), "CSA": ("#00b894", "^"),
    "EAS": ("#f2a600", "D"), "EUR": ("#ee7fac", "v"), "MID": ("#008a17", "P"),
    "OCE": ("#6a4ce2", "X"), "SAS": ("#ec4647", "<"),
    "Mixed": ("#666666", "*"), "NA": ("#b0b0b0", "x"),
}
SIZE = {"*": 36, "x": 22}  # marker area where the default (16) reads too small
OTHER_MARKERS = ["h", ">", "p", "d", "8"]  # ancestry labels from another panel
TEXT, TEXT_2, GRID = "#191919", "#666666", "#e6e6e6"
BLUES = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": GRID, "axes.labelcolor": TEXT, "text.color": TEXT,
    "xtick.color": TEXT_2, "ytick.color": TEXT_2, "axes.titlesize": 11, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "pdf.fonttype": 42, "savefig.dpi": 200,
})


def style(cat):
    if cat not in STYLE:
        k = len([c for c in STYLE if c not in ("Mixed", "NA")]) - 8
        STYLE[cat] = ("#3d3d3d", OTHER_MARKERS[k % len(OTHER_MARKERS)])
    return STYLE[cat]


def check_ids(name, ids):
    if ids != [str(k) for k in range(1, len(ids) + 1)]:
        raise SystemExit(f"ERROR: participant IDs in {name} are not 1..N: original IDs may be present. "
                         "Nothing written.")


def read_global(path):
    with gzip.open(path, "rt") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    ancestries = rows[0][1:]
    dominant = {}
    for r in rows[1:]:
        values = [float(x) for x in r[1:]]
        dominant[r[0]] = ancestries[values.index(max(values))]
    return [r[0] for r in rows[1:]], ancestries, dominant


def read_local(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    labels = [c[:-len("_hap0_anc")] for c in rows[0] if c.endswith("_hap0_anc")] if rows else []
    return [r["participant_id"] for r in rows], labels, {r["participant_id"]: r for r in rows}


def read_pcs(eigenvec, eigenval):
    with open(eigenvec, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    head = [h.lstrip("#") for h in rows[0]]
    iid, pc1, pc2 = head.index("IID"), head.index("PC1"), head.index("PC2")
    pcs = {r[iid]: (float(r[pc1]), float(r[pc2])) for r in rows[1:]}
    values = [float(x) for x in open(eigenval).read().split()]
    return [r[iid] for r in rows[1:]], pcs, values


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(f"{name}.{ext}", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def pca_figure(pcs, eigenvalues, category, order, title, subtitle, name):
    counts = Counter(category.values())
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    # biggest groups first, so smaller ones stay visible on top
    for cat in sorted(counts, key=lambda c: (-counts[c], c)):
        ids = [s for s, c in category.items() if c == cat]
        colour, marker = style(cat)
        ring = {"linewidths": 0.8} if marker == "x" else {"edgecolors": "white", "linewidths": 0.4}
        ax.scatter([pcs[s][0] for s in ids], [pcs[s][1] for s in ids], s=SIZE.get(marker, 16), c=colour,
                   marker=marker, alpha=0.8, zorder=2, **ring)
    handles = [plt.Line2D([], [], ls="", marker=style(c)[1], color=style(c)[0], markersize=6,
                          markeredgecolor=style(c)[0] if style(c)[1] == "x" else "white",
                          markeredgewidth=0.8 if style(c)[1] == "x" else 0.4, label=f"{c}  (n={counts[c]:,})")
               for c in order if counts[c]]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False,
              labelcolor=TEXT, handletextpad=0.3)
    ax.set_xlabel(f"PC1 (eigenvalue {eigenvalues[0]:.2f})")
    ax.set_ylabel(f"PC2 (eigenvalue {eigenvalues[1]:.2f})")
    ax.grid(color=GRID, linewidth=0.6, zorder=0)
    ax.tick_params(length=0)
    ax.set_title(title, pad=22)
    ax.text(0, 1.015, subtitle, transform=ax.transAxes, color=TEXT_2, va="bottom")
    save(fig, name)


def confusion_figure(pairs, ancestries, label, args, name):
    rows = ancestries + sorted({l for l, _ in pairs} - set(ancestries))
    cols = ancestries
    n = {(r, c): 0 for r in rows for c in cols}
    for local, glob in pairs:
        n[(local, glob)] += 1
    row_total = {r: sum(n[(r, c)] for c in cols) for r in rows}
    col_total = {c: sum(n[(r, c)] for r in rows) for c in cols}
    # 0 is drawn as an empty (grey) cell, apart from the colour scale's small percentages
    pct = [[100 * n[(r, c)] / row_total[r] if n[(r, c)] else float("nan") for c in cols] for r in rows]
    agree = 100 * sum(n[(a, a)] for a in ancestries) / len(pairs)

    cmap = LinearSegmentedColormap.from_list("blues", BLUES)
    cmap.set_bad("#f2f2f2")
    fig, ax = plt.subplots(figsize=(1.0 * len(cols) + 2.4, 0.62 * len(rows) + 1.9))
    im = ax.imshow(pct, cmap=cmap, vmin=0, vmax=100, aspect="auto")
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            if n[(r, c)]:
                ax.text(j, i, f"{pct[i][j]:.0f}%\n{n[(r, c)]:,}", ha="center", va="center", fontsize=8,
                        color="white" if pct[i][j] >= 55 else TEXT)
    ax.set_xticks(range(len(cols)), [f"{c}\n(n={col_total[c]:,})" for c in cols])
    ax.set_yticks(range(len(rows)), [f"{r} (n={row_total[r]:,})" for r in rows])
    ax.tick_params(which="both", length=0)
    ax.set_xticks([x - 0.5 for x in range(1, len(cols))], minor=True)
    ax.set_yticks([y - 0.5 for y in range(1, len(rows))], minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    for side in ax.spines.values():
        side.set_visible(False)
    ax.set_xlabel(f"Global ancestry of the carrier (highest FLARE proportion, chr{args.chrom})")
    ax.set_ylabel(f"Local ancestry of the haplotype at {label}")
    ax.set_title(f"{args.cohort} {args.protein} {label}: local vs global ancestry", pad=22)
    ax.text(0, 1.015, f"{len(pairs):,} haplotypes; local = global for {agree:.1f}%. "
            "Each row sums to 100%; grey cells are 0.", transform=ax.transAxes, color=TEXT_2, va="bottom")
    bar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    bar.set_label("% of the row's haplotypes", color=TEXT_2)
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0)
    save(fig, name)
    return agree


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--global", dest="global_anc", required=True, help="FLARE .global.anc.gz")
    ap.add_argument("--local", required=True, help="<cohort>_<protein>.local_ancestry.tsv")
    ap.add_argument("--eigenvec", required=True)
    ap.add_argument("--eigenval", required=True)
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--protein", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--notes", default="plots_notes.tsv")
    args = ap.parse_args()

    g_ids, ancestries, dominant = read_global(args.global_anc)
    l_ids, labels, local = read_local(args.local)
    p_ids, pcs, eigenvalues = read_pcs(args.eigenvec, args.eigenval)
    for name, ids in ((args.global_anc, g_ids), (args.local, l_ids), (args.eigenvec, p_ids)):
        check_ids(name, ids)
    if not len(g_ids) == len(l_ids) == len(p_ids):
        raise SystemExit(f"ERROR: different numbers of participants: global {len(g_ids)}, "
                         f"local {len(l_ids)}, PCA {len(p_ids)}")
    ancestries = sorted(ancestries)
    order = ancestries + ["Mixed", "NA"]

    pca_figure(pcs, eigenvalues, dominant, order,
               f"{args.cohort}: PCA of chr{args.chrom}, coloured by global ancestry",
               f"{len(p_ids):,} participants; global ancestry = highest FLARE proportion on chr{args.chrom}",
               f"{args.cohort}_{args.chrom}.pca_global")

    notes = []
    for label in labels:
        haps = {s: (local[s][f"{label}_hap0_anc"], local[s][f"{label}_hap1_anc"]) for s in l_ids}
        pairs = [(a, dominant[s]) for s, hs in haps.items() for a in hs if a != "NA"]
        n_na = 2 * len(haps) - len(pairs)
        if not pairs:
            notes.append([label, 0, n_na, "NA", "not resolved: no figures"])
            continue
        agree = confusion_figure(pairs, ancestries, label, args,
                                 f"{args.cohort}_{args.protein}.confusion_{label}")
        person = {s: "NA" if "NA" in hs else hs[0] if hs[0] == hs[1] else "Mixed" for s, hs in haps.items()}
        pca_figure(pcs, eigenvalues, person, order,
                   f"{args.cohort}: PCA of chr{args.chrom}, coloured by local ancestry at {label}",
                   "Both haplotypes of the same ancestry: that ancestry; different: Mixed",
                   f"{args.cohort}_{args.protein}.pca_local_{label}")
        notes.append([label, len(pairs), n_na, f"{agree:.1f}", "confusion and PCA figures"])

    with open(args.notes, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["label", "haplotypes", "NA_haplotypes", "local_equals_global_pct", "detail"])
        w.writerows(notes)


if __name__ == "__main__":
    main()
