#!/usr/bin/env python3
"""Figures for one cohort run, from the files already in the results folder.

  <cohort>_<chr>.pca_global              PC1 vs PC2, coloured by global ancestry
  <cohort>_<protein>.pca_local_<variant> PC1 vs PC2, coloured by local ancestry at the variant
                                         (both haplotypes the same ancestry: that ancestry;
                                         different: Mixed)
  <cohort>_<protein>.pca_pair_<variant>  PC1 vs PC2, coloured by the pair of haplotype
                                         ancestries at the variant (Mixed in detail)
  <cohort>_<protein>.confusion_<variant> local ancestry of each haplotype at the variant
                                         vs global ancestry of its carrier
  <cohort>_<chr>.map_global              world map: one dot per ancestry, area = its mean
                                         share of the cohort's global ancestry
  <cohort>_<protein>.map_local_<variant> world map of the haplotype pairs at the variant:
                                         dots = same ancestry on both haplotypes, bridges =
                                         two different ancestries (area / width = % of participants)
each as .png and .pdf. Map scales are fixed, so maps of different cohorts compare directly.
FLARE's MID is written MENA.

Colours, markers, opacity and layout reproduce the earlier analysis scripts
(Preliminary_Analysis_PCA/plot_pca_mpl.py, plot_pca_apoe_local_mpl.py,
plot_pca_apoe_pair_mpl.py and Preliminary_Analysis_APOE_confusion/
plot_apoe_confusion_mpl.py), drawn as one panel per figure.

Definitions:
  global ancestry  the ancestry with the highest proportion in FLARE's
                   global.anc.gz (an average over this chromosome only)
  local ancestry   per haplotype, FLARE's call at the variant; participants
                   with an unresolved (NA) haplotype are left out of the
                   local and pair PCA, and NA haplotypes out of the confusion matrix

Participant IDs must be 1..N in every input (PSEUDONYMISE): the script stops,
writing nothing, if any table carries other IDs.
"""
import argparse
import csv
import gzip
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyArrowPatch  # noqa: E402

# --- styles of the earlier figures -------------------------------------------
CAT_ORDER = ["AFR", "AMR", "EAS", "EUR", "SAS", "CSA", "MID", "OCE"]
CAT_STYLE = {
    "AFR": dict(color="#2a78d6", marker="o", alpha=0.30),
    "AMR": dict(color="#eb6834", marker="^", alpha=0.30),
    "EAS": dict(color="#1baf7a", marker="s", alpha=0.80),
    "EUR": dict(color="#eda100", marker="D", alpha=0.30),
    "SAS": dict(color="#e87ba4", marker="x", alpha=0.85),
    "CSA": dict(color="#008300", marker="*", alpha=0.80),
    "MID": dict(color="#4a3aa7", marker="P", alpha=0.85),
    "OCE": dict(color="#e34948", marker="o", alpha=0.85, fillstyle="none"),
    "Mixed": dict(color="#52514e", marker="h"),  # two different ancestries, one per haplotype
}
OTHER_STYLE = dict(color="#898781", marker="d", alpha=0.85)  # ancestry label of another panel

PAIR_ORDER = ["EUR/EUR", "AFR/AFR", "AMR/EUR", "AFR/EUR", "AMR/AMR", "AFR/AMR", "EUR/MID", "CSA/EUR", "Other"]
PAIR_STYLE = {
    "EUR/EUR": dict(color="#eda100", marker="D"),
    "AFR/AFR": dict(color="#2a78d6", marker="o"),
    "AMR/EUR": dict(color="#e87ba4", marker="p"),
    "AFR/EUR": dict(color="#1baf7a", marker="s"),
    "AMR/AMR": dict(color="#eb6834", marker="^"),
    "AFR/AMR": dict(color="#4a3aa7", marker="P"),
    "EUR/MID": dict(color="#008300", marker="*"),
    "CSA/EUR": dict(color="#e34948", marker="v"),
    "Other":   dict(color="#898781", marker="h"),
}
DENSE_N = 150  # categories with at least this many people get the lighter fill (local, pair)

RAMP = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7", "#3987e5", "#2a78d6",
        "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b"]
CMAP = LinearSegmentedColormap.from_list("seq_blue", RAMP, N=256)

FIG_BG, AX_BG = "#f9f9f7", "#fcfcfb"
plt.rcParams.update({"pdf.fonttype": 42})


def cat_style(cat):
    return CAT_STYLE.get(cat, OTHER_STYLE)


def show(cat):
    """Label in the figures: FLARE's MID is written MENA (also inside pairs, e.g. EUR/MENA)."""
    return "/".join("MENA" if c == "MID" else c for c in cat.split("/"))


# --- inputs --------------------------------------------------------------------
def check_ids(name, ids):
    if ids != [str(k) for k in range(1, len(ids) + 1)]:
        raise SystemExit(f"ERROR: participant IDs in {name} are not 1..N: original IDs may be present. "
                         "Nothing written.")


def read_global(path):
    with gzip.open(path, "rt") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    ancestries = rows[0][1:]
    dominant, sums = {}, [0.0] * len(ancestries)
    for r in rows[1:]:
        values = [float(x) for x in r[1:]]
        dominant[r[0]] = ancestries[values.index(max(values))]
        sums = [s + v / sum(values) for s, v in zip(sums, values)]  # rescaled to sum to 1
    mean_pct = {a: 100 * s / (len(rows) - 1) for a, s in zip(ancestries, sums)}
    return [r[0] for r in rows[1:]], ancestries, dominant, mean_pct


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
    pve = [100 * v / sum(values) for v in values]  # % of the variance of the computed PCs
    return [r[iid] for r in rows[1:]], pcs, pve


# --- figures -------------------------------------------------------------------
def save(fig, name):
    fig.savefig(f"{name}.png", dpi=200, facecolor=fig.get_facecolor(), bbox_inches="tight")
    fig.savefig(f"{name}.pdf", facecolor=fig.get_facecolor(), bbox_inches="tight")
    plt.close(fig)


def legend_handle(st, label, present):
    if st.get("fillstyle") == "none":
        return Line2D([0], [0], marker=st["marker"], color="w", markerfacecolor="none",
                      markeredgecolor=st["color"], markersize=9, label=label, alpha=1 if present else 0.45)
    # line markers (x) have no face: draw them with their edge
    edge = st["color"] if st["marker"] in ("x", "+", "1", "2", "3", "4", "|", "_") else "none"
    return Line2D([0], [0], marker=st["marker"], color="w", markerfacecolor=st["color"],
                  markeredgecolor=edge, markersize=9, label=label, alpha=0.9 if present else 0.45)


def pca_figure(pcs, pve, category, order, styles, alpha_of, suptitle, panel, subtitle, name):
    """category: participant -> category. styles: category -> style dict.
    alpha_of: category -> opacity."""
    counts = Counter(category.values())
    labels = [show(c) if counts[c] else f"{show(c)} (n=0)" for c in order]
    # one-row legend as in the earlier figures: widen the figure if the legend needs it
    legend_width = sum(0.5 + 0.075 * len(lab) for lab in labels) + 0.4
    fig, ax = plt.subplots(figsize=(max(7.4, legend_width), 6.9), dpi=200)
    fig.patch.set_facecolor(FIG_BG)
    fig.suptitle(suptitle, fontsize=13, fontweight="bold", x=0.02, y=0.995, ha="left")

    # most numerous categories first (bottom), rarer on top
    for cat in sorted(counts, key=lambda c: -counts[c]):
        st = styles(cat)
        ids = [s for s, c in category.items() if c == cat]
        x, y = [pcs[s][0] for s in ids], [pcs[s][1] for s in ids]
        if st.get("fillstyle") == "none":
            kw = dict(facecolors="none", edgecolors=st["color"], linewidths=1.2)
        else:
            kw = dict(c=st["color"], edgecolors="none", linewidths=0.9)
        ax.scatter(x, y, marker=st["marker"], alpha=alpha_of(cat), s=26, **kw)

    ax.axhline(0, color="#e1e0d9", lw=1, zorder=0)
    ax.axvline(0, color="#e1e0d9", lw=1, zorder=0)
    ax.set_xlabel(f"PC1 ({pve[0]:.1f}% variance)", fontsize=10.5, color="#52514e")
    ax.set_ylabel(f"PC2 ({pve[1]:.1f}% variance)", fontsize=10.5, color="#52514e")
    ax.text(0.0, 1.10, panel, transform=ax.transAxes, fontsize=13, fontweight="bold", color="#0b0b0b")
    ax.text(0.0, 1.035, subtitle, transform=ax.transAxes, fontsize=9.5, color="#898781")
    ax.tick_params(labelsize=9, colors="#898781")
    for spine in ax.spines.values():
        spine.set_color("#c3c2b7")
    ax.set_facecolor(AX_BG)

    handles = [legend_handle(styles(c), lab, counts[c] > 0) for c, lab in zip(order, labels)]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.955), ncol=len(handles),
               frameon=True, fontsize=9.3, columnspacing=1.1, handletextpad=0.35)
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save(fig, name)


def rel_lum(rgb):
    def f(v):
        return v / 12.92 if v <= 0.03928 else ((v + 0.055) / 1.055) ** 2.4
    r, g, b = (f(v) for v in rgb[:3])
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def confusion_figure(pairs, cats, label, args, name):
    """pairs: (local ancestry of a haplotype, global ancestry of its carrier)."""
    counts = Counter(pairs)
    mat = [[counts.get((lc, gc), 0) for gc in cats] for lc in cats]
    row_totals = [sum(row) for row in mat]
    pct = [[100 * v / rt if rt > 0 else 0 for v in row] for row, rt in zip(mat, row_totals)]
    n_total = sum(row_totals)
    agree = 100 * sum(mat[i][i] for i in range(len(cats))) / n_total

    n = len(cats)
    fig, ax = plt.subplots(figsize=(0.78 * n + 2.2, 0.78 * n + 2.6), dpi=200)
    fig.patch.set_facecolor(FIG_BG)
    fig.suptitle(f"{args.protein} {label}: agreement between local ancestry and global (chr{args.chrom}) ancestry",
                 fontsize=12, fontweight="bold", x=0.02, y=0.995, ha="left")
    ax.imshow(pct, cmap=CMAP, vmin=0, vmax=100, aspect="equal")
    for i in range(n):
        for j in range(n):
            p, v = pct[i][j], mat[i][j]
            txt_color = "#0b0b0b" if rel_lum(CMAP(p / 100)) > 0.45 else "#ffffff"
            text = f"{p:.1f}%\nn={v:,}" if row_totals[i] > 0 else "-"
            ax.text(j, i, text, ha="center", va="center", fontsize=8.3, color=txt_color, linespacing=1.3)

    ax.set_xticks(range(n))
    ax.set_xticklabels([show(c) for c in cats], fontsize=9.5, color="#52514e")
    ax.set_yticks(range(n))
    ax.set_yticklabels([show(c) for c in cats], fontsize=9.5, color="#52514e")
    ax.xaxis.tick_top()
    ax.xaxis.set_label_position("top")
    ax.set_xlabel(f"Global (chr{args.chrom}) dominant ancestry →", fontsize=9, color="#898781", labelpad=8)
    ax.set_ylabel(f"← Local ancestry at {label}", fontsize=9, color="#898781")
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    # cohort and subtitle above the top tick labels and axis label (offsets in cell heights)
    ax.text(0.0, 1.0 + 1.2 / n, args.cohort, transform=ax.transAxes,
            fontsize=13, fontweight="bold", color="#0b0b0b")
    ax.text(0.0, 1.0 + 0.75 / n, f"{n_total:,} haplotypes · overall agreement {agree:.1f}%",
            transform=ax.transAxes, fontsize=9.3, color="#898781")
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    save(fig, name)
    return agree


# --- main ----------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--global", dest="global_anc", required=True, help="FLARE .global.anc.gz")
    ap.add_argument("--local", required=True, help="<cohort>_<protein>.local_ancestry.tsv")
    ap.add_argument("--eigenvec", required=True)
    ap.add_argument("--eigenval", required=True)
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--protein", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--maf", default="0.01", help="MAF filter of the PCA, for the subtitle")
    ap.add_argument("--notes", default="plots_notes.tsv")
    args = ap.parse_args()

    g_ids, ancestries, dominant, mean_pct = read_global(args.global_anc)
    l_ids, labels, local = read_local(args.local)
    p_ids, pcs, pve = read_pcs(args.eigenvec, args.eigenval)
    for name, ids in ((args.global_anc, g_ids), (args.local, l_ids), (args.eigenvec, p_ids)):
        check_ids(name, ids)
    if not len(g_ids) == len(l_ids) == len(p_ids):
        raise SystemExit(f"ERROR: different numbers of participants: global {len(g_ids)}, "
                         f"local {len(l_ids)}, PCA {len(p_ids)}")

    # the reference panel's ancestries, in the order of the earlier figures
    panel_order = [c for c in CAT_ORDER if c in ancestries] + sorted(set(ancestries) - set(CAT_ORDER))
    maf = f"{100 * float(args.maf):g}%"
    chrom = f"chr{args.chrom}"

    pca_figure(pcs, pve, dominant, panel_order, cat_style, lambda c: cat_style(c)["alpha"],
               f"PCA of {chrom} genotypes (PC1 vs. PC2), colored by FLARE global ancestry",
               args.cohort, f"n={len(p_ids)} · {chrom}, MAF≥{maf} LD-pruned · global = highest FLARE proportion on {chrom}",
               f"{args.cohort}_{args.chrom}.pca_global")

    notes = []
    for label in labels:
        haps = {s: (local[s][f"{label}_hap0_anc"], local[s][f"{label}_hap1_anc"]) for s in l_ids}
        pairs = [(a, dominant[s]) for s, hs in haps.items() for a in hs if a != "NA"]
        n_na = 2 * len(haps) - len(pairs)
        if not pairs:
            notes.append([label, 0, n_na, "NA", "not resolved: no figures"])
            continue
        agree = confusion_figure(pairs, sorted(ancestries), label, args,
                                 f"{args.cohort}_{args.protein}.confusion_{label}")

        resolved = {s: hs for s, hs in haps.items() if "NA" not in hs}
        person = {s: hs[0] if hs[0] == hs[1] else "Mixed" for s, hs in resolved.items()}
        dense = {c for c, k in Counter(person.values()).items() if k >= DENSE_N}
        pca_figure(pcs, pve, person, panel_order + ["Mixed"], cat_style,
                   lambda c: 0.30 if c in dense else 0.85,
                   f"PCA of {chrom} genotypes (PC1 vs. PC2), colored by local ancestry at {args.protein} {label}",
                   args.cohort, f"n={len(person)} · colored by local ancestry at {args.protein} ({label})",
                   f"{args.cohort}_{args.protein}.pca_local_{label}")

        pair = {}
        for s, hs in resolved.items():
            p = "/".join(sorted(hs))
            pair[s] = p if p in PAIR_STYLE else "Other"
        dense = {c for c, k in Counter(pair.values()).items() if k >= DENSE_N}
        pca_figure(pcs, pve, pair, PAIR_ORDER, PAIR_STYLE.get,
                   lambda c: 0.30 if c in dense else 0.85,
                   f"PCA of {chrom} genotypes (PC1 vs. PC2), colored by {args.protein} haplotype-pair category",
                   args.cohort, f"n={len(pair)} · colored by {args.protein} haplotype pair ({label})",
                   f"{args.cohort}_{args.protein}.pca_pair_{label}")

        other = Counter("/".join(sorted(hs)) for hs in resolved.values())
        other = {p: k for p, k in other.items() if p not in PAIR_STYLE}
        detail = "confusion, local and pair PCA figures"
        if other:
            detail += "; in Other: " + ", ".join(f"{show(p)} {k}" for p, k in sorted(other.items(), key=lambda x: -x[1]))
        notes.append([label, len(pairs), n_na, f"{agree:.1f}", detail])

    with open(args.notes, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["label", "haplotypes", "NA_haplotypes", "local_equals_global_pct", "detail"])
        w.writerows(notes)


if __name__ == "__main__":
    main()
