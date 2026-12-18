#!/usr/bin/env python3
"""run_report.txt: parameters, tool versions, sanity check, FLARE statistics,
and how each target variant was resolved."""
import argparse
from datetime import date


def grep(path, keys):
    """Lines of a log that start (after whitespace) with one of `keys`."""
    return [l.strip() for l in open(path) if l.strip().startswith(keys)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--protein", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--input", required=True)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--sanity", required=True)
    ap.add_argument("--notes", required=True)
    ap.add_argument("--tables-notes", required=True)
    ap.add_argument("--individual-files", action="store_true")
    ap.add_argument("--pca-notes", required=True)
    ap.add_argument("--plots-notes", required=True)
    ap.add_argument("--beagle-log", required=True)
    ap.add_argument("--flare-log", required=True)
    ap.add_argument("--pipeline-version", default="unknown")
    ap.add_argument("--out", default="run_report.txt")
    args = ap.parse_args()

    pca = {k: v.strip() for k, v in (l.rstrip("\n").split("\t") for l in open(args.pca_notes) if l.strip())}
    eigen = [float(v) for k, v in pca.items() if k.endswith("_eigenvalue")]
    pca_lines = [f"{k}: {v}" for k, v in pca.items() if not k.endswith("_eigenvalue")]
    pca_lines += [f"PC{i} eigenvalue: {v:.3f} ({100 * v / sum(eigen):.1f}% of the top {len(eigen)} PCs)"
                  for i, v in enumerate(eigen[:2], 1)]

    sections = [
        f"TRACE-AD local ancestry pipeline -- {args.cohort} / {args.protein} (chr{args.chrom})",
        f"date: {date.today()}   pipeline commit: {args.pipeline_version}",
        f"input: {args.input}",
        f"reference panel: {args.panel}",
        "",
        "NOTE: the global ancestry file is FLARE's average over chromosome "
        f"{args.chrom} only, not a genome-wide estimate.",
        "",
        "== tool versions",
        *grep(args.beagle_log, ("beagle.", "Program", "Copyright")),
        *grep(args.flare_log, ("Program",)),
        "",
        "== sanity check",
        open(args.sanity).read().rstrip(),
        "",
        "== FLARE run",
        *grep(args.flare_log, ("reference samples", "target samples", "markers", "Wallclock")),
        "",
        "== target variants (local ancestry file)",
        open(args.notes).read().rstrip(),
        "",
        "== tables (tables/)",
        open(args.tables_notes).read().rstrip(),
        "Counts and percentages only. Counts are exact, small ones included (a cell can be",
        "1 or 2 participants): check your data-access rules before sharing them.",
        "",
        "== participant IDs",
        "Replaced by 1..N before phasing, in the order of the input VCF: participant k is the",
        "k-th sample listed by 'bcftools query -l <input>'. No original ID is in the results,",
        "and no key is written.",
        ("Files with one row per participant (--individual_files): in individual_level/."
         if args.individual_files else
         "No file with one row per participant is written (add --individual_files to get them)."),
        "",
        f"== PCA (chr{args.chrom}, this cohort only)",
        *pca_lines,
        "",
        "== local vs global ancestry (figures/)",
        open(args.plots_notes).read().rstrip(),
    ]
    open(args.out, "w").write("\n".join(sections) + "\n")


if __name__ == "__main__":
    main()
