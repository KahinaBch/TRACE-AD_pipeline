#!/usr/bin/env python3
"""Cohort-level tables (counts and percentages only, no row per participant).

  <cohort>_<chr>.global_ancestry.tsv
      one row per ancestry: participants whose dominant global ancestry it is
      (n, %), and its share of everyone's global ancestry (mean, SD, median,
      min, max %, and person-equivalents = sum of the participants' proportions,
      adding up to N)
  per target variant:
  <cohort>_<protein>.local_pairs_<variant>.tsv
      every possible pair of haplotype ancestries (same ancestry on both
      haplotypes, or two different ones), with n and % of participants, zeros
      included; participants with an unresolved haplotype on a separate row
  <cohort>_<protein>.agreement_<variant>.tsv
      local vs global ancestry: both haplotypes agree, one differs, both differ,
      at least one differs; for all participants, then by dominant global ancestry
  <cohort>_<protein>.confusion_<variant>.tsv
      haplotype counts: local ancestry (rows) x global ancestry of the carrier (columns)
  <cohort>_<protein>.allele_by_local_ancestry_<variant>.tsv
      haplotypes carrying each allele of the variant, by local ancestry

Definitions as in plot_ancestry.py: global ancestry = highest FLARE proportion
on this chromosome (proportions are first rescaled to sum to 1 per participant,
FLARE's own sums are 0.997-1.002); local ancestry = FLARE's call per haplotype.
FLARE's MID is written MENA. Every total is checked before anything is written.
"""
import argparse
import csv
import gzip
import itertools
import statistics
from collections import Counter

ORDER = ["AFR", "AMR", "CSA", "EAS", "EUR", "MID", "OCE"]
NAME = {"AFR": "African", "AMR": "Admixed American", "CSA": "Central/South Asian",
        "EAS": "East Asian", "EUR": "European", "MID": "Middle Eastern and North African",
        "OCE": "Oceanian", "SAS": "South Asian"}


def show(code):
    return "MENA" if code == "MID" else code


def pct(k, n):
    return f"{100 * k / n:.1f}" if n else "NA"


def check_ids(name, ids):
    if ids != [str(k) for k in range(1, len(ids) + 1)]:
        raise SystemExit(f"ERROR: participant IDs in {name} are not 1..N: original IDs may be present. "
                         "Nothing written.")


def read_global(path):
    with gzip.open(path, "rt") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    ancestries = rows[0][1:]
    ids, props = [], {}
    for r in rows[1:]:
        values = [float(x) for x in r[1:]]
        total = sum(values)
        ids.append(r[0])
        props[r[0]] = [v / total for v in values]
    return ids, ancestries, props


def write(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def global_table(ancestries, order, props, dominant):
    n = len(props)
    count = Counter(dominant.values())
    rows, eq_total = [], 0.0
    for a in order:
        col = [p[ancestries.index(a)] for p in props.values()]
        eq = sum(col)
        eq_total += eq
        rows.append([show(a), NAME.get(a, a), count[a], pct(count[a], n),
                     f"{100 * statistics.mean(col):.2f}", f"{100 * statistics.pstdev(col):.2f}",
                     f"{100 * statistics.median(col):.2f}", f"{100 * min(col):.2f}", f"{100 * max(col):.2f}",
                     f"{eq:.1f}"])
    assert sum(count.values()) == n
    assert abs(eq_total - n) < 1e-6 * n
    rows.append(["Total", "", n, "100.0", "100.00", "", "", "", "", f"{eq_total:.1f}"])
    header = ["ancestry", "name", "dominant_n", "dominant_pct",
              "mean_pct", "sd_pct", "median_pct", "min_pct", "max_pct", "person_equivalents"]
    return header, rows


def pairs_table(haps, order, n):
    resolved = {s: h for s, h in haps.items() if "NA" not in h}
    key = {a: i for i, a in enumerate(order)}
    count = Counter(tuple(sorted(h, key=key.get)) for h in resolved.values())
    possible = [(a, a) for a in order] + list(itertools.combinations(order, 2))
    assert set(count) <= set(possible), set(count) - set(possible)
    rows = [["/".join(show(x) for x in p), "same" if p[0] == p[1] else "two ancestries",
             count[p], pct(count[p], n)] for p in possible]
    n_na = n - len(resolved)
    rows.append(["not resolved (NA)", "", n_na, pct(n_na, n)])
    assert sum(count.values()) + n_na == n
    rows.append(["Total", "", n, "100.0"])
    return ["pair", "type", "n", "pct_of_participants"], rows


def agreement_table(haps, dominant, order):
    def row(label, members):
        res = [s for s in members if "NA" not in haps[s]]
        diff = Counter(sum(h != dominant[s] for h in haps[s]) for s in res)
        m = len(res)
        hap_agree = 2 * diff[0] + diff[1]  # haplotypes equal to the global ancestry
        assert diff[0] + diff[1] + diff[2] == m
        return [label, len(members), len(members) - m, m,
                diff[0], pct(diff[0], m), diff[1], pct(diff[1], m), diff[2], pct(diff[2], m),
                diff[1] + diff[2], pct(diff[1] + diff[2], m), pct(hap_agree, 2 * m)]

    everyone = list(haps)
    rows = [row("All participants", everyone)]
    rows += [row(f"Global {show(a)}", [s for s in everyone if dominant[s] == a]) for a in order]
    assert sum(r[1] for r in rows[1:]) == rows[0][1]
    header = ["group", "participants", "not_resolved", "resolved",
              "both_agree_n", "both_agree_pct", "one_differs_n", "one_differs_pct",
              "both_differ_n", "both_differ_pct", "at_least_one_differs_n", "at_least_one_differs_pct",
              "haplotype_agreement_pct"]
    return header, rows


def confusion_table(haps, dominant, order):
    count = Counter((h, dominant[s]) for s, hs in haps.items() for h in hs if h != "NA")
    rows = []
    for lc in order:
        cells = [count[(lc, gc)] for gc in order]
        rows.append([show(lc)] + cells + [sum(cells)])
    col_tot = [sum(r[1 + j] for r in rows) for j in range(len(order))]
    total = sum(col_tot)
    assert total == sum(count.values())
    rows.append(["Total"] + col_tot + [total])
    agree = sum(count[(a, a)] for a in order)
    rows.append([f"agreement: {agree} of {total} haplotypes ({pct(agree, total)}%)"] + [""] * (len(order) + 1))
    return ["local \\ global"] + [show(a) for a in order] + ["Total"], rows


def allele_table(haps, alleles, order, ref, alt):
    count = Counter()
    for s, hs in haps.items():
        for anc, al in zip(hs, alleles[s]):
            if anc != "NA" and al in (ref, alt):
                count[(anc, al)] += 1
    rows = []
    for a in order:
        r_, a_ = count[(a, ref)], count[(a, alt)]
        rows.append([show(a), r_ + a_, r_, a_, pct(a_, r_ + a_)])
    t_ref, t_alt = sum(r[2] for r in rows), sum(r[3] for r in rows)
    rows.append(["Total", t_ref + t_alt, t_ref, t_alt, pct(t_alt, t_ref + t_alt)])
    return ["local_ancestry", "haplotypes", f"haplotypes_{ref}", f"haplotypes_{alt}", f"{alt}_frequency_pct"], rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--global", dest="global_anc", required=True, help="FLARE .global.anc.gz")
    ap.add_argument("--local", required=True, help="<cohort>_<protein>.local_ancestry.tsv")
    ap.add_argument("--targets", required=True)
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--protein", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--notes", default="tables_notes.tsv")
    args = ap.parse_args()

    g_ids, ancestries, props = read_global(args.global_anc)
    with open(args.local, newline="") as fh:
        local = list(csv.DictReader(fh, delimiter="\t"))
    l_ids = [r["participant_id"] for r in local]
    check_ids(args.global_anc, g_ids)
    check_ids(args.local, l_ids)
    if len(g_ids) != len(l_ids):
        raise SystemExit(f"ERROR: different numbers of participants: global {len(g_ids)}, local {len(l_ids)}")
    n = len(g_ids)

    order = [a for a in ORDER if a in ancestries] + sorted(set(ancestries) - set(ORDER))
    dominant = {s: ancestries[p.index(max(p))] for s, p in props.items()}
    targets = {t["label"]: t for t in csv.DictReader(open(args.targets))
               if t["protein"].upper() == args.protein.upper()}

    out = {f"{args.cohort}_{args.chrom}.global_ancestry.tsv": global_table(ancestries, order, props, dominant)}
    notes = []
    for label, t in targets.items():
        haps = {r["participant_id"]: (r[f"{label}_hap0_anc"], r[f"{label}_hap1_anc"]) for r in local}
        alleles = {r["participant_id"]: (r[f"{label}_hap0_allele"], r[f"{label}_hap1_allele"]) for r in local}
        unknown = {h for hs in haps.values() for h in hs} - set(order) - {"NA"}
        if unknown:
            raise SystemExit(f"ERROR: local ancestry {sorted(unknown)} at {label} is not in the global ancestry file")
        if all(h == ("NA", "NA") for h in haps.values()):
            notes.append([label, "not resolved: no tables"])
            continue
        stem = f"{args.cohort}_{args.protein}"
        out[f"{stem}.local_pairs_{label}.tsv"] = pairs_table(haps, order, n)
        out[f"{stem}.agreement_{label}.tsv"] = agreement_table(haps, dominant, order)
        out[f"{stem}.confusion_{label}.tsv"] = confusion_table(haps, dominant, order)
        out[f"{stem}.allele_by_local_ancestry_{label}.tsv"] = allele_table(haps, alleles, order, t["ref"], t["alt"])
        notes.append([label, "local pairs, agreement, confusion, allele by local ancestry"])

    for path, (header, rows) in out.items():  # all checks passed: write
        write(path, header, rows)
    write(args.notes, ["label", "tables"], notes)


if __name__ == "__main__":
    main()
