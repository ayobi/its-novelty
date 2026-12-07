#!/usr/bin/env python3
"""Summarise the negative control into Table S4 (TSV, and LaTeX rows for the supplement).

For every set and arm: the share declared absent by the absence test at alpha = 0.05
(calibrated on all held-out-species queries), and the shares identified, unresolved,
unresolved among all taxa ("any taxon") and declared absent by the genus-rank three-outcome
identification at alpha = 0.10, with the share identified as a wrong genus: for the
erroneous fungal ITS2, a genus other than that of the source sequence (needs
--noisy-taxonomy); for every other set, any identification. In the extraction arm, also the
share of each set that ITSxRust removed before the search; the decisions there are on the
sequences it kept. Fungal ITS is the positive control of the extraction step (not searched).

The LaTeX rows of Table S4 hold the direct arm only. The UNITE sequences are trimmed to the
ITS region, so ITSxRust, which needs the start of the LSU to delimit ITS2, removes nearly all of
them, fungal ones included (the positive control); the extraction arm stays in the TSV as a
record of that.

  python3 code/negative_control/summarise.py --nc negative_control --out negative_control/table_s4 \
      --noisy-taxonomy out_loo_its2/taxonomy.tsv
"""
import argparse, csv, os

ORDER = ["plant", "green_alga", "animal", "bacteria_16s", "random",
         "noisy_r00", "noisy_r05", "noisy_r10", "noisy_r20", "noisy_r30", "fungi"]
LABEL = {"plant": "Plant ITS2", "green_alga": "Green algal ITS2", "animal": "Animal ITS2",
         "bacteria_16s": "Bacterial 16S rRNA", "random": "Random sequences",
         "fungi": "Fungal ITS (positive control)"}


def label(s, arm="direct"):
    if s == "fungi":
        return LABEL[s]
    if s.startswith("noisy_r"):
        return f"Fungal ITS2, {int(s[7:])}\\% errors" if int(s[7:]) else "Fungal ITS2, no errors"
    name = LABEL.get(s, s)
    # the extraction arm starts from full ITS sequences, not from their ITS2
    return name[:-1] if arm == "extraction" and name.endswith("ITS2") else name


def read_genera(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        i_id, i_g = head.index("seq_id"), head.index("g")
        return {f[i_id]: f[i_g] for f in (line.rstrip("\n").split("\t") for line in fh) if len(f) > i_g}


def shares(path, truth=None, noisy=False):
    """truth: seq_id -> genus of the source sequences (noisy sets only)."""
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    n = len(rows)
    if n == 0:
        return 0, {}
    f = lambda cond: sum(1 for r in rows if cond(r)) / n
    out = {
        "absent_a005": f(lambda r: float(r["absence_p_single"]) <= 0.05),
        "identified": f(lambda r: r["tier"] == "identified"),
        "unresolved": f(lambda r: r["tier"] == "unresolved" and r["set_size"] != "-1"),
        "any_taxon": f(lambda r: r["tier"] == "unresolved" and r["set_size"] == "-1"),
        "absent_a010": f(lambda r: r["tier"] == "absent"),
    }
    genus = lambda r: r["candidates"].split(",")[0].rsplit(":", 1)[0]
    if not noisy:      # not a fungal sequence: any identification is wrong
        out["wrong"] = out["identified"]
    elif truth is not None:   # query ids are noisyrXX_<source id>
        out["wrong"] = f(lambda r: r["tier"] == "identified"
                         and genus(r) != truth.get(r["query_id"].split("_", 1)[1]))
    return n, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nc", required=True, help="the negative-control folder")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--noisy-taxonomy", help="taxonomy.tsv of the source of the erroneous sequences "
                    "(out_loo_its2/taxonomy.tsv), for the share identified as a wrong genus")
    a = ap.parse_args()
    truth = read_genera(a.noisy_taxonomy) if a.noisy_taxonomy else None
    extraction = {}
    ex = os.path.join(a.nc, "extraction.tsv")
    if os.path.exists(ex):
        for r in csv.DictReader(open(ex), delimiter="\t"):
            extraction[r["set"]] = (int(r["n_in"]), int(r["n_retained"]))

    rows = []
    for arm, prefix in (("direct", "direct_"), ("extraction", "extract_")):
        for s in ORDER:
            path = os.path.join(a.nc, "results", f"{prefix}{s}_apply_a0.1.tsv")
            removed = ""
            if arm == "extraction":
                if s not in extraction:
                    continue
                n_in, n_kept = extraction[s]
                removed = (n_in - n_kept) / n_in if n_in else ""
                if n_kept == 0 or s == "fungi":   # nothing kept, or the positive control
                    rows.append((arm, s, n_in, removed, {}))
                    continue
            if not os.path.exists(path):
                continue
            n, sh = shares(path, truth, s.startswith("noisy_r"))
            rows.append((arm, s, extraction[s][0] if arm == "extraction" else n, removed, sh))

    keys = ["absent_a005", "identified", "wrong", "unresolved", "any_taxon", "absent_a010"]
    with open(a.out + ".tsv", "w") as fh:
        fh.write("arm\tset\tn\tremoved_by_itsxrust\t" + "\t".join(keys) + "\n")
        for arm, s, n, removed, sh in rows:
            fh.write(f"{arm}\t{s}\t{n}\t{removed if removed == '' else f'{removed:.4f}'}\t"
                     + "\t".join(f"{sh[k]:.4f}" if k in sh else "" for k in keys) + "\n")

    pct = lambda x: f"{100 * x:.1f}\\%"
    with open(a.out + "_rows.tex", "w") as fh:   # direct arm only (see above)
        blocks = (("Non-target sequences", lambda s: not s.startswith("noisy_r")),
                  ("Fungal ITS2 whose species is in the reference", lambda s: s.startswith("noisy_r")))
        for i, (title, keep) in enumerate(blocks):
            if i:
                fh.write("\\midrule\n")
            fh.write(f"\\multicolumn{{8}}{{l}}{{\\textit{{{title}}}}} \\\\\n")
            for arm, s, n, removed, sh in rows:
                if arm != "direct" or not keep(s):
                    continue
                name = label(s).replace("Fungal ITS2, n", "N").replace("Fungal ITS2, ", "")
                cells = [pct(sh[k]) if k in sh else "--" for k in keys]
                fh.write(f"{name} & {n:,} & " + " & ".join(cells) + " \\\\\n")
    for arm, s, n, removed, sh in rows:
        print(f"{arm:10s} {s:14s} n={n:5d} removed={'' if removed == '' else f'{removed:.1%}':7s} "
              + "  ".join(f"{k}={sh[k]:.1%}" for k in keys if k in sh))
    print(f"[summary] wrote {a.out}.tsv and {a.out}_rows.tex")


if __name__ == "__main__":
    main()
