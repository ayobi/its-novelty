#!/usr/bin/env python3
"""Build the query sets for the negative control (non-target and erroneous sequences).

Writes, into --out:
  random.fasta            random sequences, lengths drawn from the reference sequences and
                          bases drawn with their base composition
  noisy_rXX.fasta         fungal ITS2 sequences with errors introduced at rate XX%
                          (substitutions, insertions and deletions in proportion 2:1:1);
                          noisy_r00 is the same sequences without errors, as a baseline
  plant_full.fasta        full ITS sequences of land plants  (k__Viridiplantae, land-plant phyla)
  green_alga_full.fasta   full ITS sequences of green algae  (k__Viridiplantae; p__Chlorophyta)
  animal_full.fasta       full ITS sequences of animals      (k__Metazoa)
  fungi_full.fasta        full ITS sequences of fungi        (k__Fungi): positive control for
                          the ITSxRust step, not searched
                          (these four only with --unite-all, the UNITE release for all
                          eukaryotes; run_negative_control.sh extracts plant, algal and animal
                          ITS2 with ITSx for the direct arm)
  bacteria_16s.fasta      windows of bacterial 16S rRNA (only with --silva), lengths drawn
                          from the reference sequences, U written as T
  sets.tsv                one row per set: name, file, number of sequences, source

Inputs may be gzipped. Example (as in the paper):
  python3 code/negative_control/make_sets.py \\
      --reference-its2 refresh/best/backbone_its2.fasta \\
      --noisy-source out_loo_its2/queries.fasta \\
      --unite-all sh_general_release_dynamic_all_19.02.2025.fasta \\
      --silva SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz --out negative_control --n 500
"""
import argparse, gzip, os, random, re

BASES = "ACGT"
# Phylum names for land plants; releases differ (UNITE has used e.g. Anthophyta and
# Bryophyta). Every Viridiplantae phylum found is reported, with how it was used.
LAND_PLANT_PHYLA = {"Streptophyta", "Embryophyta", "Tracheophyta", "Spermatophyta",
                    "Anthophyta", "Magnoliophyta", "Pinophyta", "Coniferophyta", "Gnetophyta",
                    "Ginkgophyta", "Cycadophyta", "Pteridophyta", "Polypodiophyta", "Monilophyta",
                    "Lycopodiophyta", "Lycophyta", "Bryophyta", "Marchantiophyta",
                    "Anthocerotophyta"}


def read_fasta(path):   # plain or gzipped FASTA
    name, seq = None, []
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:], []
            elif line:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def write_fasta(path, records):
    n = 0
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")
            n += 1
    return n


def mutate(seq, rate, rng):
    """Errors at `rate` per position: substitution 1/2, insertion 1/4, deletion 1/4."""
    if rate <= 0:          # the baseline; draws nothing, so the other sets stay the same
        return seq
    out = []
    for b in seq:
        r = rng.random()
        if r < rate * 0.50:
            out.append(rng.choice([x for x in BASES if x != b.upper()]))
        elif r < rate * 0.75:
            out.append(b); out.append(rng.choice(BASES))          # insertion after b
        elif r < rate:
            continue                                              # deletion
        else:
            out.append(b)
    return "".join(out)


def sample(items, n, rng):
    items = list(items)
    return items if len(items) <= n else rng.sample(items, n)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference-its2", required=True, help="reference sequences whose lengths and base composition are drawn; the paper "
                    "used refresh/best/backbone_its2.fasta, the 67,010 genus-annotated sequences searched")
    ap.add_argument("--noisy-source", required=True,
                    help="fungal ITS2 to corrupt; the held-out-sequence queries (out_loo_its2/queries.fasta)")
    ap.add_argument("--unite-all", help="UNITE general FASTA release for all eukaryotes (full ITS)")
    ap.add_argument("--silva", help="SILVA SSU Ref NR99 FASTA")
    ap.add_argument("--out", required=True)
    ap.add_argument("--n", type=int, default=500, help="sequences per set (default 500)")
    ap.add_argument("--rates", default="0,0.05,0.10,0.20,0.30",
                    help="error rates for the noisy sets (0 = the source sequences unchanged)")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    os.makedirs(a.out, exist_ok=True)
    rows = []

    # Length distribution and base composition of the reference
    lengths, counts = [], {b: 0 for b in BASES}
    for _, s in read_fasta(a.reference_its2):
        lengths.append(len(s))
        for b in s.upper():
            if b in counts:
                counts[b] += 1
    total = sum(counts.values())
    weights = [counts[b] / total for b in BASES]

    # Random sequences
    rand = [(f"random_{i:04d}", "".join(rng.choices(BASES, weights, k=rng.choice(lengths))))
            for i in range(a.n)]
    rows.append(("random", "random.fasta", write_fasta(os.path.join(a.out, "random.fasta"), rand),
                 f"length and base composition drawn from {os.path.basename(a.reference_its2)}"))

    # Fungal ITS2 with errors
    src = sample(read_fasta(a.noisy_source), a.n, rng)
    for rate in (float(x) for x in a.rates.split(",")):
        tag = f"r{round(rate * 100):02d}"
        recs = [(f"noisy{tag}_{name.split()[0]}", mutate(seq, rate, rng)) for name, seq in src]
        rows.append((f"noisy_{tag}", f"noisy_{tag}.fasta",
                     write_fasta(os.path.join(a.out, f"noisy_{tag}.fasta"), recs),
                     f"fungal ITS2 from {os.path.basename(a.noisy_source)}, "
                     + (f"{rate:.0%} errors" if rate > 0 else "no errors")))

    # Non-fungal ITS from the UNITE release for all eukaryotes
    if a.unite_all:
        groups = {"plant": [], "green_alga": [], "animal": [], "fungi": []}
        viridi = {}
        for name, seq in read_fasta(a.unite_all):
            k = re.search(r"k__([^;|]+)", name); p = re.search(r"p__([^;|]+)", name)
            k = k.group(1) if k else ""; p = p.group(1) if p else ""
            if k == "Viridiplantae":
                viridi[p] = viridi.get(p, 0) + 1
                if p in LAND_PLANT_PHYLA:
                    groups["plant"].append((name, seq))
                elif p == "Chlorophyta":
                    groups["green_alga"].append((name, seq))
            elif k == "Metazoa":
                groups["animal"].append((name, seq))
            elif k == "Fungi":
                groups["fungi"].append((name, seq))
        use = lambda p: "land plant" if p in LAND_PLANT_PHYLA else "green alga" if p == "Chlorophyta" else "not used"
        print("[sets] Viridiplantae phyla in --unite-all: "
              + ", ".join(f"{p or '(none)'} {n} ({use(p)})" for p, n in sorted(viridi.items(), key=lambda x: -x[1])))
        for g, recs in groups.items():
            picked = [(f"{g}_{i:04d}|{name.split('|')[0]}", seq)
                      for i, (name, seq) in enumerate(sample(recs, a.n, rng))]
            rows.append((f"{g}_full", f"{g}_full.fasta",
                         write_fasta(os.path.join(a.out, f"{g}_full.fasta"), picked),
                         f"full ITS from {os.path.basename(a.unite_all)} ({len(recs)} available)"))

    # Bacterial 16S windows from SILVA
    if a.silva:
        bact = [(n, s) for n, s in read_fasta(a.silva)
                if len(n.split(None, 1)) > 1 and n.split(None, 1)[1].startswith("Bacteria;")]
        recs = []
        for i, (name, seq) in enumerate(sample(bact, a.n, rng)):
            seq = seq.upper().replace("U", "T")
            L = min(rng.choice(lengths), len(seq))
            start = rng.randint(0, len(seq) - L)
            recs.append((f"bacteria_{i:04d}|{name.split()[0]}", seq[start:start + L]))
        rows.append(("bacteria_16s", "bacteria_16s.fasta",
                     write_fasta(os.path.join(a.out, "bacteria_16s.fasta"), recs),
                     f"16S windows from {os.path.basename(a.silva)} ({len(bact)} bacterial sequences)"))

    with open(os.path.join(a.out, "sets.tsv"), "w") as fh:
        fh.write("set\tfile\tn\tsource\n")
        fh.writelines(f"{s}\t{f}\t{n}\t{src}\n" for s, f, n, src in rows)
    for s, f, n, src in rows:
        print(f"[sets] {s:14s} {n:5d}  {src}")


if __name__ == "__main__":
    main()
