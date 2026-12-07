#!/usr/bin/env bash
# Plumbing test for the negative control on synthetic data (numbers mean nothing).
# Builds synthetic splits, the calibration table and the backbone the way refresh_numbers.sh
# does, fake UNITE-all and SILVA files, the query sets, and runs the whole control with ITSx
# skipped and a stand-in for ITSxRust.
#
#   bash code/negative_control/tests/selftest.sh [workdir]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
CODE=$(cd "$HERE/../.." && pwd)
W=${1:-$(mktemp -d)}; mkdir -p "$W"; cd "$W"
echo "[selftest] working in $W"

python3 "$CODE/protax/tests/make_synthetic_unite.py" --out synth > /dev/null
for mode in lso lgo loo; do
  python3 "$CODE/prep_split.py" -i synth/unite_synth.fasta -o "out_${mode}_its2" --mode "$mode" --seed 0 > /dev/null
done
mkdir -p refresh/best
vsearch --usearch_global out_lso_its2/queries.fasta --db out_lso_its2/refs.fasta --id 0.5 --maxaccepts 0 \
  --maxrejects 0 --quiet --userfields query+target+id+qcov+tcov+ql+tl --userout /dev/stdout \
| python3 "$CODE/tiers/best_per_taxon.py" --taxonomy out_lso_its2/taxonomy.tsv --rank g \
    --queries out_lso_its2/queries.fasta --out refresh/best/lso_g.tsv
cat out_lgo_its2/refs.fasta out_lgo_its2/queries.fasta > refresh/best/backbone_its2.fasta

# Fake UNITE release for all eukaryotes, and fake SILVA
python3 - <<'EOF'
import random
rng = random.Random(3)
rs = lambda n, a="ACGT": "".join(rng.choice(a) for _ in range(n))
with open("unite_all.fasta", "w") as fh:
    for i, (k, p) in enumerate([("Viridiplantae", "Streptophyta")] * 12 + [("Viridiplantae", "Chlorophyta")] * 8
                               + [("Metazoa", "Arthropoda")] * 8 + [("Fungi", "Ascomycota")] * 5):
        fh.write(f">Taxon_{i}|ACC{i:05d}|SH{i}.10FU|reps|k__{k};p__{p};c__x;o__x;f__x;g__x;s__x\n{rs(550)}\n")
with open("silva.fasta", "w") as fh:
    for i in range(15):
        fh.write(f">AB{i:05d}.1.1500 Bacteria;Proteobacteria;Gammaproteobacteria\n{rs(1500, 'ACGU')}\n")
    fh.write(f">AR00001.1.1400 Archaea;Euryarchaeota\n{rs(1400, 'ACGU')}\n")
EOF
gzip -f silva.fasta   # SILVA is read gzipped, as downloaded
python3 "$CODE/negative_control/make_sets.py" --reference-its2 refresh/best/backbone_its2.fasta \
  --noisy-source out_loo_its2/queries.fasta --unite-all unite_all.fasta --silva silva.fasta.gz \
  --out nc --n 20

# Stand-in for ITSxRust: keeps the first plant sequence only, removes everything else
cat > fake_itsxrust.py <<'EOF'
import sys
src, dst = sys.argv[1], sys.argv[2]
recs = open(src).read().split(">")[1:]
keep = [r for r in recs if r.startswith("plant_0000") or r.startswith("fungi_")]
open(dst, "w").write("".join(">" + r for r in keep))
EOF

SPLITS=$W NEWSPLITS=$W REFRESH=refresh NC=nc THREADS=2 ITSX=none \
ITSXRUST_CMD="python3 $W/fake_itsxrust.py {in} {out}" \
  bash "$CODE/negative_control/run_negative_control.sh"

for f in nc/table_s4.tsv nc/table_s4_rows.tex nc/extraction.tsv; do
  [ -s "$f" ] || { echo "[selftest] FAIL: missing $f"; exit 1; }
done
n_rows=$(($(wc -l < nc/table_s4.tsv) - 1))
[ "$n_rows" -ge 15 ] || { echo "[selftest] FAIL: expected at least 15 rows in table_s4.tsv, got $n_rows"; exit 1; }
grep -q $'^extraction\tfungi\t' nc/table_s4.tsv || { echo "[selftest] FAIL: no fungal positive-control row"; exit 1; }
awk -F'\t' 'NR > 1 && $2 ~ /^noisy_r/ && $7 == "" {bad = 1} END {exit bad}' nc/table_s4.tsv \
  || { echo "[selftest] FAIL: wrong-identification share missing for the erroneous sets"; exit 1; }
echo "[selftest] PASS: $n_rows rows in nc/table_s4.tsv; outputs in $W"
