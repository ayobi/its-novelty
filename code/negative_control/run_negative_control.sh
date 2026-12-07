#!/usr/bin/env bash
# Negative control: how the absence test and the three-outcome identification treat sequences
# that are not fungal ITS2 (Supplementary Methods S5, Table S4).
#
# Every set goes through exactly the soil pathway of refresh_numbers.sh: an exhaustive vsearch
# search against the 67,010 genus-annotated reference sequences, best identity per genus, then
# conformal_tiers.py --apply-best, calibrated on all held-out-species queries. Two arms:
#   direct      the set is searched as if it were fungal ITS2 (worst case: no extraction step);
#               non-fungal ITS sets are first cut to their own ITS2 with ITSx and their own profiles.
#               The erroneous fungal ITS2 is searched, as in the benchmark, against the reference
#               of the held-out-sequence split, which lacks the source sequences but keeps their species
#   extraction  the set first goes through ITSxRust with the fungal profiles, as the soil ASVs did;
#               only sequences it keeps are searched. Fungal ITS from the same UNITE release is
#               the positive control for this step (extraction only, not searched)
#
# Needs a finished run of refresh_numbers.sh ($REFRESH/best/lso_g.tsv, backbone_its2.fasta)
# and the query sets from make_sets.py in $NC. Then:
#   FUNGAL_HMM=/path/to/F.hmm bash code/negative_control/run_negative_control.sh
#   env: CODE SPLITS NEWSPLITS REFRESH NC THREADS ITSX FUNGAL_HMM ITSXRUST_CMD (defaults below)
set -euo pipefail
CODE=${CODE:-$(cd "$(dirname "$0")/.." && pwd)}
SPLITS=${SPLITS:-$HOME/Downloads}        # out_lso_its2/, out_lgo_its2/ as for refresh_numbers.sh
NEWSPLITS=${NEWSPLITS:-$HOME/tiers_run}  # out_loo_its2/ (source of the erroneous sequences)
REFRESH=${REFRESH:-refresh}              # the OUT folder of refresh_numbers.sh
NC=${NC:-negative_control}               # sets from make_sets.py; results are written here too
THREADS=${THREADS:-32}
ITSX=${ITSX:-ITSx}                       # "none" skips ITSx (tests only: full sequences are used)
# The fungal profile file of ITSx (ITSx_db/HMMs/F.hmm), for ITSxRust: find / -name F.hmm 2>/dev/null
FUNGAL_HMM=${FUNGAL_HMM:-}
# ITSxRust with the fungal profiles; {in}, {out}, {hmm} and {threads} are filled in. To match the
# soil run exactly, set ITSXRUST_CMD with the same flags you used there (same placeholders).
ITSXRUST_CMD=${ITSXRUST_CMD:-'itsxrust extract --input {in} --hmm {hmm} --output {out} --region its2 --hmmer-cpu {threads}'}
T=$CODE/tiers
LSO=$SPLITS/out_lso_its2; LGO=$SPLITS/out_lgo_its2; LOO=$NEWSPLITS/out_loo_its2
KNOWN=$REFRESH/best/lso_g.tsv; BACKBONE=$REFRESH/best/backbone_its2.fasta

say() { echo "[$(date +%H:%M:%S)] $*"; }
nseq() { [ -s "$1" ] && grep -c '^>' "$1" || echo 0; }
command -v vsearch > /dev/null || { echo "vsearch is not on the PATH"; exit 1; }
if [ "$ITSX" != none ]; then
  command -v "$ITSX" > /dev/null || { echo "ITSx is not on the PATH (or set ITSX=/path/to/ITSx)"; exit 1; }
fi
command -v "${ITSXRUST_CMD%% *}" > /dev/null || { echo "not on the PATH: ${ITSXRUST_CMD%% *} (ITSxRust)"; exit 1; }
case $ITSXRUST_CMD in *'{hmm}'*)
  [ -s "$FUNGAL_HMM" ] || { echo "set FUNGAL_HMM to the fungal profile file of ITSx, F.hmm (find / -name F.hmm 2>/dev/null)"; exit 1; }
  command -v nhmmer > /dev/null || { echo "nhmmer (HMMER 3) is not on the PATH; ITSxRust needs it"; exit 1; } ;;
esac
for f in "$KNOWN" "$BACKBONE" "$LSO/taxonomy.tsv" "$LGO/taxonomy.tsv" "$LOO/refs.fasta" "$LOO/taxonomy.tsv" "$NC/sets.tsv"; do
  [ -s "$f" ] || { echo "missing or empty: $f (run refresh_numbers.sh and make_sets.py first)"; exit 1; }
done
mkdir -p "$NC/hits" "$NC/best" "$NC/results" "$NC/extracted"

run_one() {   # label fasta [db taxonomy]: search, best identity per genus, three-outcome identification
  local label=$1 fa=$2 db=${3:-$BACKBONE} tax=${4:-$LGO/taxonomy.tsv}
  say "$label: $(nseq "$fa") queries"
  vsearch --usearch_global "$fa" --db "$db" --id 0.5 --maxaccepts 0 --maxrejects 0 \
    --threads "$THREADS" --quiet --userfields query+target+id+qcov+tcov+ql+tl \
    --userout "$NC/hits/$label.tsv"
  if [ -s "$NC/hits/$label.tsv" ]; then
    python3 "$T/best_per_taxon.py" --hits "$NC/hits/$label.tsv" --taxonomy "$tax" \
      --rank g --queries "$fa" --out "$NC/best/${label}_g.tsv"
  else   # no hit at all: best_per_taxon.py refuses empty input, so write the no-hit rows here
    { printf 'query_id\ttaxon\tbest_identity\n'
      grep '^>' "$fa" | sed 's/^>//; s/[[:space:]].*//' | awk '{print $0 "\t-\t0"}'; } > "$NC/best/${label}_g.tsv"
    say "$label: no hit at 50% identity or more"
  fi
  python3 "$T/conformal_tiers.py" --rank g --known-best "$KNOWN" --known-taxonomy "$LSO/taxonomy.tsv" \
    --apply-best "$NC/best/${label}_g.tsv" --apply-alpha 0.10 --splits 1 \
    --out-prefix "$NC/results/$label" | { grep -E "^Applied|single absence" || true; }
}

# ITS2 of the non-fungal ITS sets, cut with their own ITSx profiles (direct arm only)
profile() { case $1 in plant) echo "T,B" ;; green_alga) echo G ;; animal) echo M ;; esac; }   # bash 3.2 has no associative arrays
for g in plant green_alga animal; do
  [ -s "$NC/${g}_full.fasta" ] || continue
  if [ "$ITSX" = none ]; then
    cp "$NC/${g}_full.fasta" "$NC/$g.ITS2.fasta"; say "$g: ITSX=none, full sequences used (test mode)"
  elif [ ! -s "$NC/$g.ITS2.fasta" ] || [ "$NC/${g}_full.fasta" -nt "$NC/$g.ITS2.fasta" ]; then
    # ITSx runs with the HMMER installed next to it (its own conda env, if ITSX points into one)
    PATH="$(dirname "$(command -v "$ITSX")"):$PATH" "$ITSX" -i "$NC/${g}_full.fasta" -o "$NC/$g" \
      -t "$(profile "$g")" --save_regions ITS2 --cpu "$THREADS" > "$NC/$g.itsx.log" 2>&1 \
      || { echo "ITSx failed on $g; see $NC/$g.itsx.log"; exit 1; }
  fi
  say "$g: ITS2 extracted for $(nseq "$NC/$g.ITS2.fasta") of $(nseq "$NC/${g}_full.fasta")"
done

# Direct arm
for s in plant green_alga animal bacteria_16s random noisy_r00 noisy_r05 noisy_r10 noisy_r20 noisy_r30; do
  case $s in
    plant|green_alga|animal) [ -s "$NC/$s.ITS2.fasta" ] && run_one "direct_$s" "$NC/$s.ITS2.fasta" ;;
    noisy_*) [ -s "$NC/$s.fasta" ] && run_one "direct_$s" "$NC/$s.fasta" "$LOO/refs.fasta" "$LOO/taxonomy.tsv" ;;
    *) [ -s "$NC/$s.fasta" ] && run_one "direct_$s" "$NC/$s.fasta" ;;
  esac
done

# Extraction arm: ITSxRust with the fungal profiles first
printf 'set\tn_in\tn_retained\n' > "$NC/extraction.tsv"
for s in plant_full green_alga_full animal_full fungi_full bacteria_16s random; do
  in=$NC/$s.fasta; out=$NC/extracted/$s.its2.fasta
  [ -s "$in" ] || continue
  cmd=${ITSXRUST_CMD//\{in\}/$in}; cmd=${cmd//\{out\}/$out}
  cmd=${cmd//\{hmm\}/$FUNGAL_HMM}; cmd=${cmd//\{threads\}/$THREADS}
  eval "$cmd" > "$NC/extracted/$s.log" 2>&1 || { echo "ITSxRust failed on $in; see $NC/extracted/$s.log"; exit 1; }
  printf '%s\t%s\t%s\n' "${s%_full}" "$(nseq "$in")" "$(nseq "$out")" >> "$NC/extraction.tsv"
  say "${s%_full}: ITSxRust kept $(nseq "$out") of $(nseq "$in")"
  [ -s "$out" ] && [ "$s" != fungi_full ] && run_one "extract_${s%_full}" "$out"
done

TRUTH=$LOO/taxonomy.tsv   # true genera of the erroneous sequences
python3 "$CODE/negative_control/summarise.py" --nc "$NC" --out "$NC/table_s4" \
  $([ -s "$TRUTH" ] && echo --noisy-taxonomy "$TRUTH")
say "done: $NC/table_s4.tsv and $NC/table_s4_rows.tex"
