#!/usr/bin/env bash
# Draw Figures 1-4 of the paper from a finished refresh_numbers.sh run.
#
#   bash code/make_figures.sh [refresh folder] [output folder]      (defaults: refresh figures)
#
# Writes fig1_overview, fig2_protax_comparison, fig3_tiers and fig4_soil, each as .pdf and .png.
# Figure 2 needs the PROTAX-fungi comparison and Figure 4 the GlobalFungi recurrence table
# (table3.txt); a figure whose inputs are missing is skipped with a message.
set -euo pipefail
CODE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$CODE/.." && pwd)
R=${1:-refresh}/results
O=${2:-figures}
mkdir -p "$O"
have() { for f in "$@"; do [ -s "$f" ] || { echo "[figures] skipped $FIG: missing $f"; return 1; }; done; }
FAILED=""
draw() { "$@" || { echo "[figures] $FIG failed"; FAILED="$FAILED $FIG"; }; }   # keep going

FIG=fig1_overview
if have "$R/protax_vs_conformal_perquery.tsv" "$R/protax_vs_conformal_conformal.tsv"; then
  draw python3 "$CODE/make_overview_figure.py" --perquery "$R/protax_vs_conformal_perquery.tsv" \
    --conformal "$R/protax_vs_conformal_conformal.tsv" --out "$O/$FIG"
fi
FIG=fig2_protax_comparison
if have "$R/protax_vs_conformal_perquery.tsv" "$R/protax_vs_conformal_conformal.tsv" \
        "$R/protax_vs_conformal_protax_thresholds.tsv" "$R/protax_vs_conformal_mixtures.tsv"; then
  draw python3 "$CODE/protax/make_protax_figure.py" --results "$R/protax_vs_conformal" --out "$O/$FIG"
fi
FIG=fig3_tiers
if have "$R/tiers_species_tiers.tsv" "$R/tiers_genus_tiers.tsv" "$R/tiers_family_tiers.tsv"; then
  draw python3 "$CODE/tiers/make_tiers_figure.py" --species "$R/tiers_species" --genus "$R/tiers_genus" \
    --family "$R/tiers_family" --alpha 0.10 --out "$O/$FIG"
fi
FIG=fig4_soil
if have "$REPO/data/asvs_its2_itsx.fasta" "$REPO/data/asvs_itsx_skipped.fasta" "$REPO/data/asv_abundance.tsv" \
        "$R/soil_itsx_a0.10_apply_a0.1.tsv" "$R/table3.txt"; then
  draw python3 "$CODE/make_soil_figure.py" --kept "$REPO/data/asvs_its2_itsx.fasta" \
    --skipped "$REPO/data/asvs_itsx_skipped.fasta" --abundance "$REPO/data/asv_abundance.tsv" \
    --calls "$R/soil_itsx_a0.10_apply_a0.1.tsv" --table3 "$R/table3.txt" --out "$O/$FIG"
fi
[ -z "$FAILED" ] || { echo "[figures] failed:$FAILED"; exit 1; }
