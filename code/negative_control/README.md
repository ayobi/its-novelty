# Negative control: non-target and erroneous sequences

How the absence test and the three-outcome identification treat sequences that are not
fungal ITS2 (Supplementary Methods S5, Table S4). Every set goes through exactly the soil
pathway of `refresh_numbers.sh`: an exhaustive vsearch search against the 67,010
genus-annotated reference sequences, the best identity per genus, then
`conformal_tiers.py --apply-best`, calibrated on all held-out-species queries.

Two arms:

- **direct**: each set is searched as if it were fungal ITS2 (the worst case, with no
  extraction step); for the non-fungal ITS sets, ITS2 is first cut with ITSx using the
  profiles of their own groups (`T,B` land plants, `G` green algae, `M` animals);
- **extraction**: the full non-fungal ITS sequences, the 16S fragments and the random
  sequences first go through ITSxRust with the fungal profiles, as the soil ASVs did, and
  only the sequences it keeps are searched. Fungal ITS from the same UNITE release goes
  through the same step as a positive control (not searched).

The erroneous fungal ITS2 (the held-out-sequence queries with 0, 5, 10, 20 and 30% errors) is
searched, as in the benchmark, against the reference of the held-out-sequence split
(`out_loo_its2/refs.fasta`), which lacks the source sequences but keeps their species. For
these sets, Table S4 also gives the share identified as a genus other than that of the source
sequence (from `out_loo_its2/taxonomy.tsv`).

## What it needs

- a finished `refresh_numbers.sh` run: `refresh/best/lso_g.tsv` and
  `refresh/best/backbone_its2.fasta`, plus the split folders it used (`$SPLITS` with
  `out_lso_its2/` and `out_lgo_its2/`, `$NEWSPLITS` with `out_loo_its2/`)
- vsearch, ITSx, ITSxRust v0.3.0 and HMMER 3 (`nhmmer`) on the PATH; ITSx may instead
  sit in its own conda env (`export ITSX=~/miniforge3/envs/itsx/bin/ITSx`), and then runs
  with that env's HMMER
- `F.hmm`, the fungal profile file that comes with ITSx (`ITSx_db/HMMs/F.hmm`;
  `find / -name F.hmm 2>/dev/null`)
- two downloads, about 240 MB together:

      # UNITE general FASTA release for eukaryotes, version 19.02.2025
      # (doi:10.15156/BIO/3301231); the archive holds one FASTA file
      wget -O sh_general_release_all_19.02.2025.tgz \
          https://s3.hpc.ut.ee/plutof-public/original/e861a3d6-54f4-42dc-882a-5f129beac39a.tgz
      tar -xzvf sh_general_release_all_19.02.2025.tgz

      # SILVA 138.2 SSU Ref NR99 (read gzipped, no need to unpack)
      wget https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz

## Run

With the folders of your `refresh_numbers.sh` run (its defaults shown):

    export SPLITS=$HOME/Downloads NEWSPLITS=$HOME/tiers_run REFRESH=$PWD/refresh
    export FUNGAL_HMM=/path/to/ITSx_db/HMMs/F.hmm NC=$PWD/negative_control THREADS=32

    # 1. query sets (500 per set; seed 1)
    python3 code/negative_control/make_sets.py \
        --reference-its2 $REFRESH/best/backbone_its2.fasta \
        --noisy-source $NEWSPLITS/out_loo_its2/queries.fasta \
        --unite-all sh_general_release_dynamic_all_19.02.2025.fasta \
        --silva SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz --out $NC

    # 2. searches and decisions
    bash code/negative_control/run_negative_control.sh 2>&1 | tee $NC/run.log

`--unite-all` is the FASTA file unpacked from the UNITE archive. The script checks for its
tools and inputs before it starts. ITSxRust runs as

    itsxrust extract --input {in} --hmm {hmm} --output {out} --region its2 --hmmer-cpu {threads}

To use exactly the flags of your own soil run, set `ITSXRUST_CMD` with the same placeholders.

Outputs in `$NC`: `table_s4.tsv` (both arms), and `table_s4_rows.tex` (the direct arm), which
Table S4 of the supplement reads directly when the file sits next to the supplement's `.tex`.

Table S4 holds the direct arm only. The UNITE sequences are trimmed to the ITS region, and
ITSxRust needs the start of the LSU to delimit ITS2: it kept 7 of 500 fungal ITS sequences
from the same release (the positive control) and none of the other sets, so the extraction
arm says nothing about which sequences are fungal. What the extraction step does to real
amplicons is shown by the soil data (Figure 4A of the paper).

Self-test on synthetic data (needs only vsearch and Python 3):

    bash code/negative_control/tests/selftest.sh
