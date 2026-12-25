# Identified, absent or unresolved

Code, figures and soil data for *Identified, absent or unresolved: error-controlled
identification of fungal ITS2 sequences against a reference database* (O'Brien, Marín and
Parada).

This repository does not provide a new classifier. It shows how conformal calibration gives
the score of an existing identification method (here best-hit identity from vsearch, or the
probabilities of PROTAX-fungi) an error rate chosen by the user, through two procedures:

- the **absence test** rejects the hypothesis that a sequence belongs to any genus in the
  reference; sequences of genera in the reference are wrongly declared absent in at most a
  fraction α of cases;
- the **three-outcome identification** starts with the same test at α/2 and gives every
  other sequence the set of reference taxa about as similar to it as its best match: one
  taxon means *identified*, several mean *unresolved*. For a sequence whose taxon is in the
  reference, the probability of any wrong decision is at most α. It runs at species, genus
  or family rank.

"Absent" means that the test rejects membership in every taxon of that rank in the reference
used. A sequence can be absent because it belongs to a named taxon without reference
sequences, to a taxon that has not been named, or because it is not a fungal ITS2 sequence
of adequate quality. Whether a sequence comes from an undescribed taxon cannot be decided
from its ITS2 sequence; that needs further taxonomic study.

The first version of this work, *A calibrated novelty flag for fungal ITS metabarcoding*
(bioRxiv, doi:10.64898/2026.07.29.741524), is tagged `v0.1.0`; the version resubmitted in
October 2026 is `v0.2.0`; the results of the revised paper were produced with `v0.3.0`,
archived on Zenodo (doi:10.5281/zenodo.24924868). Later versions change no script: `v0.3.2`
adds the seeds of the splits to this README, and the soil ASVs as DADA2 gave them.

To run the method on your own sequences, use [ITSure](https://github.com/ayobi/ITSure). It
packages these steps as one command. With `itsure build --as-paper` it gives the results of the paper.

## Requirements

- Linux or macOS (the analyses were run on Linux; the self-tests below also pass on
  macOS 13 on an Intel Mac)
- Python 3 with numpy and matplotlib
- vsearch v2.31.0 or later
- ITSx (for the reference) and ITSxRust v0.3.0 (for amplicons), with the fungal profiles of ITSx
- for the PROTAX-fungi comparison only: PROTAX-fungi version 1 with Perl 5
- to rebuild the soil ASVs only: cutadapt v4.4, DADA2 v1.38.0 on R 4.5.3

Given the PROTAX-fungi runs and the GlobalFungi search, which are run separately,
`refresh_numbers.sh` regenerates the numbers of the benchmark and the soil analysis in about
2.5 minutes on 32 threads, with a peak memory of about 1.1 GB; the negative control takes
about 2 minutes. The scripts are command-line scripts, not a packaged program.

To check an installation, run the two self-tests. They use made-up data, need only vsearch
and Python 3 with numpy and matplotlib, take about a minute, and end with `PASS`:

    bash code/tiers/tests/selftest_tiers.sh
    bash code/negative_control/tests/selftest.sh

## Layout

    code/                     splits, searches, soil application, Figures 1 and 4
    code/protax/              PROTAX-fungi runs and the comparison (see its README)
    code/tiers/               three-outcome identification and genus pairs (see its README)
    code/negative_control/    non-target and erroneous sequences, Table S4 (see its README)
    code/refresh_numbers.sh   regenerates every number in the paper
    data/                     soil ASVs: as DADA2 gave them (asvs.fasta), their ITS2 from
                              ITSxRust, ASVs without an ITS2 call, read counts; tables from
                              the first version
    figures/                  Figures 1 to 4 of the paper
    logs/, taxa/              first-version run logs and MycoAI label space

Scripts from the first version stay in `code/`; their pipeline is documented at `v0.1.0`.

## Applying the decisions to your own sequences

The decisions need a calibration set (reference sequences whose genus is in the reference
but whose own species was removed) and a reference to search. Both are built from UNITE.

1. ITS2 of the UNITE general FASTA release for Fungi, extracted with ITSx
   (here `unite.ITS2.fasta`; the paper used release 19.02.2025).
2. Calibration split and reference backbone:

       python3 code/prep_split.py --input unite.ITS2.fasta --out out_lso_its2 --mode lso --seed 42
       python3 code/prep_split.py --input unite.ITS2.fasta --out out_lgo_its2 --mode lgo
       vsearch --usearch_global out_lso_its2/queries.fasta --db out_lso_its2/refs.fasta --id 0.5 \
           --maxaccepts 0 --maxrejects 0 --threads 32 --quiet \
           --userfields query+target+id+qcov+tcov+ql+tl --userout /dev/stdout \
         | python3 code/tiers/best_per_taxon.py --taxonomy out_lso_its2/taxonomy.tsv --rank g \
           --queries out_lso_its2/queries.fasta --out lso_g.tsv
       cat out_lgo_its2/refs.fasta out_lgo_its2/queries.fasta > backbone_its2.fasta

3. ITS2 of your amplicons, cut the same way as the reference (ITSxRust or ITSx with the
   fungal profiles; this also sets aside non-fungal amplicons): `my_its2.fasta`.
4. Search and best identity per genus:

       vsearch --usearch_global my_its2.fasta --db backbone_its2.fasta --id 0.5 \
           --maxaccepts 0 --maxrejects 0 --threads 32 --quiet \
           --userfields query+target+id+qcov+tcov+ql+tl --userout /dev/stdout \
         | python3 code/tiers/best_per_taxon.py --taxonomy out_lgo_its2/taxonomy.tsv --rank g \
           --queries my_its2.fasta --out my_g.tsv

5. Decisions at error rate α (here 0.10):

       python3 code/tiers/conformal_tiers.py --rank g --known-best lso_g.tsv \
           --known-taxonomy out_lso_its2/taxonomy.tsv --apply-best my_g.tsv \
           --apply-alpha 0.10 --splits 1 --out-prefix my_results

   `my_results_apply_a0.1.tsv` has one row per sequence: `tier` (identified, unresolved or
   absent: the three-outcome identification), `set_size` (number of candidate genera; -1 means
   the set reaches below the 50% search floor and could be any genus), `best_identity`,
   `absence_p_single` (the absence test used alone: declare the sequence absent when this
   p-value is at most your α) and `candidates` (genus:identity). These are the same steps
   `refresh_numbers.sh` applies to the soil ASVs.

## Regenerating the numbers

    bash code/refresh_numbers.sh

runs the searches, the PROTAX-fungi comparison, the three-outcome identification, the genus
pairs and the soil application, and writes the results, with Figures 2 and 3, to
`refresh/results` under the current folder. Searches are cached, so a rerun only repeats the
analyses. The held-out-species and held-out-genus splits are required; every later step is
skipped, with a message, when its inputs are missing. Inputs are set by environment
variables; apart from `SOIL`, the defaults are the author's run folders.

| variable | points to | made by |
|---|---|---|
| `SPLITS` | `out_lso_its2/`, `out_lgo_its2/` | `code/prep_split.py --mode lso --seed 42`, `--mode lgo` |
| `NEWSPLITS` | `out_loo_its2/`, `out_lfo_its2/` | `code/prep_split.py --mode loo`, `--mode lfo` |
| `PROTAX` | `protax_lso/`, `protax_lgo/`, each with `scores_genus.tsv` | `code/protax/` (see its README) |
| `SOIL` | ITS2 of the soil ASVs, default `data/asvs_its2_itsx.fasta` | ITSxRust v0.3.0, `itsxrust extract --input data/asvs.fasta --hmm F.hmm --region its2 --plain-ids --output asvs_its2_itsx.fasta --write-skipped asvs_itsx_skipped.fasta` |
| `GFDIR` | GlobalFungi search output (`gf_*_vs_all.hits`) and `dada2_out/` | `code/gf_recurrence.sh`, `code/dada2_its2.R` |
| `THREADS`, `OUT` | threads (32) and output folder (`refresh`) | |

Each split folder holds `queries.fasta`, `refs.fasta` and `taxonomy.tsv`, built with a
fixed seed from the ITS2 of the UNITE general release 19.02.2025 (extracted with ITSx):

    python3 code/prep_split.py --input unite.ITS2.fasta --out out_lso_its2 --mode lso --seed 42

and with `--mode lgo`, `loo` and `lfo` at the default seed, 0. Table S2 comes from the same
script run on splits built from the 20,144 ITS2 sequences that UNITE designates as reference
sequences, all four at the default seed.

All four figures of the paper are then drawn from the results with

    bash code/make_figures.sh refresh figures

## Things a reader may trip over

**The search has no limit on hits.** vsearch runs with `--maxaccepts 0 --maxrejects 0` and
keeps an alignment only if it covers at least 80% of the shorter sequence; queries without a
qualifying hit are kept with identity 0. vsearch's search remains heuristic, so this is not a
guarantee that every pair above the floor is found. Stopping at the first hit above the
floor, as the first version did, returned a worse match than the best one for 34% of
held-out-species queries and 60% of held-out-genus queries.

**The held-out-species split has its own seed.** It was drawn with `--seed 42`, every other
split with the default, 0. Without it, the script holds out 3,264 sequences instead of 3,170,
and the numbers change a little. The guarantee is the same with any seed.

**There are two files of soil ASVs.** `data/asvs.fasta` holds them as DADA2 gave them, and is
the input of ITSxRust. `data/asvs_its2.fasta` holds the same ASVs with their ends trimmed by
cutadapt (`logs/its2_trim.log`), for the GlobalFungi search. ITSxRust finds fewer ITS2 in that
file (4,354 instead of 4,605), because some of the LSU ends it looks for are gone.

**ITS2 is cut the same way on both sides.** The reference was delimited with ITSx and the
soil ASVs with ITSxRust using ITSx's fungal profiles, which also sets aside amplicons with no
fungal 5.8S end, plant ITS2 among them. The procedures assume fungal ITS2 input; the negative
control shows what happens to other sequences.

**The guarantee is per query, not per list.** The share of wrong absence decisions in a list
depends on how common absent taxa are in the sample (Figure 2B).

**The two GlobalFungi search sets do not overlap.** In the GlobalFungi ITS2 variant library,
sequences that GlobalFungi assigned to a UNITE species hypothesis (SH, release 8.1) are
represented by one sequence per SH (26,096 for ITS2), and sequences it could not assign are
kept as individual variants (about 50.3 million). `gf_recurrence.sh` searches both, as the
"named" (SH representatives, with or without a Latin binomial) and "unnamed" (variants not
assigned to an SH) arms. The arms are not symmetric, so each is compared only within itself,
across ASV groups, which is how Table 2 of the paper uses them. The soil ASVs and GlobalFungi
delimit ITS2 differently, so coverage is measured on the GlobalFungi sequence.

**`--maxaccepts 20 --maxrejects 0` in the GlobalFungi search is deliberate.** With
vsearch's default of one accepted hit, a variant matching two ASVs would be reported
against only one of them, which would bias the comparison between groups.

## Not included, and why

- **The GlobalFungi variant library** (figshare, doi:10.6084/m9.figshare.c.4915392,
  `GlobalFungi_ITS_variants.zip` as deposited on 5 April 2020) and the search output
  against it (1.3 GB), regenerated by `code/gf_recurrence.sh`. The hits of the SH
  representatives are small and are in `data/`.
- **UNITE, PROTAX-fungi and UNITE's PlutoF files.** Cited, not redistributed. UNITE
  general FASTA release for Fungi version 19.02.2025, doi:10.15156/BIO/3301229;
  `code/protax/README.md` says where to get the other two.
- **Raw reads and DADA2 intermediates.** NCBI BioProject PRJNA704912;
  `code/dada2_its2.R` reproduces the sequence table.
- **The manuscript.**

## Environment

vsearch v2.31.0, ITSx (reference), ITSxRust v0.3.0 (soil ASVs), PROTAX-fungi v1 with
Perl 5, Python 3 with numpy and matplotlib, DADA2 v1.38.0 on R 4.5.3, cutadapt v4.4
(GlobalFungi recurrence).

## License

MIT, see LICENSE.
