# Hubness in TCR distance spaces

**Exploratory through round 36, run without pre-registration; rounds 37 to 41 were pre-registered (`analysis/PREENREGISTREMENT_tour*.md`). Three adversarial readings applied.**

TCRdist's paired-domain distance space is **hub-dominated**: the occurrence count N₁₀ has skewness
+1.26 to +1.50 across three corpora, and 2.4 % to 3.4 % of each corpus is retrieved by no query at
all. Dividing each distance by the crowding of the two receptors' own neighbourhoods, one line with
an untuned parameter, collapses both quantities and improves same-epitope retrieval. That is the
whole claim. The write-up is the bioRxiv preprint (submission BIORXIV/2026/758726); this repository holds the code, logs
and tables behind it. The numbers in the two tables below are those of the earlier methods note, and the reason it stayed a note is in this file.

## What holds

| | | |
|---|---|---|
| **VDJdb**, 41 blocks | 1.5284 → **1.6702** | +0.1418, block-level interval [+0.0079 ; +0.3016], 26/41 blocks improved |
| **IMMREP22**, protocol and inductive metric fixed by others | 0.8091 → **0.8394** | +0.0303, 14/17 epitopes, paired Wilcoxon p = 0.0026 |
| same benchmark, CDR3 Levenshtein | 0.7675 → 0.7853 | +0.0179, p = 0.056 |
| same benchmark, SCEPTR | 0.8162 → 0.8271 | +0.0109, p = 0.19 |
| scale read off an **external** reference set | — | +0.1181 on VDJdb, 0.8457 on IMMREP22 (16/17) |

The scale needs neither the corpus nor a real repertoire: 250 receptors, one donor, or an OLGA
synthetic pre-selection repertoire all work, so the correction deploys on a single receptor pair
with no human data. Two other hubness reductions (NICDM, mutual proximity) reproduce the gain, so
the effect belongs to the space and not to this estimator.

## What does not hold, and why this is a note

- **The macro gain is indifferent to the mechanism.** A global scale, one number per receptor and
  no neighbour consulted, matches local scaling on it: the paired interval contains zero on all
  three corpora (+0.0616, +0.0524, +0.3477), while the hub structure it leaves standing is quite
  different (+1.07 against +0.25). The retrieval measure alone cannot carry an argument; the
  inductive benchmark does separate the two (0.8394 against 0.8215, p = 0.0129). An earlier version
  of this bullet reported +2.2028 for that control and read it as degeneracy; see `ERRATA.md`.
- **CDR3 length alone**, with no distance computed, recovers a third to a half of the benefit
  (+0.0585 on VDJdb, +0.0175 on the benchmark). The neighbourhood residual after removing length and
  Pgen is **not significant on its own**.
- **The larger half of the benchmark gain is per-test-point score normalisation**, not the
  candidate-side hub penalty: candidate side alone +0.0080, query side alone +0.0243.
- **The dextramer corpus is unreliable here.** Two blocks with base rates 0.0405 and 0.0091 carry
  113 % of its delta, four blocks are negative, and its block-level interval contains zero.
- **The germline-controlled regime is a diagnostic, not a use case.** Outside it the correction is
  flat: 5.3732 → 5.3223 at P@1.
- **No absolute leaderboard placement is claimed.** Only the paired delta is supported.
- **The natural competitors were not run**: ALICE and TCRNET on neighbourhood enrichment.

## What is genuinely new, and what is not

Not new: the estimator (Zelnik-Manor 2004; hubness reduction, Schnitzer 2012), its transposition to
biology (Amblard 2022, single-cell), and the observation that receptor neighbourhoods differ in
density — **Dash et al. 2017, our own reference [1], already defines the NN-distance and reports it
correlating with generation probability at R = −0.45**; `tcrdist3` fits a background-adjusted radius
for the same reason; ALICE and TCRNET normalise neighbour counts by Pgen or a control repertoire and
beat `tcrdist3` at that task (Lupyr 2025); Frolenkova 2025 weights precision inversely by local
sequence density on receptor embedding spaces.

New: the hubness measurement itself on a receptor distance, a distance-level correction evaluated by
retrieval and on a public inductive benchmark, and the demonstration that **it is not a Pgen
normalisation** — generation probability used as the scale *hurts* (−0.1959 on VDJdb, −0.0002 on the
benchmark), and log s is explained by Pgen and length with R² = 0.030.

## What is here

```
figures/make_note_figures.py                     the note's two figures
figures/make_figures.py                          the seven figures of the superseded long version
analysis/results_fr.md                           full exploratory write-up, French, rounds 1 to 32
analysis/PREENREGISTREMENT_tour37..41.md         protocols fixed before the rounds 37 to 41 were computed
analysis/scripts/                                one file per round
analysis/logs/                                   the raw output of every round, as run
analysis/tables/                                 result tables
data/PROVENANCE.md                               where each corpus comes from, and its traps
```

## Reproducing

```sh
pip install -r requirements.txt
```

Corpora are third-party and are **not** redistributed here (IMMREP25 included: `tour39_immrep25.py` rebuilds its
corpus locally from the original release, path in `IMMREP25`, and writes it to a git-ignored file), nor is the IMMREP22
result table, whose repository carries no licence; `analysis/scripts/recupere_classement_immrep.py` fetches it from the
source. Paths come from environment variables (`CORPUS_DIR`, `IMMREP`, `VDJDB`, `MCPAS_CSV`,
`TCR3D`, `MAT3DI`); see `data/PROVENANCE.md` for where each corpus is obtained and on what terms.

```sh
python analysis/scripts/tour1_aa.py                 # validates the frame against tcrdist3
python analysis/scripts/tour17_replication_vdjdb.py # the corpus that carries the note
python analysis/scripts/tour23_immrep.py            # the benchmark
python analysis/scripts/tour31_pgen_vs_sigma.py     # the scale is not Pgen
python analysis/scripts/tour32_regle_blocs.py       # the block rule, applied and bounded
```

## Licence and citation

Code is MIT (`LICENSE`); `CITATION.cff` carries the citation. Two dependencies deserve a note:
**OLGA is GPL-3.0** and is imported only by rounds 30 and 31, and **ANARCI** carries its own terms.
Nothing in this repository redistributes them, nor any corpus.

## Honesty notice

This work was run **without pre-registration**, its evaluation measure was chosen after inspecting
the data, and it has been through three adversarial readings that removed several of its original
claims: a claim to beat TCRdist, every absolute leaderboard placement, and a block-exclusion rule
the methods described as applied everywhere when it existed in one script only. Two of our own
controls were found faulty and are corrected in place. What survived is in the preprint and the note, at its real
size; what did not is recorded in `ERRATA.md`. This public repository starts from a cleaned snapshot of the private working repository (third-party sequences removed), so its history does not show the intermediate states. Read the bounds above
before reusing any number from here.
