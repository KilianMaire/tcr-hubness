# Corpora, and why none of them are in this repository

Every corpus used here is somebody else's data. None is redistributed. Each is obtained from its
own source, under its own terms, and its path is given to the scripts by an environment variable
(`ITRAP_TCR`, `MCPAS_CSV`, and so on) or looked for under `data/` at the repository root.

| corpus | what it is | where it comes from | as used here |
|---|---|---|---|
| **10x dextramers, ITRAP-filtered** | paired alpha/beta clonotypes with a **physical** specificity label (dextramer binding), after the ITRAP filtering pipeline | 10x Genomics public datasets, filtered by ITRAP | 5,722 clonotypes, 43 pMHC, 4 donors. sha256 of the input file recorded at run time: `0630cb9e…f8b63` |
| **VDJdb** | curated TCR-epitope pairs from the published literature | vdjdb.cdr3.net, release of 3 June 2026 | 10,214 clonotypes, 46 epitopes, 23 HLA alleles, capped at 350 clonotypes per epitope |
| **McPAS-TCR** | independently curated TCR-pathology/epitope database | friedmanlab.weizmann.ac.il/McPAS-TCR | 543 clonotypes after removing the 22.8 % receptor-level overlap with the VDJdb sample |
| **IMMREP22** | the 2022 TCR-specificity benchmark, with 21 scored methods plus a random baseline | github.com/viragbioinfo/IMMREP_2022_TCRSpecificity | 17 epitopes, train and test splits as published. **Derived from VDJdb (23 June 2022), so it is a leaderboard here and NOT a fourth replication** |
| **TCR3d complexes** | 546 solved TCR-pMHC structures, used only to build the contact profile | tcr3d.ibbr.umd.edu | contact = any heavy atom below 4.5 Å; 346 alpha and 371 beta chains numbered by ANARCI |

## Where each script looks for its input

| environment variable | default, relative to the repository root | used by |
|---|---|---|
| `ITRAP_TCR` | — (required) | `corpus_domaine.py` |
| `VDJDB` | `data/vdjdb_full.txt` | `tour17_replication_vdjdb.py` |
| `MCPAS_CSV` | `data/mcpas.csv` | `tour22_replication_mcpas.py` |
| `IMMREP` | `data/IMMREP` | `tour23_immrep.py` |
| `TCR3D` | `data/TCR_complexes` | `tour6_contacts.py` |
| `MAT3DI` | `data/mat3di.out` | `distances.py`, for the 3Di comparison only |

`mat3di.out` is the Foldseek 3Di substitution matrix, distributed with Foldseek.

IMMREP22 was re-obtained on 2026-09-23 from `github.com/viragbioinfo/IMMREP_2022_TCRSpecificity`
at commit `8942484a902a4694628f0e4f828012884f76382e` (4 October 2022; the benchmark is frozen).
Round 23 rerun from that download reproduces every per-epitope AUC of
`analysis/tables/tour23_immrep.csv` to machine precision, so the download is the data the
published numbers were computed on. It is **not** copied into this repository; `IMMREP` points
at it.

## What is reproduced inside this repository, and what is not

Nothing from a third-party corpus is copied into this repository. The IMMREP22 published board is
re-fetched on demand by `analysis/scripts/recupere_classement_immrep.py` into a git-ignored file. The
IMMREP25 corpus (`IMMREP25` variable, file `immrep2025_for_release.tsv`) is read by round 39, which
rebuilds a local, git-ignored `tour39_corpus_immrep25.csv`. Rounds 37 to 41 produce only aggregate tables.

## Two format traps, recorded because ignoring them cost 670 clonotypes of 891

**McPAS mixes three gene-naming conventions in the same column.** `TRAV2-01` is an allele suffix,
`TRBV6-05` means the sub-gene `TRBV6-5`, and bare `TRAV29` means `TRAV29/DV5`. Resolving them
against the ANARCI reference is done in `gene()` in `analysis/scripts/tour22_replication_mcpas.py`.

**McPAS writes the same MHC allele two ways.** `HLA-A2:01` and `HLA-A*02:01` are one allele; left
as they are, they split a block in two. Normalised in `hla()` in the same file.

## Blocks excluded before reading

A block whose base rate exceeds 0.90 is dropped before any number is looked at, because a saturated
block cannot discriminate any method. One McPAS block at 0.9861 was removed on this rule.
