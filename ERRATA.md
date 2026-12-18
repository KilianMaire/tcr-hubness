# Errata

Defects found in this repository after the fact, what they affected, and what was done.
One entry below changes a number, and it is the first one: the adversarial control of round 24
was computing something other than what it declared. Every other entry is a reporting or
labelling defect whose rerun reproduced the underlying values exactly.

## 2026-08-26 — the adversarial control of round 24 was returning an all-zero matrix

**What it was.** `tour24_alternatives.echelle_globale` set the diagonal of the distance matrix
to `np.inf` and then took the row mean. The mean of a row containing an infinity is an infinity,
so the scale was infinite for every receptor and the returned matrix was identically zero: on
VDJdb, zero non-zero entries out of 104,325,796. What the control ranked was therefore not a
rescaled distance but the row order of the input file, which `np.argsort` returns on ties. In
`corpus_vdjdb.csv`, 99.6 % of consecutive rows share their pMHC. The published +2.2028 measures
the sort order of a file.

**What it affected, and what it did not.** It affected only the control row. Round 36 verifies
that the published headline results are untouched: reshuffling the corpus rows, which changes
no distance and no label and moves only the tie-breaking, leaves the raw gain and the local
scaling gain within 0.0020 over five draws. Partial ties dilute; only total degeneracy speaks.

**Which direction it erred in.** For the conclusions of this work in appearance and against them
in substance. It appeared to show that the macro measure rewards an absurd transform, which
justified retreating to the IMMREP22 AUC. That retreat was right, but the reason given for it
was void.

**What was done.** `echelle_globale` now removes the diagonal by subtraction, round 24 was
rerun, and every other row of `analysis/tables/tour24_alternatives.csv` reproduced exactly. The
control row changes on both corpora: on ITRAP from a gain of 0.8211 to **1.5562**, and on VDJdb
from 3.6333 to **1.4992**. Round 36 documents what the corrected control shows, and the faulty
computation is kept there, and only there, so the proof stays runnable.

**Rounds 24 and 35 were both rerun**, and `analysis/draws/` changed only in the two control
vectors. One incidental finding came out of that rerun and is not related to the defect above:
the committed `analysis/logs/tour35.log` was **stale**. Its section C carried `** ECART **` on
every line, and a fresh run at the same commit, on an untouched worktree, reproduces every tour
value and prints `ok` throughout. The log did not correspond to the script and draws committed
beside it. It has been regenerated.

**And the corrected control is not degenerate, which is the substantive part.** A global
per-receptor scale, one number each and no neighbour consulted, beats TCRdist with an interval
excluding zero on both large corpora, and local scaling does **not** beat it on the macro gain:
the paired interval contains zero on all three corpora. What separates them is the hub
structure, which local scaling dismantles (skewness +1.26 to +0.25) and the global scale leaves
standing (+1.26 to +1.07). On the inductive benchmark the two do separate, and in the direction
the note needs: IMMREP22 gives 0.8091 raw, **0.8394** for local scaling and **0.8215** for the
global scale, paired Wilcoxon **p = 0.0129**. The faulty control scores 0.5000 there on all
seventeen epitopes, which is what an all-zero matrix must score. Round 24's conclusion stands, on
better evidence than it had.

## 2026-08-26 — a confidence interval lying entirely below zero was labelled "contains zero"

**What it was.** Five scripts printed the annotation `<-- contient zero` whenever the lower
bound of a bootstrap interval was not strictly positive. When the upper bound was also
negative, that annotation was wrong: such an interval excludes zero, on the unfavourable side.
The printed bounds themselves were always correct, and the result tables in `analysis/tables/`
were never affected.

**Which direction it erred in.** Against the conclusions of this work, never for them. Every
mislabelled line was a scale that harms retrieval, reported as merely inconclusive when it was
significantly harmful.

**Where it mattered most.** `analysis/logs/tour31.log`, the row where the neighbourhood scale
is adjusted for CDR3 length and generation probability on the dextramer corpus: the interval
is [-0.7173 ; -0.0040] and that scale is significantly harmful, not inconclusive.

**What was done.** The five scripts now distinguish the two cases, and `tour31`, `tour33` and
`tour33c` were rerun from the corrected scripts. The reruns reproduced every number to four
decimals, so only the annotations changed.

**What remains uncorrected, deliberately.** `analysis/logs/tour33_passe1.log` still carries the
old annotations on nine lines. That log records the state of round 33 before its amendment, and
regenerating it from the current script would misrepresent what was run at the time. It is
superseded in full by `analysis/logs/tour33.log`, which covers the same scales and more.

**Scripts never affected.** The other rounds annotate only the favourable case, printing
`<-- IC exclut zero` when the lower bound is positive and nothing otherwise, so they could not
make this claim.
