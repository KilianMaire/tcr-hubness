"""Reetablit deux chiffres du manuscrit qui n'etaient imprimes par aucun tour.

Pourquoi ce fichier. Le §3.7 cite la part des recepteurs qui partagent leur beta avec un autre
recepteur, et la taille du plus gros groupe de betas identiques ; le §3.2 cite la part du delta
non filtre portee par les deux blocs a faible taux de base. Les trois valeurs etaient exactes
mais ne vivaient que dans la docstring d'amendement de tour34_beta_seule.py, jamais dans une
sortie executable. Une valeur qu'aucun log ne porte n'est pas citable : ce script les imprime.

Il ne recalcule aucune distance. Le partage de beta est un comptage sur le corpus ; la part du
delta se lit sur les gains par bloc deja tabules par le tour 10.

    CORPUS_DIR=<dossier des corpus> python3 analysis/scripts/verif_chiffres_manuscrit.py

Controle interne. Le comptage des betas ambigues doit rendre 20,1 % / 3,6 % / 0,0 % et 3851 /
8994 / 480 betas uniques, qui sont dans analysis/logs/tour34.log ; la moyenne des gains par bloc
doit rendre 1,3720 -> 1,6178, qui est dans analysis/logs/tour10.log. Si l'un des deux s'ecarte,
la definition de cle ou la table a change et le reste de la sortie ne vaut rien.
"""
import csv, os, sys
from collections import Counter, defaultdict
from pathlib import Path

ICI = Path(__file__).resolve()
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", ICI.parents[2]))
TABLES = BASE / "tables"


def partage_beta():
    """Part des recepteurs partageant leur beta, et plus gros groupe de betas identiques."""
    print("=== A. duplication de la chaine beta (cle vb|cdr3_b, celle de tour34) ===")
    for nom, f in (("dextrameres ITRAP", "corpus.csv"),
                   ("VDJdb", "corpus_vdjdb.csv"),
                   ("McPAS-TCR", "corpus_mcpas.csv")):
        chemin = CORPUS / f
        if not chemin.exists():
            sys.exit(f"corpus absent : {chemin} (donner CORPUS_DIR)")
        lignes = list(csv.DictReader(open(chemin)))
        cle = [f"{r['vb']}|{r['cdr3_b']}" for r in lignes]
        c = Counter(cle)
        epitopes = defaultdict(set)
        for k, r in zip(cle, lignes):
            epitopes[k].add(r["pmhc"])
        partagee = sum(1 for k in cle if c[k] > 1)
        ambigue = sum(1 for k in cle if len(epitopes[k]) > 1)
        uniques = len({k for k in cle if len(epitopes[k]) == 1})
        n = len(lignes)
        print(f"  {nom:18s} n={n:6d}  partagent leur beta {partagee:5d} ({100*partagee/n:.1f} %)"
              f"  plus gros groupe {max(c.values()):4d}"
              f"  | CONTROLE beta ambigue {ambigue:5d} ({100*ambigue/n:.1f} %),"
              f" {uniques} betas uniques")


def part_du_delta():
    """Part du delta non filtre portee par chaque bloc dextramere."""
    print("\n=== B. d'ou vient le delta non filtre sur les dextrameres (10 blocs, tour 10) ===")
    gains = {r["bloc"]: (float(r["TCRdist (cadre IMGT)"]), float(r["echelle locale"]))
             for r in csv.DictReader(open(TABLES / "tour10_par_bloc.csv"))}
    taux = {r["bloc"]: float(r["taux_de_base"])
            for r in csv.DictReader(open(TABLES / "blocs_dextrameres_taux_de_base.csv"))}
    n = len(gains)
    brut = sum(a for a, _ in gains.values()) / n
    corr = sum(b for _, b in gains.values()) / n
    total = corr - brut
    print(f"  CONTROLE gain macro {brut:.4f} -> {corr:.4f} ; delta {total:+.4f}")
    print(f"  {'bloc':28s} {'taux':>8s} {'contribution':>13s} {'part':>8s}")
    for k in sorted(gains, key=lambda k: -(gains[k][1] - gains[k][0])):
        c = (gains[k][1] - gains[k][0]) / n
        print(f"  {k:28s} {taux[k]:8.4f} {c:+13.4f} {100*c/total:+7.1f} %")
    # les DEUX PLUS GROS CONTRIBUTEURS, pas les deux plus faibles taux : c'est la phrase du
    # manuscrit, qui observe ensuite que tous deux ont un taux de base tres bas.
    tete = sorted(gains, key=lambda k: -(gains[k][1] - gains[k][0]))[:2]
    part = sum((gains[k][1] - gains[k][0]) / n for k in tete)
    negatifs = [k for k in gains if gains[k][1] < gains[k][0]]
    print(f"  les deux plus gros contributeurs, {tete[0]} (taux {taux[tete[0]]:.4f}) et "
          f"{tete[1]} (taux {taux[tete[1]]:.4f}) :")
    print(f"      {part:+.4f}, soit {100*part/total:.0f} % du delta ; {len(negatifs)} blocs negatifs")


if __name__ == "__main__":
    partage_beta()
    part_du_delta()
