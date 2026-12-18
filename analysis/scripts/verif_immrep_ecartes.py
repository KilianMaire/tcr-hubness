"""Compte les recepteurs d'IMMREP22 ecartes faute de gene resoluble par ANARCI.

Pourquoi ce fichier. Le §3.3 du manuscrit cite la part des recepteurs du banc perdus au placement
dans le cadre IMGT. Le tour 23 applique bien ce filtre, mais n'imprime que les effectifs CONSERVES,
si bien que la part ecartee n'etait etablie par aucune sortie executable. Ce script la produit,
par le chemin de code du tour 23 lui-meme : il importe ses propres `lit` et `cadre`, et se contente
de comparer le nombre de lignes lues au nombre de lignes gardees.

Il ne calcule aucune distance et aucune AUC. La cause d'un rejet est unique et tient en une ligne
de corpus_domaine.domaine : le gene V ou le gene J n'a pas d'entree humaine dans les germlines
ANARCI, ou le CDR3 fait moins de cinq residus.

    IMMREP=<banc> .venv/bin/python analysis/scripts/verif_immrep_ecartes.py

Controle interne. Les effectifs de test conserves doivent reproduire la colonne n_test de
analysis/tables/tour23_immrep.csv, et le nombre de positifs d'entrainement conserves la colonne
n_pos_train. Si l'un des deux devie, le banc telecharge n'est pas celui sur lequel le tour 23 a
tourne et le reste de la sortie ne vaut rien.
"""
import csv, sys
from pathlib import Path

ICI = Path(__file__).resolve()
sys.path.insert(0, str(ICI.parent))
from tour23_immrep import lit, cadre, IMMREP, K                              # noqa: E402

TABLE = ICI.parents[1] / "tables" / "tour23_immrep.csv"


def main():
    attendu = {r["epitope"]: (int(r["n_test"]), int(r["n_pos_train"]))
               for r in csv.DictReader(open(TABLE))}
    epitopes = sorted(p.stem for p in (IMMREP / "true_set").glob("*.txt")
                      if (IMMREP / "training_data" / p.name).exists()
                      and (IMMREP / "test_set" / p.name).exists())
    print(f"banc : {IMMREP}")
    print(f"{len(epitopes)} epitopes avec les trois fichiers ; {len(attendu)} notes par le tour 23\n")
    print(f"  {'epitope':12s} {'train lu':>9s} {'garde':>7s} {'ecarte':>7s} "
          f"{'test lu':>9s} {'garde':>7s} {'ecarte':>7s}  controle")
    t_lu = t_gd = e_lu = e_gd = 0
    for ep in epitopes:
        tr, te = lit(IMMREP / "training_data" / f"{ep}.txt"), lit(IMMREP / "test_set" / f"{ep}.txt")
        g_tr, _ = cadre(tr)
        g_te, _ = cadre(te)
        if ep not in attendu:
            print(f"  {ep:12s} {len(tr):9d} {len(g_tr):7d} {len(tr)-len(g_tr):7d} "
                  f"{len(te):9d} {len(g_te):7d} {len(te)-len(g_te):7d}  NON NOTE par le tour 23")
            continue
        n_test, n_pos = attendu[ep]
        pos = int((tr.Label.values[g_tr] == 1).sum())
        ok = "ok" if (len(g_te) == n_test and pos == n_pos) else \
             f"** ECART ** n_test {len(g_te)} vs {n_test}, positifs {pos} vs {n_pos}"
        print(f"  {ep:12s} {len(tr):9d} {len(g_tr):7d} {len(tr)-len(g_tr):7d} "
              f"{len(te):9d} {len(g_te):7d} {len(te)-len(g_te):7d}  {ok}")
        t_lu += len(tr); t_gd += len(g_tr); e_lu += len(te); e_gd += len(g_te)
    print(f"\n  sur les {len(attendu)} epitopes notes :")
    print(f"    entrainement  {t_lu} lus, {t_gd} gardes, {t_lu-t_gd} ecartes "
          f"({100*(t_lu-t_gd)/t_lu:.2f} %)")
    print(f"    test          {e_lu} lus, {e_gd} gardes, {e_lu-e_gd} ecartes "
          f"({100*(e_lu-e_gd)/e_lu:.2f} %)")


if __name__ == "__main__":
    main()
