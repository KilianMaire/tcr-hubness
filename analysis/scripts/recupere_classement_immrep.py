"""Recupere le classement publie d'IMMREP22 depuis le depot du banc.

Pourquoi un script plutot qu'un fichier. Le depot IMMREP22 ne porte PAS de fichier de licence, si
bien que redistribuer son tableau de resultats dans un depot public serait une redistribution sans
titre. On le telecharge donc a la demande, ce qui laisse la source faire foi.

Le fichier obtenu est `evaluation/microaucs.csv` : 21 methodes notees plus une ligne hasard, une
colonne par epitope et une colonne `_Average`. Il n'est utilise que comme point de comparaison
publie, jamais comme corpus.
"""
import sys, urllib.request
from pathlib import Path

URL = ("https://raw.githubusercontent.com/viragbioinfo/IMMREP_2022_TCRSpecificity/"
       "main/evaluation/microaucs.csv")
CIBLE = Path(__file__).resolve().parents[1] / "tables" / "immrep22_published_board.csv"


def main():
    CIBLE.parent.mkdir(parents=True, exist_ok=True)
    print(f"telechargement de {URL}")
    with urllib.request.urlopen(URL, timeout=60) as r:
        contenu = r.read()
    CIBLE.write_bytes(contenu)
    n = contenu.decode("utf-8", "replace").count("\n")
    print(f"ecrit dans {CIBLE} ({n} lignes)")
    print("Ce fichier est ignore par git : il appartient aux auteurs du banc.")


if __name__ == "__main__":
    sys.exit(main())
