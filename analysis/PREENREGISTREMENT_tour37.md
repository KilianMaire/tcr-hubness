# Pré-enregistrement du tour 37 — la correction tient-elle hors du régime diagnostique ?

Écrit le 2026-09-23, **avant d'avoir lancé le moindre calcul du tour 37**. Aucune valeur de ce
tour n'était connue à la rédaction. Ce fichier existe pour qu'on puisse vérifier après coup que la
liste des conditions et la règle de décision n'ont pas été ajustées sur les résultats.

## La question

Le §3.2 du manuscrit mesure un gain de rappel sous **contrôle germinal strict**, un régime
construit pour exclure le partage de gènes V. La limitation 6 rapporte qu'hors de ce régime la
correction ne fait rien. Deux choses n'ont jamais été faites :

1. le régime ouvert n'a été testé **que sur le corpus dextramères**, celui dont l'intervalle
   contient zéro et que le papier déclare peu fiable ; VDJdb, qui porte le résultat, ne l'a jamais
   été ;
2. aucune correction **autre que l'échelle locale k=20** n'a été essayée hors du régime strict.

Il est donc possible qu'il existe une correction qui tienne dans les trois régimes, et possible
qu'il n'en existe pas. Ce tour tranche.

## Conditions, fixées maintenant : 3 corpus × 3 régimes

Corpus : dextramères ITRAP, VDJdb, McPAS-TCR (seuil de bloc 30 au lieu de 40, comme partout).

| régime | masque de candidats | statut |
|---|---|---|
| R1 hors famille V stricte | familles V différentes sur les deux chaînes | régime publié |
| R2 gène V différent | gènes V différents sur les deux chaînes | intermédiaire |
| R3 toutes paires, même donneur | aucun masque | **le cas d'usage** |

## Corrections candidates, fixées maintenant

C0 TCRdist (référence), C1 échelle locale k=20, C2 NICDM k=20, C3 proximité mutuelle,
C4 échelle globale (témoin sans justification en hubness).

k n'est pas ajusté. Aucune autre candidate ne sera ajoutée après avoir vu une sortie ; si une
sixième idée vient en cours de route, elle fera l'objet d'un tour distinct, déclaré comme
postérieur.

## Mesure et règle de décision, fixées maintenant

Gain macro à P@10, règle des blocs appliquée (0 < taux de base ≤ 0,90), intervalle par bootstrap
hiérarchique apparié, 4 000 tirages, graine 20260825, mêmes indices pour les deux méthodes.

Une correction est dite **universelle** si son intervalle exclut zéro par le haut dans les
**9 cellules** (3 corpus × 3 régimes). Correction de Holm sur les 4 candidates, par cellule.

- 9 cellules sur 9 → universelle.
- R3 obtenu sur VDJdb **et** dextramères, R1 et R2 conservés → la limitation 6 tombe, et on le
  dit comme tel, sans parler d'universalité.
- R3 manqué → **la limitation 6 est confirmée et renforcée**, elle passe de « testée sur un
  corpus » à « testée sur trois », et le papier doit être écrit comme un papier de mesure.

Les trois issues sont rapportées telles quelles. Les 9 cellules sont publiées dans
`analysis/tables/tour37_regimes.csv` quel que soit le résultat, y compris les candidates perdantes.

## Ce à quoi ce tour ne répond pas

La chaîne bêta seule, la clusterisation, le corpus indépendant IMMREP25 et le fond externe sur
McPAS sont d'autres points faibles, non couverts ici. Ils feront l'objet de tours séparés, chacun
avec son pré-enregistrement.

## Attente déclarée avant calcul

R3 comprime le gain, puisque les taux de base y sont bien plus élevés (4,3655 contre 1,3720 sur les
dextramères) : un effet réel y sera plus petit et plus dur à borner. Je m'attends à ce que R1 et R2
passent et à ce que R3 échoue pour l'échelle locale. Si R3 passe, c'est un résultat, et le fait que
je ne l'attendais pas est écrit ici.
