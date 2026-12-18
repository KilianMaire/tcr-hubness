# Pre-enregistrement du tour 40 : la chaine beta seule, avec les autres corrections

Ecrit AVANT tout calcul du tour 40.

## Statut : EXPLORATOIRE, sans validation possible

IMMREP25 a ete consomme au tour 39 et il ne reste aucun corpus independant. Rien de ce que ce tour
peut produire ne pourra etre confirme hors echantillon dans ce projet. Toute cellule positive sera
rapportee comme une HYPOTHESE a tester ailleurs, jamais comme un resultat etabli. C'est la raison
pour laquelle ce tour vient apres la validation et non avant.

## Question

La limitation 4 du manuscrit dit que le benefice de recuperation est confine au domaine apparie :
en beta seule le diagnostic de hubness survit mais la correction ne fait rien. Cette limitation
repose sur UNE SEULE correction, l'echelle locale k=20 (tour 34). Les tours 37 et 38 ont montre que
les candidates de la classe separable ne se comportent pas toutes pareil. La limitation peut donc
etre vraie de l'echelle locale et fausse de la classe.

C'est la limitation la plus lourde en pratique : l'essentiel des donnees de repertoire disponibles
est du bulk beta seul.

## Lecture retenue

Le tour 34 a etabli que la beta BRUTE n'est pas interpretable : 20,1 % des recepteurs dextrameres et
3,6 % de ceux de VDJdb portent une beta associee a plusieurs epitopes, et des betas identiques sont
a distance nulle. La lecture principale est donc la BETA DEDUPLIQUEE, construite par la fonction
`sans_doublons_beta` du tour 34, sans modification. La beta brute est calculee et publiee a cote,
pour que l'ecart reste visible.

Controle obligatoire : les effectifs apres deduplication doivent reproduire ceux du tour 34
(3851 dextrameres, 8994 VDJdb, 480 McPAS). Si un seul differe, le tour est faux et je l'ecris.

## Candidates

Toutes appliquees a la matrice beta seule :
  C1 echelle locale k=20 (la version publiee, temoin)
  C2 NICDM k=20
  C3 proximite mutuelle
  C4 echelle globale
  C7 echelle du fond externe, calculee SUR LA BETA du fond, pas sur le domaine apparie
  C6 echelle locale k = 5, 50, 100

## Regimes, mesure

R1beta : famille V beta differente. C'est le controle affaibli du tour 34, faute d'une seconde
chaine, et il le reste ici. R3beta : toutes paires du meme donneur.
Gain macro P@10, regle des blocs 0 < taux de base <= 0,90, seuil 40 requetes (30 pour McPAS),
bootstrap hierarchique apparie, 4000 tirages, graine 20260825. Holm sur les 8 candidates de chaque
cellule.

## Regle de decision, fixee d'avance

- La limitation 4 TOMBE seulement si une candidate obtient un intervalle excluant zero par le haut
  avec p de Holm < 0,05 sur les DEUX corpus principaux (dextrameres et VDJdb) en beta dedupliquee,
  regime R1beta. Une seule des deux ne suffit pas : le tour 37 a montre qu'une cellule isolee ne
  tient pas.
- Si aucune candidate n'y arrive, la limitation 4 est confirmee et elargie de une a huit
  corrections, ce qui la renforce au lieu de l'affaiblir.
- Les 48 cellules sont publiees dans `analysis/tables/tour40_beta.csv` quel que soit le resultat.

## Attente declaree avant calcul

Je m'attends a un echec. Le tour 34 montre que l'asymetrie de N10 en beta brute MONTE sous
correction (+8,3377 -> +9,3480 sur les dextrameres), ce qui est le signe que la geometrie beta ne
se comporte pas comme la geometrie appariee. Si une candidate passe, le fait que je ne l'attendais
pas est ecrit ici.
