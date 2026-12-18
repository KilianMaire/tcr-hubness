# Pre-enregistrement du tour 38 : le plafond de la classe separable

Ecrit AVANT tout calcul du tour 38. Le tour 37 a montre qu'aucune des quatre candidates n'est
universelle et qu'aucune n'aide en regime ouvert. Ce tour ne cherche pas une cinquieme candidate
au hasard : il borne ce que la classe entiere peut donner, puis n'essaie que des candidates
motivees a l'interieur de cette borne.

## Statut de cette recherche

Elle est POST HOC : les candidates sont choisies en connaissant les resultats du tour 37. Ce qui
en sortira ne pourra pas etre presente comme une confirmation. Le corpus IMMREP25
(`data_external/immrep25/immrep2025_for_release.tsv`, 10 000 recepteurs apparies) est declare
JEU DE VALIDATION et n'est touche par AUCUN calcul de ce tour. Toute candidate qui passerait ici
devra etre confirmee sur lui, une seule fois, sans reglage.

## Le fait qui structure le tour

Verifie au tour 24 : au rang, `d(i,j)/sqrt(s_i s_j)` ordonne comme `d(i,j)/sqrt(s_j)`. Toute
correction divisive separable se reduit donc, pour P@k, a une penalite scalaire par candidat.
C1 (echelle locale), C2 (NICDM) et C4 (echelle globale) sont trois choix de ce scalaire. C3
(proximite mutuelle) n'est pas separable et reste hors de la classe.

## Partie A : le plafond oracle

Question : la classe separable peut-elle aider en regime ouvert, meme au mieux ?

On construit une penalite QUI CONNAIT LES ETIQUETTES, donc irrealisable, pour borner la classe :

    nuisance(j) = #{i : j dans le top-10 de i, y_i != y_j} - #{i : j dans le top-10 de i, y_i == y_j}

On bannit les m candidats de plus forte nuisance (colonne mise a +inf, cas extreme et binaire de
la penalite) et on relit le gain macro pour m = 0, 25, 50, 100, 200, 400, 800.

Ce n'est PAS une borne superieure demontree sur la classe : c'est une famille binaire etendue,
evaluee avec les etiquettes. Elle sera rapportee comme telle, jamais comme un maximum.

Lecture fixee d'avance :
- si la courbe reste plate en R3 sur les trois corpus, alors meme une penalite par candidat
  informee par les etiquettes n'aide pas, et aucune candidate non supervisee de cette classe ne
  le pourra. La recherche s'arrete, et c'est un resultat.
- si la courbe monte nettement en R3, le probleme est l'ESTIMATION du scalaire, pas la classe,
  et la partie C devient justifiee.

## Partie B : la reduction est-elle generale ?

On verifie numeriquement, sur les trois corpus, que le gain macro de C2 et C4 est identique a
celui de leur moitie candidat seule, comme le tour 24 l'avait montre pour C1. Si l'egalite tombe
pour l'une d'elles, le cadre de ce tour est faux et je l'ecris.

## Partie C : candidates non supervisees, motivees

Toutes dans la classe separable, donc toutes definies par leur scalaire s_j :

- C5 penalite directe par le comptage d'occurrences : s_j = N_10(j), la quantite meme que le
  diagnostic mesure. Jamais essayee dans ce projet.
- C6 echelle locale avec k balaye : k = 5, 10, 50, 100. Repond a la limitation « k=20 non regle ».
- C7 echelle du fond externe, ramenee dans ce cadre pour comparaison.

Le balayage de k est un REGLAGE. Les quatre valeurs sont publiees ; retenir la meilleure serait
une selection, donc tout k choisi ici n'a de valeur qu'apres validation sur IMMREP25.

## Regimes, corpus, mesure

Regimes R1 (hors famille V stricte, le regime publie) et R3 (toutes paires, meme donneur, le cas
d'usage). R2 est omis : le tour 37 le montre intermediaire et il n'arbitre rien.
Corpus : dextrameres ITRAP, VDJdb, McPAS-TCR. Mesure : gain macro P@10, regle des blocs
0 < taux de base <= 0,90, seuil 40 requetes (30 pour McPAS). Bootstrap hierarchique apparie,
4000 tirages, graine 20260825.

## Engagement

Toutes les cellules sont publiees dans `analysis/tables/tour38_plafond.csv`, y compris les
candidates perdantes et les valeurs de k perdantes. Si la partie A est plate, je le rapporte
comme un resultat negatif et je n'ajoute pas de candidate supplementaire pour le contourner.
