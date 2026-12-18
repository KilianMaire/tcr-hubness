# Pre-enregistrement du tour 39 : validation sur IMMREP25

Ecrit AVANT tout calcul d'evaluation sur IMMREP25. Seule la STRUCTURE du fichier a ete inspectee
(colonnes, etiquettes, vocabulaire des genes) pour pouvoir construire le corpus. Aucune mesure de
recuperation n'a ete lue.

## Pourquoi ce tour

Les tours 37 et 38 ont cherche une correction universelle et n'en ont pas trouve. Deux candidates
survivent en regime germinal controle et doivent etre confirmees hors echantillon :

- C7, echelle lue sur le repertoire de fond externe. Significative sur dextrameres
  (+0,1586, p = 0,0055) et VDJdb (+0,1382, p = 0,0270). Justification de principe, aucun reglage.
- C6 k=100, echelle locale a k elargi. Significative sur VDJdb (+0,1907, p = 0,0005) la ou
  k=20 ne l'est pas sous correction de multiplicite. Issue d'un BALAYAGE, donc d'un reglage.

C7 et k=100 ont ete choisies en connaissant les resultats. Ce tour est leur seule confirmation
possible, et IMMREP25 n'a servi a aucun calcul du projet jusqu'ici. Il n'est utilise QU'UNE FOIS.
Aucun reglage n'est autorise ici : si le resultat deplait, il est rapporte tel quel.

## Le corpus

`data_external/immrep25/immrep2025_for_release.tsv`. Structure etablie : 10 000 lignes qui sont
le produit croise de 1 000 recepteurs apparies distincts par 10 peptides de leur HLA. Chaque
recepteur est positif pour exactement un peptide. On ne garde que les lignes label = 1, ce qui
donne 1 000 recepteurs, 20 peptides, 50 par peptide, 2 HLA.

Noms de genes en nomenclature Adaptive (TCRAV08-03). Regle de conversion, fixee ici :
un recepteur est retenu seulement si ses genes V alpha ET beta se resolvent chacun vers UN SEUL
gene de la table ANARCI dont la germline reproduit EXACTEMENT les CDR1 et CDR2 observes dans le
fichier. Les genes J sont resolus par le nom. Tout recepteur non resolu est ecarte et compte.
Sur inspection structurelle, cette regle resout 998/1000 alpha et 967/1000 beta ; le taux de
perte joint sera rapporte.

Groupe de comparaison : le HLA (2 groupes de 500). Il n'y a pas de donneur dans ce banc. Bloc :
peptide x HLA, soit 20 blocs. Seuil 40 requetes par bloc, regle des blocs 0 < taux de base <= 0,90.

Le fond externe est celui du tour 29 (controles negatifs IMMREP22). Tout recepteur du fond
present dans IMMREP25 est retire avant de calculer l'echelle, et le nombre retire est rapporte.

## Ce qui est teste

Regime R1 (hors famille V stricte), le regime ou les deux candidates ont gagne. R3 (toutes paires,
meme HLA) est calcule et publie pour memoire, mais n'arbitre rien : 24 cellules des tours 37 et 38
l'ont deja trouve inerte.

Lectures comparees, toutes contre TCRdist sur les memes requetes, bootstrap hierarchique apparie,
4000 tirages, graine 20260825 :
  C1 echelle locale k=20 (la version publiee, temoin)
  C6 echelle locale k=100
  C7 echelle du fond externe

## Regle de decision, fixee d'avance

- C7 est CONFIRMEE si son intervalle a 95 % exclut zero par le haut en R1.
- k=100 est CONFIRME comme meilleur que k=20 si son intervalle exclut zero par le haut en R1
  ET si son estimation ponctuelle depasse celle de k=20.
- Si C1 k=20 echoue ici alors que C7 passe, cela renforce C7 ; si C1 passe et C7 echoue, la
  version publiee tient et c'est C7 qui tombe.
- Si les trois echouent, la revendication de correction ne survit pas a un corpus independant,
  et le manuscrit doit etre reecrit comme un papier de diagnostic et de critique d'evaluation.

Aucune correction de multiplicite n'est appliquee : trois comparaisons declarees d'avance, toutes
rapportees. Les intervalles sont lus tels quels.

## Limites connues d'avance

- 1 000 recepteurs, 50 par peptide : c'est petit, les intervalles seront larges.
- Le banc est EQUILIBRE par construction (50 positifs par peptide), ce qui ne ressemble a aucun
  repertoire reel. Un resultat positif ici ne transporte pas automatiquement vers un repertoire
  naturel, et je l'ecrirai.
- Les CDR1/CDR2 servent a la fois a resoudre le gene et a construire le cadre ; ce n'est donc
  pas un controle independant du cadre, seulement du NOM du gene.
