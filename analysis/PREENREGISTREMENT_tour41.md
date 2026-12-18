# Pre-enregistrement du tour 41 : la clusterisation echoue-t-elle PARCE QUE la distance
# corrigee n'est pas une metrique ?

Ecrit AVANT tout calcul du tour 41.

## Statut : EXPLORATOIRE, sans validation possible

Comme le tour 40. IMMREP25 est consomme. Toute amelioration trouvee ici est une hypothese.

## Question

La limitation 7 du manuscrit joint deux affirmations sans les separer : la clusterisation ne
s'ameliore pas, ET la distance corrigee n'est pas une metrique, ce qui interdit les outils du
domaine. Le tour 13 mesure la premiere : a lien moyen, dans chaque donneur, l'echelle locale fait
chuter l'ARI de 0,1810 (TCRdist, K=4x) a 0,0372, tandis que l'AMI bouge peu.

Le lien causal entre les deux n'a jamais ete teste. Si la chute d'ARI vient de la violation de
l'inegalite triangulaire, une reparation metrique doit la recuperer. Si elle n'en vient pas,
la limitation 7 se scinde en deux faits independants et le manuscrit doit le dire.

## Portee du calcul

La clusterisation du tour 13 se fait DANS chaque donneur. La propriete metrique n'a donc besoin
d'etre retablie que sur chaque sous-matrice par donneur, ce qui rend les calculs exacts abordables.
Aucun resultat inter-donneurs n'est produit.

## Partie A : mesurer la non-metricite

Par donneur, sur la matrice corrigee par echelle locale k=20 : proportion de triples (i,j,k)
violant d(i,j) <= d(i,k) + d(k,j), et violation maximale. Exact quand le donneur compte au plus
1500 recepteurs, sinon sur 10^7 triples tires au hasard, et la methode employee est indiquee pour
chaque donneur. TCRdist est mesuree de la meme facon comme temoin : elle est une somme de
distances par position et devrait violer peu ou pas.

## Partie B : deux reparations, declarees d'avance

- R_add : ajouter la constante minimale c qui retablit l'inegalite, c = max sur les triples de
  d(i,j) - d(i,k) - d(k,j), bornee a zero. Cette reparation NE CHANGE AUCUN RANG a requete fixee,
  donc le gain de recuperation est necessairement inchange ; c'est ce qui en fait un test propre
  de l'effet metrique seul sur la clusterisation.
- R_clo : la fermeture metrique, d''(i,j) = plus court chemin, par Floyd-Warshall dans chaque
  donneur. Elle est canonique mais modifie les rangs, donc son gain de recuperation est recalcule
  et rapporte, pas suppose.

## Mesures

Clusterisation par agglomeration a lien moyen dans chaque donneur, comme au tour 13, balayage
K = 1x, 2x, 4x, 8x, 16x le nombre de pMHC du donneur, ARI et AMI contre le pMHC. Lectures
comparees : TCRdist, echelle locale k=20, R_add, R_clo. Le gain macro P@10 est recalcule pour
les quatre afin qu'aucune amelioration de clusterisation ne soit lue sans son cout en recuperation.

## Regle de decision, fixee d'avance

- La limitation 7 se SCINDE (non-metricite et echec de clusterisation sont independants) si aucune
  des deux reparations ne rattrape l'ARI de TCRdist au K ou TCRdist culmine, sur les deux corpus
  principaux.
- La limitation 7 se REDUIT a un probleme de metrique si une reparation atteint ou depasse l'ARI de
  TCRdist a ce K sur les deux corpus principaux, en conservant un gain de recuperation positif.
- Toute autre configuration est rapportee comme non concluante, sans etre arrangee.
- Les lectures sont publiees dans `analysis/tables/tour41_metrique.csv` quel que soit le resultat.

## Attente declaree avant calcul

Je m'attends a la SCISSION. L'ARI chute pendant que l'AMI tient, ce qui ressemble a un probleme de
structure de partition (tailles de clusters desequilibrees) plutot qu'a une violation d'inegalite,
laquelle penaliserait les deux indices ensemble. Si une reparation rattrape l'ARI, le fait que je
ne l'attendais pas est ecrit ici.
