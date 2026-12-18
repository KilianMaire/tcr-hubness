# Battre TCRdist : ce qui marche est la correction de densité, pas la structure

**Phase exploratoire du 25 août 2026, sans pré-enregistrement, à la demande.** Rien ici n'entre
au registre des affirmations tant qu'une relecture adverse n'a pas été faite.

## Verdict, écrit d'abord

Sur deux corpus indépendants, à étiquette de spécificité, dans le régime où les deux chaînes
portent des **familles** de gènes V différentes, **une correction de densité du voisinage bat
TCRdist** de 7 à 28 % selon la profondeur, sans aucun paramètre ajusté. Le mécanisme est mesuré :
l'espace de TCRdist est peuplé de **hubs**, et la correction les supprime.

**Aucune des deux idées structurales ne survit.** Ni la pondération des positions IMGT par leur
fréquence de contact du peptide dans 546 complexes résolus, ni l'alphabet 3Di prédit par ProstT5.

## Le banc

| | |
|---|---|
| corpus 1 | dextramères 10x filtrés ITRAP, **5 722** clonotypes, 43 pMHC, 4 donneurs. Étiquette **physique** (liaison d'un dextramère). sha256 `0630cb9e…f8b63` vérifié. |
| corpus 2 | VDJdb 2026-06-03, **10 214** clonotypes, 46 épitopes, 23 allèles. Étiquette de provenance **différente** (appariement de séquence publié). |
| représentation | domaine variable complet des deux chaînes, placé dans le **cadre IMGT à 128 positions** à partir des germlines ANARCI. Alignement position par position sans alignement de séquence. |
| validation du cadre | la réimplémentation de TCRdist dans ce cadre **reproduit tcrdist3** : Spearman 0,932 sur 400 000 paires, P@1 0,7387 contre 0,7380, P@10 0,7087 contre 0,7080. |
| régime | familles germinales différentes sur les deux chaînes, à donneur (ou allèle) constant. |
| mesure | **gain macro** : précision au sommet divisée par le taux de base, moyennée par bloc (épitope × donneur, ≥ 40 requêtes). Bootstrap **apparié** sur les requêtes dans chaque bloc, 4 000 tirages. |

**Pourquoi le gain macro et non la précision moyenne.** La précision par requête est dégénérée
ici : le bloc KLGGALQAK chez s4 apporte 1 050 requêtes dont le taux de base vaut déjà 0,9342, si
bien qu'il ne peut rien montrer et écrase la moyenne. Ce choix a été fait **après** avoir vu le
tableau par épitope, et il est déclaré comme tel. Il renverse plusieurs conclusions : la mise à
l'échelle locale valait −0,0015 en micro et vaut +0,2457 en macro.

## Ce qui bat TCRdist

Mise à l'échelle locale de Zelnik-Manor et Perona : `d'(i,j) = d(i,j) / sqrt(s_i s_j)`, où `s_i`
est la distance au k-ième voisin. Un seul réglage, k, **non choisi** : la valeur par défaut 20 a
été prise d'emblée et le balayage montre que tout k de 5 à 160 donne le même résultat.

| profondeur | ITRAP (10 blocs) | VDJdb (48 blocs) |
|---|---|---|
| P@1 | 1,9678 → **2,5296** (+28,5 %) | 1,5511 → **1,6623** (+7,2 %) |
| P@5 | 1,5182 → **1,9133** (+26,0 %) | 1,5086 → **1,6507** (+9,4 %) |
| P@10 | 1,3720 → **1,6178** (+17,9 %) | 1,4305 → **1,5516** (+8,5 %) |
| P@25 | 1,2758 → **1,5305** (+20,0 %) | 1,3123 → **1,4377** (+9,6 %) |
| P@50 | 1,1865 → **1,4490** (+22,1 %) | 1,2379 → **1,3914** (+12,4 %) |

Test apparié sur P@10 : ITRAP **+0,2457 [+0,1417 ; +0,3638]**, VDJdb
**+0,1211 [+0,0734 ; +0,1965]**. Sur ITRAP, le delta reste positif quel que soit le bloc retiré.

### Le mécanisme est mesuré, pas supposé

Nombre d'occurrences N₁₀, c'est-à-dire combien de fois un TCR est tiré dans les dix plus proches
voisins des autres :

| corpus | | asymétrie | N max | jamais tirés |
|---|---|---|---|---|
| ITRAP | TCRdist | **+1,2573** | 66 | 178 / 5 722 |
| ITRAP | échelle locale | **+0,2472** | 28 | 13 / 5 722 |
| VDJdb | TCRdist | **+1,3250** | 70 | 343 / 10 214 |
| VDJdb | échelle locale | **+0,3090** | 33 | 22 / 10 214 |

Une poignée de récepteurs est donc tirée comme voisin de tout le monde, et des centaines d'autres
ne sont jamais atteignables. La correction supprime les deux.

**Rapport avec le stage 60.** Ce stage avait testé la hubness sur un autre corpus, conclu que
l'hypothèse ne tenait pas, et surtout que la correction pré-enregistrée, la *mutual proximity*,
était **INÉVALUABLE** : 301 paires valaient exactement 1,000000 et le sommet à 100 tirait au
hasard parmi les ex æquo. La mise à l'échelle locale est la version évaluable de la même idée,
et elle fonctionne. Le stage 60 n'est pas contredit sur son corpus ; sa question l'est.

### Clusterisation, et l'effet dépend de l'équilibre des classes

Lien moyen, dans chaque donneur ou allèle, K = 4 × nombre d'étiquettes.

| corpus | | ARI | AMI |
|---|---|---|---|
| VDJdb | TCRdist | 0,0756 | 0,1612 |
| VDJdb | échelle locale | **0,1442** | **0,2418** |
| ITRAP | TCRdist | **0,1810** | **0,2008** |
| ITRAP | échelle locale | 0,0372 | 0,1595 |

**Les deux corpus disent l'inverse et il faut le dire ainsi.** L'explication tient à la structure
des blocs : chez ITRAP, un donneur porte 95 % d'un seul épitope, si bien que l'ARI récompense la
récupération d'une grappe géante, que la correction fragmente. Chez VDJdb, plafonné à 350
clonotypes par épitope, les classes sont équilibrées et la correction gagne largement. Tant qu'un
troisième corpus n'a pas tranché, **le gain en clusterisation n'est pas établi ; le gain en
récupération l'est.**

## Troisième corpus, et placement sur un classement publié

### McPAS-TCR, troisième réplication indépendante

Base curée séparément de VDJdb, présente sur la machine
(non versionnée ici, voir `data/PROVENANCE.md` ; chemin donné par `MCPAS_CSV`). Le recouvrement
au niveau du récepteur avec notre échantillon VDJdb est de **22,8 %** ; ces clonotypes sont
**retirés**, ce qui laisse 543 récepteurs strictement disjoints.

Deux pièges de format ont dû être réparés, et les ignorer coûtait 670 clonotypes sur 891 : McPAS
mélange trois conventions de nommage dans la même colonne (`TRAV2-01` pour un allèle, `TRBV6-05`
pour le sous-gène `TRBV6-5`, `TRAV29` pour `TRAV29/DV5`), et écrit le même allèle CMH de deux
façons (`HLA-A2:01` et `HLA-A*02:01`), ce qui scindait les blocs.

| | valeur |
|---|---|
| clonotypes, blocs | 543, **7** blocs (épitope × CMH), taux de base 0,036 à 0,40 |
| TCRdist | **1,0253** — au niveau du hasard sur ce corpus |
| échelle locale | **1,5211**, delta **+0,4957 [+0,3634 ; +0,6693]** |
| nul à étiquettes permutées | −0,0027 ± 0,0477, observé à **z = +10,4** |
| asymétrie N₁₀ | +1,4955 → **+0,1347** ; jamais tirés 13 → 2 |

La règle qui écarte tout bloc de taux de base supérieur à 0,90 est appliquée de bout en bout, un bloc saturé ne pouvant rien montrer. **Dans le tour final aucun bloc ne l'a déclenchée** : le taux de base le plus élevé des sept blocs retenus vaut 0,3963. Une version antérieure de cette note annonçait un bloc écarté à 0,9861 ; ce chiffre venait d'un tour antérieur aux réparations de nommage, et il est retiré.

### Récapitulatif des trois corpus

| corpus | clonotypes | blocs | TCRdist | échelle locale | delta |
|---|---|---|---|---|---|
| dextramères ITRAP | 5 722 | 10 | 1,3720 | 1,6178 | +0,2457 [+0,1417 ; +0,3638] |
| VDJdb | 10 214 | 48 | 1,4305 | 1,5516 | +0,1211 [+0,0734 ; +0,1965] |
| McPAS-TCR | 543 | 7 | 1,0253 | 1,5211 | +0,4957 [+0,3634 ; +0,6693] |

Trois provenances d'étiquette différentes, trois réplications, hubness présente partout
(asymétrie +1,26, +1,33, +1,50).

### IMMREP22 : le classement publié

**Ce banc n'est PAS une quatrième réplication** : il est construit à partir de VDJdb (version du
23 juin 2022), donc il recoupe notre corpus VDJdb. Son intérêt est ailleurs : protocole fixé par
d'autres, métrique fixée par d'autres, et **vingt-et-une méthodes déjà notées dessus**, plus une
ligne hasard.

Notre classifieur est le plus simple concevable — la distance au plus proche positif de
l'entraînement — et la seule variable est la présence de la correction. Celle-ci est appliquée de
façon **inductive** : le sigma d'un point de test est sa distance au vingtième voisin *parmi
l'entraînement*, jamais parmi les autres points de test, sans quoi la comparaison serait faussée
par de la transduction. Écartés faute de gène résoluble par ANARCI : **0,34 %** de
l'entraînement et **0,38 %** du test.

| | micro-AUC moyenne sur 17 épitopes |
|---|---|
| hasard (publié) | 0,4901 |
| plus proche positif, distance brute | **0,8091** |
| **plus proche positif + échelle locale** | **0,8394** |
| tcrdist3 (publié, 3e sur 22) | 0,8403 |
| tcrexab (publié, 1er sur 22) | 0,8473 |

Amélioré sur **14 épitopes sur 17**, Wilcoxon apparié sur les épitopes **p = 0,0026**. Les plus
gros gains sont sur les épitopes les plus difficiles : NLVPMVATV +0,1022, NQKLIANQF +0,0657,
SPRWYFYYL +0,0621, CINGVCWTV +0,0635. Trois régressions, toutes sur des épitopes déjà bien
traités (GLCTLVAML −0,0114, NYNYLYRLF −0,0227, LLWNGPMAV −0,0340).

Autrement dit, **une correction d'une ligne appliquée au classifieur le plus naïf le hisse au
niveau de tcrdist3**, qui est troisième d'un classement de vingt-et-une méthodes dont plusieurs
sont des modèles appris. Réserve : les entrées publiées ont chacune leur propre préparation des
données, la comparaison est indicative et non un affrontement à protocole strictement identique.

## Contrôles de validation (tours 19 et 20)

### La longueur du CDR3 explique environ la moitié de l'effet, et pas plus

C'est le reproche le plus dangereux : un CDR3 court a peu de positions où différer, donc il est
proche de tout le monde, donc il devient hub. Il est **partiellement fondé**.

Corrélation de Spearman entre N₁₀ et la longueur totale des deux CDR3 : **−0,3545** (ITRAP),
**−0,3318** (VDJdb). Les hubs du centile 99 ont une longueur médiane de 26,5 et 26,0 contre 31,0
pour les récepteurs jamais tirés, et 28,0 pour l'ensemble. Les hubs sont aussi portés par des
gènes V fréquents (ρ = +0,22 et +0,29 chez ITRAP).

**Mais le gain survit à un appariement strict de longueur** (paires à |Δl| ≤ 1 sur les deux
chaînes) :

| corpus | régime | TCRdist → échelle locale | delta |
|---|---|---|---|
| ITRAP | hors famille stricte | 1,3720 → 1,6178 | +0,2457 [+0,1412 ; +0,3677] |
| ITRAP | + **longueur appariée** | 1,3458 → 1,4568 | **+0,1110 [+0,0241 ; +0,2142]** |
| VDJdb | hors famille stricte | 1,4305 → 1,5516 | +0,1211 [+0,0734 ; +0,1970] |
| VDJdb | + **longueur appariée** | 1,3666 → 1,4250 | **+0,0584 [+0,0079 ; +0,1129]** |

L'effet est donc à peu près **divisé par deux**, et ce qui reste exclut zéro sur les deux corpus.

**Et une normalisation naïve par la longueur ne suffit pas.** Diviser la distance par la racine du
produit des longueurs capture une partie du gain mais **laisse la structure de hub intacte** :

| | gain ITRAP | asymétrie N₁₀ | jamais tirés | gain VDJdb | asymétrie | jamais tirés |
|---|---|---|---|---|---|---|
| TCRdist | 1,3720 | +1,2573 | 178 | 1,4305 | +1,3250 | 343 |
| divisé par la longueur | 1,4534 | **+1,1688** | 132 | 1,4890 | **+1,2477** | 220 |
| échelle locale | **1,6178** | **+0,2472** | **13** | **1,5516** | **+0,3090** | **22** |

### Ce n'est pas un défaut de TCRdist mais de l'espace des récepteurs appariés

Huit distances de familles différentes, mêmes blocs, même test apparié. L'astérisque marque un IC
excluant zéro.

| distance | delta ITRAP | asymétrie ITRAP | delta VDJdb | asymétrie VDJdb |
|---|---|---|---|---|
| cadre IMGT / BLOSUM62 (= TCRdist) | +0,2457 * | +1,26 → +0,25 | +0,1211 * | +1,32 → +0,31 |
| **tcrdist3, implémentation officielle** | **+0,2944 \*** | +1,19 → +0,25 | non calculé | |
| cadre IMGT / BLOSUM45 | +0,2196 * | +1,26 → +0,26 | +0,0984 * | +1,34 → +0,35 |
| cadre IMGT / PAM70 | +0,2202 * | +1,30 → +0,31 | +0,1174 * | +1,36 → +0,36 |
| cadre IMGT / **identité** | +0,3185 * | +1,21 → +0,25 | +0,1362 * | +1,22 → +0,30 |
| poids de contact | +0,3008 * | +1,12 → +0,18 | +0,1107 * | +1,20 → +0,27 |
| CDR3 seuls, Levenshtein | +0,1300, IC contient zéro | +1,16 → +0,29 | +0,0280, IC contient zéro | +1,47 → +0,32 |
| CDR3 seuls, cosinus de 3-mers | +0,1379 * | +1,41 → +0,38 | **−0,0543 \*** | +1,62 → +0,48 |

Trois lectures, dans l'ordre d'importance :

1. **Changer la matrice de substitution ne corrige pas la hubness.** BLOSUM45, PAM70 et même la
   matrice identité donnent la même asymétrie et le même gain. C'est la réponse directe à
   l'objection tcrBLOSUM (Postovskaya 2024) : une meilleure matrice ne rend pas la correction
   inutile.
2. **`tcrdist3` officiel en souffre autant que notre réimplémentation**, ce qui écarte l'hypothèse
   d'un artefact de notre cadre.
3. **La portée s'arrête aux distances sur le domaine apparié.** Sur les distances CDR3 seules, la
   hubness existe mais la correction ne réplique pas : les deux corpus se contredisent
   (ITRAP +0,1379, VDJdb −0,0543). Le résultat ne doit donc pas être énoncé pour « les distances
   TCR » en général.

### Le gain n'est pas un artefact de la mesure

La mesure divise une précision par un taux de base, et la correction change le classement des
voisins : rien ne garantissait a priori que la combinaison des deux ne fabrique pas un gain sans
signal. Les étiquettes pMHC sont donc permutées **à l'intérieur de chaque donneur**, vingt fois,
la structure des blocs étant conservée.

| corpus | observé | nul, TCRdist | nul, échelle locale | delta nul | écart |
|---|---|---|---|---|---|
| ITRAP | +0,2457 | 0,9975 ± 0,0469 | 1,0116 ± 0,0632 | +0,0141 ± 0,0447 | **z = +5,2** |
| VDJdb | +0,1211 | 1,0065 ± 0,0162 | 1,0039 ± 0,0158 | −0,0026 ± 0,0114 | **z = +10,9** |

Les deux méthodes rendent bien un gain de 1,00 quand il n'y a rien à trouver, et le delta nul est
centré sur zéro. La statistique est donc non biaisée par la correction.

### L'effet n'est pas porté par une poignée d'épitopes

Les 46 épitopes de VDJdb scindés en deux moitiés disjointes :

| moitié | clonotypes | épitopes | blocs | TCRdist → échelle locale | delta |
|---|---|---|---|---|---|
| 0 | 4 713 | 23 | 23 | 1,2592 → 1,3975 | +0,1383 |
| 1 | 5 501 | 23 | 24 | 1,3548 → 1,4644 | +0,1095 |

À comparer au +0,1211 mesuré sur l'ensemble.

## Ce qui ne marche pas, et la liste est longue

| tentative | résultat |
|---|---|
| réoptimiser les 8 poids de boucle de TCRdist | −1,1 % en test, validation croisée par donneur |
| apprendre 86 poids par position IMGT | −6,2 % et −13,6 % ; le modèle apprend la **longueur** du CDR3, en chargeant les insertions 111.3 à 112.5 |
| pondérer par la fréquence de contact du peptide (546 complexes TCR3d) | ITRAP +0,1171 IC contenant zéro ; **VDJdb −0,0301**, ne réplique pas |
| **3Di prédit par ProstT5**, poids TCRdist | **1,2197** contre 1,3720 ; clusterisation ARI 0,0532 contre 0,1810 |
| 3Di ajouté aux acides aminés | +0,0276, IC contenant zéro |
| 3Di ajouté au champion | **dégrade** : 1,7899 → 1,6313 |
| CDR3 par alignement plutôt que cadre rigide | +0,0054 en micro ; ne tient pas en combinaison |
| fusion de rangs alpha / bêta | −0,0063 [−0,0100 ; −0,0025] |
| chaîne alpha seule (suggérée par l'ablation) | ne réplique pas d'un pli à l'autre |
| spectral, kNN mutuel, voisins partagés, rang symétrisé | tous en dessous du lien moyen |

Le test du 3Di est le plus propre que le projet ait fait : mêmes positions IMGT, mêmes poids,
même pénalité de trou, même matrice de substitution en forme (Foldseek `mat3di` mise à la même
échelle que BLOSUM62 par le déficit médian pondéré par les fréquences de fond). **Seul l'alphabet
change**, et il perd. 11 444 domaines repliés sur A100, zéro troncature.

## Réserves

- Deux corpus, mais **un seul régime**. Sur toutes les paires d'un même donneur, sans contrainte
  germinale, la correction **perd** (ITRAP P@1 5,373 → 4,642). Elle sert là où la germline est
  neutralisée, et seulement là.
- Le choix de la mesure macro est post-hoc, quoique justifié par la dégénérescence démontrée de
  la mesure micro.
- Chez ITRAP, épitope et donneur sont largement confondus, ce qui limite ce corpus à des
  comparaisons intra-donneur.
- Aucune comparaison à GLIPH2, TCRMatch, clusTCR, GIANA ou SCEPTR. La référence battue est
  TCRdist, et rien d'autre.
## Antériorité, faite après coup (mémo section 8)

**Aucun texte intégral n'a été lu** : titres et résumés seulement, donc rien n'est revendiquable
en l'état. Ce qu'elle donne, dans l'ordre d'utilité :

**Mise à jour après lecture en texte intégral (mémo section 8 bis).** Quatre textes ouverts, et
le premier corrige une de mes affirmations.

0. **GLIPH pondère déjà par des probabilités de contact issues de structures**, depuis 2017 :
   « The positional contact probabilities were used as a weighting scheme… », sur 52 complexes
   TCR–pMHC, aux positions IMGT 107 à 116 (Glanville et coll., *Nature* 547:94-98,
   [10.1038/nature22976](https://doi.org/10.1038/nature22976), PMC5794212). **Notre ingrédient (a)
   n'est donc pas neuf en principe.** Notre profil sur 546 complexes retombe indépendamment sur la
   même fenêtre, ce qui confirme leur choix plutôt que de l'innover. Et notre mesure dit que cette
   pondération n'aide pas hors famille germinale — un négatif partiel sur une conception publiée,
   qui converge avec Henderson et Tiffeau-Mayer.
1. **La correction de hubness sur une distance TCR ne trouve aucune antériorité en immunologie.**
   C'est notre revendication la plus propre. À positionner contre Valkiers, Mayer-Blackwell,
   Meysman et Bradley 2026 ([10.64898/2026.04.10.717405](https://doi.org/10.64898/2026.04.10.717405)),
   **Vérifié en texte intégral : ce préprint ne recoupe pas notre correction.** Les mots *hub*,
   *hubness*, *concentration* et *degree* n'y figurent pas, et son modèle nul corrige la
   significativité d'un enrichissement de voisinage, non la distance d'une paire. Ils corrigent
   le test, nous corrigeons le score. Idem pour TCRseek
   ([10.64898/2026.03.20.713313](https://doi.org/10.64898/2026.03.20.713313)), lu et sans
   traitement du hub.
2. **Notre négatif sur les poids de contact converge avec un travail publié.** Henderson,
   Tiffeau-Mayer et coll. ([arXiv:2412.13722](https://arxiv.org/abs/2412.13722)) quantifient
   « l'importance substantielle de positions qui ne sont PAS en contact direct avec le peptide ».
   Notre mesure et la leur disent la même chose : les positions de contact ne sont pas les
   positions informatives.
3. **La repondération des boucles CDR a une antériorité frontale**, SwarmTCR (Ehrlich et coll.
   2021, [10.1186/s12859-021-04335-w](https://doi.org/10.1186/s12859-021-04335-w)). Notre échec
   en validation croisée n'est donc rien de plus qu'une non-réplication.
4. **Le corpus ITRAP n'a jamais servi de banc de métriques** : aucun P@k publié dessus. Notre banc
   est sans point de comparaison externe, ce qui est autant une faiblesse qu'une opportunité.
5. À vérifier impérativement en texte intégral avant toute revendication : les méthodes de GLIPH
   2017 (pondération de k-mers en positions de fort contact ?), les chiffres de SCEPTR, et
   l'antériorité brevet (famille US 10816554 / 11125755 / 11125756 / 11846639).

## Relecture adverse interne (tours 24 et 25, 25 août 2026)

Faite sur le manuscrit, après coup, sans second lecteur externe. Trois questions, trois réponses,
dont une défavorable.

**1. Le sigma de la requête ne sert à rien au rang.** Pour une requête i fixée, s_i est constant
sur toute la ligne : l'ordre induit par `d(i,j)/sqrt(s_i s_j)` est celui de `d(i,j)/sqrt(s_j)`. En
récupération, la mise à l'échelle locale n'est donc pas une correction symétrique, c'est une
**pénalité sur le candidat**. Vérifié plutôt qu'affirmé : le candidat seul rend 1,6178 et 1,5516,
soit l'échelle locale complète au chiffre près, intervalles compris. Le facteur de requête compte
en revanche là où des scores sont comparés d'une requête à l'autre, donc dans l'AUC du tour 23.

**2. Ce n'est pas propre à cet estimateur, et la proximité mutuelle est évaluable.** Deux autres
réductions de hubness rendent le même gain, ce qui déplace l'effet de l'estimateur vers l'espace.

| correction | dextramères | VDJdb |
|---|---|---|
| échelle locale k=20 | +0,2457 [+0,1417 ; +0,3638] | +0,1211 [+0,0734 ; +0,1965] |
| candidat seul `d/sqrt(s_j)` | +0,2457 [+0,1417 ; +0,3638] | +0,1211 [+0,0734 ; +0,1965] |
| NICDM k=20 | +0,2486 [+0,1378 ; +0,3798] | +0,0681 [+0,0189 ; +0,1434] |
| proximité mutuelle | +0,2144 [+0,1282 ; +0,3100] | +0,1183 [+0,0820 ; +0,1766] |

Cela lève une dette du stage 60, qui avait classé la proximité mutuelle **inévaluable** parce que
son estimateur saturait sur un autre corpus. Ici elle s'évalue et elle gagne.

**3. Le point défavorable : le gain macro ne sépare pas les deux mécanismes.** Témoin sans aucune
justification de hubness, l'échelle globale (division par la distance moyenne à TOUT le corpus, un
seul nombre par récepteur, aucun voisin consulté) bat TCRdist sur les deux grands corpus avec un
intervalle excluant zéro, **+0,1842** sur les dextramères et **+0,0687** sur VDJdb. Et l'échelle
locale ne la bat **pas** sur cette mesure : l'intervalle apparié par bloc contient zéro sur les
**trois** corpus (+0,0616 ; +0,0524 ; +0,3477). Ce qui les sépare est la structure de hub, et là
l'écart n'est pas marginal : l'échelle locale porte l'asymétrie de N₁₀ de +1,33 à +0,31 sur VDJdb,
l'échelle globale la laisse à +1,18.

Conséquence à écrire dans le papier : **la mesure macro ne peut pas porter l'argument seule**, non
parce qu'elle récompenserait un espace effondré, mais parce qu'elle est indifférente au mécanisme.
Ce qui le porte, c'est la conjonction d'un gain qui réplique, d'une baisse et non d'une hausse de la
structure de hub, et de l'AUC inductive du tour 23.

**Antériorité, et elle est frontale.** Que deux échelles, l'une locale et l'autre globale, se
valent en recherche est **déjà publié** : Schnitzer et coll. ont intitulé leur article *Local and
Global Scaling Reduce Hubs in Space* (JMLR 13:2871-2902, 2012), et Feldbauer et Flexer
([10.1007/s10115-018-1205-y](https://doi.org/10.1007/s10115-018-1205-y)) les classent « within the
critical distance, that is, no significant difference ». La même revue documente le profil que nous
observons ici pour l'échelle globale, gain conservé sans réduction de hubness, à propos du centrage
localisé : « LCENT even shows increased hubness on average ». Notre apport dans cette section est la
mesure dans le domaine du récepteur, pas le phénomène.

**Ce paragraphe corrige une version antérieure**, qui donnait à ce témoin un delta de **+2,2028**
et le lisait comme un effondrement du corpus sur une douzaine de points. Ce chiffre venait d'un
calcul fautif, corrigé depuis : voir `ERRATA.md` et le tour 36. La conclusion est inchangée et
repose désormais sur une mesure et non sur un artefact.

**Tour 25, SCEPTR.** Le manuscrit ne comparait qu'à TCRdist. SCEPTR (Nagano et coll., *Cell Systems*
2025, [10.1016/j.cels.2024.12.006](https://doi.org/10.1016/j.cels.2024.12.006)) est **lui aussi
dominé par les hubs** (asymétrie +1,0273 et +1,2517), donc la hubness n'est pas un défaut des
distances construites à la main. La correction, inchangée à k=20, gagne +0,1802 [+0,0769 ; +0,3036]
sur les dextramères et est **nulle** sur VDJdb (−0,0128 [−0,0434 ; +0,0177]). Réplique sur un corpus
sur deux, et c'est écrit comme tel. Deux réserves : dans ce régime hors famille stricte SCEPTR passe
SOUS TCRdist (1,3031 contre 1,3720 ; 1,3617 contre 1,4305), ce qui n'est pas le régime sur lequel il
a été étalonné ; et 1,12 % puis 1,47 % des jonctions ne sont pas dans la forme standardisée qu'il
attend, gardées pour que les corpus restent identiques d'une méthode à l'autre.

**Deux antériorités manquantes, ajoutées au manuscrit.**
- **Amblard et coll., *Bioinformatics* 2022**
  ([10.1093/bioinformatics/btab795](https://doi.org/10.1093/bioinformatics/btab795)) : la réduction
  de hubness améliore la clusterisation et l'inférence de trajectoire en transcriptomique
  unicellulaire. Même phénomène, même famille de correctifs, en biologie, dans le journal visé.
- **Le rayon ajusté au fond de `tcrdist3`**, notre propre référence [2], dont la justification est
  que « la densité des voisinages autour des TCR est hétérogène ». C'est le problème du hub, traité
  par centroïde contre un répertoire de fond. Même esprit pour la famille TCRNET. La différence à
  écrire : ici on corrige la distance elle-même, symétriquement, sans répertoire de fond, et on
  l'évalue au rang.

**Une affirmation corrigée.** L'introduction disait qu'une recherche PubMed à l'intersection de la
hubness et de l'immunologie ne rendait aucun article. Elle en rend deux, tous deux sur le degré de
nœud dans des réseaux biologiques, sans rapport avec la hubness du plus proche voisin. Le fond tient,
la phrase était fausse.

## Triage éditorial (tours 26 et 27, 25 août 2026)

Passage d'un agent jouant l'éditeur de revue, sur le manuscrit et les logs. Quatre corrections,
dont deux qui coûtent du terrain.

**1. La borne du régime non contraint était MAL ATTRIBUÉE.** Le manuscrit écrivait « hors contrainte
germinale, la correction perd, P@1 5,373 → 4,642 ». Le 4,642 du tour 12 est celui de la combinaison
à trois ingrédients ; la même ligne montre que retirer l'échelle locale de cette combinaison la fait
tomber à 4,463, donc elle y aidait. Mesurée seule (tour 26), la correction hors contrôle germinal est
**plate** : 5,3732 → 5,3223 à P@1, 4,3655 → 4,3744 à P@10. La revendication devient plus étroite et
plus juste : elle achète quelque chose là où la germline est contrôlée, et rien là où elle ne l'est
pas.

**2. Le gain IMMREP22 se décompose, et ce n'est pas flatteur.** Dans une AUC les scores se comparent
ENTRE points de test, donc le facteur de requête ne s'annule pas comme au rang.

| score | AUC moyenne | delta | améliore |
|---|---|---|---|
| brut | 0,8091 | — | — |
| candidat seul `d/√(s_tr)` | 0,8171 | +0,0080 | 12/17 |
| requête seule `d/√(s_te)` | 0,8334 | +0,0243 | 14/17 |
| les deux | 0,8394 | +0,0303 | 14/17 |

**La plus grosse moitié du gain de banc est une normalisation de score par point de test**, pas la
pénalité côté candidat qui porte le résultat de récupération. Les deux preuves du papier agissent par
deux moitiés différentes de la même formule. C'est écrit dans la section 3.3.

**3. Le bootstrap ne rééchantillonnait que les requêtes** alors que la quantité rapportée est une
moyenne SUR LES BLOCS. Bootstrap hiérarchique (tour 27) :

| corpus | blocs | delta | requêtes seules | **blocs rééchantillonnés** |
|---|---|---|---|---|
| dextramères | 10 | +0,2457 | [+0,1417 ; +0,3638] | **[−0,1274 ; +0,6974]** |
| VDJdb | 48 | +0,1211 | [+0,0734 ; +0,1965] | [+0,0054 ; +0,2595] |
| McPAS (seuil 30) | 7 | +0,4957 | [+0,3634 ; +0,6693] | [+0,1068 ; +0,9634] |
| McPAS (seuil 40) | 5 | +0,3892 | [+0,2350 ; +0,6107] | **[−0,0714 ; +1,0076]** |

Sur le corpus phare, à dix blocs, **l'intervalle contient zéro**. La direction tient sur les trois
corpus et les nuls permutés ne bougent pas, mais la confiance sur un corpus pris isolément est plus
faible qu'annoncé. Les deux intervalles sont désormais publiés côte à côte.

**4. Trois défauts mineurs.** Les égalités au rang (10,17 % contre 0,94 %) n'avaient aucun log : elles
sont recalculées et reproduisent exactement. Le seuil de bloc valait 30 sur McPAS sans être déclaré :
déclaré, avec la lecture à 40. La fourchette « jamais tirés » était 1,3–3,4 % au lieu de 2,4–3,4 %
(13/543 = 2,39 %). Le titre ne revendique plus de battre TCRdist.

## Réorganisation en note de méthode (tours 31-32, 26 août 2026)

**Tour 31, la question décisive : ce n'est PAS du Pgen.** La relecture adverse soupçonnait que sigma
soit un proxy de la probabilité de génération, ce qui aurait fait de ce travail ALICE et TCRNET par
un autre chemin. Testé de front, mêmes blocs, mêmes requêtes :

| échelle | VDJdb | IMMREP22 |
|---|---|---|
| sigma (voisinage) | +0,1211 | +0,0303 (14/17, p = 0,0026) |
| longueur du CDR3 seule | +0,0585 | +0,0175 (12/17, p = 0,0067) |
| sigma résiduel (Pgen et longueur retirés) | +0,0653 (contient zéro) | +0,0120 (p = 0,071) |
| **Pgen seul** | **−0,1959** | **−0,0002 (9/17, p = 1)** |

Normaliser par Pgen ne rate pas l'effet, il **dégrade** le rappel. Et log sigma n'est expliqué par
Pgen et longueur qu'à R² = 0,140 et 0,030 : les corrélations de rang qui inquiétaient ne portent
presque aucune variance. Sur VDJdb sigma se scinde en deux moitiés, longueur (+0,0585) et voisinage
résiduel (+0,0653), aucune significative seule, la somme oui.

**Tour 32, la règle des blocs enfin appliquée.** Le manuscrit annonçait qu'un bloc de taux de base
supérieur à 0,90 était écarté « partout » ; le seuil n'existait que dans le script McPAS. Appliquée
sur les trois corpus, et bornée aussi par le bas puisqu'un bloc à taux de base NUL ne survivait que
par le garde-fou `max(base, 1e-9)` :

- dextramères : 1 bloc écarté (KLGGALQAK s4, 0,9342) → +0,2734 [−0,1469 ; +0,7750], contient zéro ;
- VDJdb : **6 blocs à 1,0000** et **1 bloc à 0,0000** écartés → 1,5284 → 1,6702, **+0,1418
  [+0,0079 ; +0,3016]**, 26 blocs améliorés sur 41 ;
- McPAS : aucun bloc écarté, inchangé.

**Ce qui a été réorganisé.** Le manuscrit long est remplacé par une **note de méthode** courte
(`manuscript/NOTE_METHODE_HUBNESS_2026-08-26.md`, deux figures au lieu de sept). VDJdb et le banc
public deviennent le résultat ; le corpus dextramère passe en illustration, avec sa concentration
déclarée (deux blocs à 0,0405 et 0,0091 portant 113 % du delta). Toute revendication de classement
absolu est retirée. La longueur du CDR3 et le Pgen deviennent des **échelles concurrentes en section
de résultats**, plus des réserves enfouies. Les trois antériorités manquées sont citées et
confrontées en introduction, dont la **NN-distance de Dash 2017**, qui est notre propre référence.
Le régime hors-famille est requalifié en diagnostic. Et notre propre témoin mal clé du tour 30 est
divulgué dans la note aux co-auteurs.

## Tour 36, le témoin adverse était cassé, et son remplaçant dit mieux la même chose (26 août 2026)

Tour **exploratoire, sans pré-enregistrement**, déclenché par une sonde qui cherchait autre chose.

**Ce qui l'a déclenché.** La distance étant additive sur les emplacements, l'espérance de d(x,Y)
pour Y quelconque a une forme close à partir des seules marginales par position. Cette forme close
rend un gain de 1,5562 sur les dextramères, là où le témoin dit dégénéré du tour 24, qui mesure
presque la même chose, rendait 0,8211. Deux quantités qui devraient coïncider ne se comportaient pas
pareil : il n'y avait que deux issues possibles.

**Le défaut.** `echelle_globale` mettait la diagonale à `np.inf` avant de moyenner la ligne. La
moyenne d'une ligne contenant un infini vaut l'infini, donc l'échelle valait l'infini pour tous les
récepteurs et la matrice rendue était **identiquement nulle** : zéro valeur non nulle sur
104 325 796 sur VDJdb. Ce qui était classé n'était pas une distance remise à l'échelle mais l'ordre
des lignes du fichier, que `np.argsort` rend sur des ex æquo. Or **99,6 % des lignes consécutives de
`corpus_vdjdb.csv` partagent le pMHC**. Le +2,2028 mesurait le tri d'un fichier.

**Les résultats publiés ne sont pas touchés, et c'est vérifié.** Remélanger les lignes du corpus ne
change aucune distance ni aucune étiquette et ne déplace que le départage des ex æquo. Sur cinq
tirages, le gain brut et le gain de l'échelle locale bougent de moins de 0,0020. Les ex æquo
partiels se diluent ; seule la dégénérescence totale les fait parler.

**Le témoin corrigé, sur les trois corpus.**

| | gain | asymétrie N₁₀ | jamais tirés |
|---|---|---|---|
| dextramères, TCRdist | 1,3720 | +1,2573 | 178 |
| dextramères, échelle locale k=20 | 1,6178 | **+0,2472** | 13 |
| dextramères, échelle **globale** corrigée | 1,5562 | +1,0701 | 76 |
| VDJdb, TCRdist | 1,4305 | +1,3250 | 343 |
| VDJdb, échelle locale k=20 | 1,5516 | **+0,3090** | 22 |
| VDJdb, échelle **globale** corrigée | 1,4992 | +1,1833 | 150 |
| McPAS, TCRdist | 0,9783 | +1,4955 | 13 |
| McPAS, échelle locale k=20 | 1,3675 | **+0,1347** | 2 |
| McPAS, échelle **globale** corrigée | 1,0198 | +0,9570 | 3 |

Bootstrap apparié par bloc, échelle globale corrigée contre TCRdist : **+0,1842 [+0,0439 ; +0,3895]**
sur les dextramères et **+0,0687 [+0,0078 ; +0,1424]** sur VDJdb, tous deux excluant zéro ;
+0,0415 [−0,0656 ; +0,1442] sur McPAS. Et **locale moins globale : +0,0616 [−0,2071 ; +0,3881],
+0,0524 [−0,0377 ; +0,1525], +0,3477 [−0,0443 ; +0,9340]. L'intervalle contient zéro sur les trois
corpus.**

**Et le banc INDUCTIF, lui, les sépare.** Sur IMMREP22, dix-sept épitopes, protocole et découpages
fixés par des tiers : TCRdist 0,8091, échelle locale **0,8394**, échelle globale corrigée
**0,8215**. Wilcoxon apparié locale contre globale **p = 0,0129**, la locale l'emporte sur 13
épitopes sur 17. Les deux échelles sont donc indiscernables sur le gain macro et séparables sur
l'AUC inductive, ce qui est exactement la répartition des rôles que la note revendique entre ses
deux mesures. Le témoin fautif, lui, score **0,5000** sur les dix-sept : une matrice nulle n'a aucun
classement à évaluer.

**Lecture.** La conclusion du tour 24, « le gain macro ne peut pas porter l'argument seul », est
**juste**, et sa preuve était vide. Elle en a maintenant une meilleure : non pas qu'une échelle
absurde obtient un score absurde, mais qu'une échelle **parfaitement raisonnable et sans aucune
justification de hubness** égale l'échelle locale sur cette mesure tout en laissant les hubs en
place. Le gain macro est indifférent au mécanisme.

**Antériorité, faite après le calcul, ce qui est le raté à ne pas répéter.** Que local et global se
valent en recherche est déjà publié : Schnitzer et coll. ont intitulé leur article *Local and Global
Scaling Reduce Hubs in Space* (JMLR 13:2871-2902, 2012) et Feldbauer et Flexer 2019 les classent
sans différence significative. Le découplage que nous observons, gain conservé et hubness non
réduite, est lui aussi documenté, pour le centrage localisé. **Rien du phénomène n'est neuf ; seule
sa mesure dans le domaine du récepteur l'est.**

**Ce que la même recherche a trouvé et qui, lui, est un vrai problème ouvert.** L'insensibilité au
jeu de référence des tours 30 et 33 **contredit** la seule ablation sérieuse publiée : QB-Norm
(Bogolin et coll., CVPR 2022, arXiv:2112.12777) rapporte qu'un banc de domaine éloigné dégrade CSLS,
qui est du local scaling, **sous la ligne de base**. Soit le domaine du récepteur diffère, soit l'un
des deux résultats est faux. Un relecteur le trouvera.

**Ce que la sonde d'origine a rendu, et c'est un négatif.** L'échelle locale ne se ramène pas à une
forme close sur les marginales par position. La théorie du quantile gaussien prédisait un maximum de
gain en z = Φ⁻¹(k/(N−1)), soit −2,70 et −2,89 ; le gain balayé en z n'a **aucun maximum** et monte
encore à z = −4. La forme close, à z = 0, **est** l'échelle globale, et elle ne réduit pas les hubs.
Ce qui rend l'échelle locale utile a donc besoin des voisins réels.

## Reproduire

```sh
ITRAP_TCR=<chemin>/tcr.csv .venv/bin/python analysis/decouverte_3di_tcrdist/scripts/corpus_domaine.py
.venv/bin/python analysis/decouverte_3di_tcrdist/scripts/tour1_aa.py          # valide le cadre
.venv/bin/python analysis/decouverte_3di_tcrdist/scripts/tour6_contacts.py    # profil de contacts
.venv/bin/python analysis/decouverte_3di_tcrdist/scripts/tour17_replication_vdjdb.py
.venv/bin/python analysis/decouverte_3di_tcrdist/scripts/tour18_mecanisme.py  # le tableau central
CORPUS_DIR=<repertoire des corpus> python analysis/scripts/tour24_alternatives.py
CORPUS_DIR=<repertoire des corpus> python analysis/scripts/tour25_sceptr.py   # pip install sceptr
```

Le 3Di se produit par `colab_prostt5.ipynb` (A100, 787 s, 11 444 séquences), puis
`tour16_3di.py`.
