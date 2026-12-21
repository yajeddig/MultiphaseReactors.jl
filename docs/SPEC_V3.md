# Spécification V3 : simulateur de réacteur multiphasique réactif

**Auteur** : Younes AJEDDIG
**Version** : 3.0, novembre 2026
**Statut** : remplace la V2. Intègre les arbitrages pris depuis, Thermoddem, et les données publiques numérisées. Version publiée : les passages internes (organisation, planification, publication) sont retirés ; la numérotation des décisions est conservée.

---

## 0. Objet et périmètre

### 0.1 Ce que fait le modèle

Simulation dynamique d'un réacteur parfaitement agité contenant :

| Phase | Contenu | Traitement |
|---|---|---|
| Aqueuse | Solvant + espèces dissoutes (ions libres, complexes) | Spéciation à l'équilibre chimique, coefficients d'activité |
| Solides | Phases pures et solutions solides | Dissolution et précipitation cinétiques, nucléation, temps d'induction |
| Gaz (phase 2) | Constituants (O2, CO2, N2...) | Transfert gaz-liquide ou équilibre |
| Biomasse (option) | Pseudo-espèce | Cinétiques Monod/Pirt comme termes source |

Modes opératoires : batch, semi-batch, continu, et bascule de l'un à l'autre en cours de simulation.

### 0.2 Positionnement

Le modèle est générique : la chimie est décrite dans des fichiers de configuration, le code ne contient aucune espèce ni réaction en dur. La biolixiviation de sulfures est le premier cas d'application. Les jeux de données publics (Hubau 2020, Mäkinen 2020) servent d'exemples. Ils illustrent l'usage du modèle et ne constituent pas une validation complète.

### 0.3 Principes

```
P1  Chimie en configuration (YAML), données thermodynamiques issues d'une base (Thermoddem)
P2  Modèles interchangeables : activité, lois cinétiques, surface réactive, solution solide
P3  Bilans vérifiés : conservation des éléments et de la charge contrôlée à chaque simulation
P4  Chaque module testable seul, avec une référence (analytique ou PHREEQC)
P5  Ce qui est implémenté sans être confronté à des données est signalé comme tel
```

---

## 1. Formulation mathématique

### 1.1 Choix de formulation : composants et espèces secondaires

La thèse suivait une variable par espèce et un avancement par réaction, avec les équilibres relaxés en cinétiques rapides. La V3 adopte la formulation standard de la géochimie, qui réduit la taille du système et supprime la raideur artificielle :

- **Composants** (espèces primaires) `k = 1..Nc` : un jeu minimal d'espèces à partir desquelles toutes les autres s'écrivent. Exemple : H2O, H+, SO4--, Fe++, Fe+++, K+, NH4+, Co++, Ca++, O2(aq).
- **Espèces secondaires** `i = 1..Nx` : complexes et espèces dérivées, chacune reliée aux composants par une réaction de dissociation (espèce → composants), de constante `K_i(T)`. C'est la convention de stockage du code. Exemple : HSO4-, FeSO4+, FeHSO4++, OH-. Les noms d'espèces sont ceux de Thermoddem (`Fe+3`, `SO4-2`).

La molalité d'une espèce secondaire se déduit de celles des composants par la loi d'action de masse. Deux écritures équivalentes existent :

| Écriture | Inconnues algébriques | Statut |
|---|---|---|
| Étendue | `ln m` de tous les solutés (Nc + Nx), une loi d'action de masse par espèce secondaire | Retenue en V1 (décision du 19/11/2026) |
| Réduite | `ln m` des seuls composants, espèces secondaires éliminées | Optimisation possible, non prioritaire |

L'écriture étendue est retenue parce qu'elle accepte tout modèle d'activité sans hypothèse sur sa forme et qu'elle garde un jacobien simple à dériver automatiquement. Son coût (une centaine d'inconnues pour les exemples) est à mesurer en phase 2. Le code isole la construction du résidu de spéciation pour que l'écriture réduite puisse être ajoutée sans toucher au reste.

**Redox** : Fe(II) et Fe(III) sont deux composants distincts. Le couple n'est pas à l'équilibre : son évolution est pilotée par les cinétiques (dissolution, bio-oxydation). C'est le cas général des milieux de lixiviation.

Règle par défaut : **le redox est découplé**. Toute espèce dont la réaction, écrite sur la base choisie, fait intervenir O2 (transfert d'électrons : HS-, H2, S2O3-2, NO3-...) est exclue de la sélection automatique. Un état d'oxydation utile au problème se déclare comme composant à part entière (Fe+2 et Fe+3, thiosulfate). Le soufre élémentaire est traité comme un solide (section 1.5). L'utilisateur peut remettre un couple à l'équilibre par une clé `redox_equilibrium` qui liste les espèces concernées.

### 1.2 Variables d'état

```
b_k     quantité totale du composant k en phase aqueuse (mol)        k = 1..Nc
y_i     ln de la molalité de chaque soluté (ln mol/kg)               i = 1..Nc+Nx (hors H2O)
W       masse d'eau solvant (kg)
n_s     quantité de chaque solide pur ou pôle de solution solide (mol)
X       biomasse (option)
n_g     quantité de chaque constituant gazeux (phase 2)
```

Le passage en logarithme des molalités garantit la positivité sans seuil artificiel (le code d'origine utilisait `max(x, 1e-30)`), et met toutes les inconnues de spéciation à la même échelle.

### 1.3 Spéciation (équations algébriques)

Molalité d'une espèce secondaire `i`, formée par `Σ_k a_ik · (composant k)` :

```
ln m_i = Σ_k a_ik · (y_k + ln γ_k) − ln K_i(T) − ln γ_i
```

Bilan de chaque composant (une équation algébrique par composant) :

```
0 = W · ( m_k + Σ_i a_ik · m_i ) − b_k              k ≠ H2O
0 = W / M_w + W · Σ_i a_i,H2O · m_i − b_H2O         (fixe W)
```

Coefficients d'activité `γ = f(m, T)` fournis par le modèle d'activité choisi (section 2). Activité de l'eau `a_w` fournie par le même modèle.

Il n'y a pas d'équation d'électroneutralité imposée : si l'état initial et les alimentations sont neutres, le bilan des composants conserve la charge. L'électroneutralité devient un **contrôle** (section 1.11), ce qui permet de détecter une erreur de bilan au lieu de la masquer.

### 1.4 Bilans des composants (équations différentielles)

```
db_k/dt = Σ_j ν_kj · r_j            réactions cinétiques (solides, biologie, redox)
        + Σ_g ν_kg · N_g            transfert gaz-liquide (phase 2)
        + Σ_f F_f(t) · c_f,k        alimentations
        − q_out(t) · b_k / V        soutirages
```

`ν_kj` est la stoechiométrie de la réaction cinétique `j` exprimée en composants. Elle est calculée automatiquement à partir de la formule du solide et de la base de composants.

### 1.5 Solides purs

```
dn_s/dt = −r_s^diss + r_s^prec − q_out · n_s / V
```

Indice de saturation, à partir du produit d'activité ionique `IAP_s` :

```
Ω_s = IAP_s / K_s(T)        IAP_s = Π_k a_k^(ν_sk)
```

**Lois de dissolution** (interchangeables, une par solide) :

| Loi | Expression | Usage |
|---|---|---|
| Affinité (TST) | `r = k(T) · A · Π a_i^(p_i) · (1 − Ω^θ)^η` | Générique (calcite, gypse, silicates) |
| Électrochimique | `r = k(T) · A · (a_Fe3+ / a_Fe2+)^n` | Pyrite (Bouffard 2006, n = 0,57 ; loi de la thèse) |
| Potentiel mixte | Holmes & Crundwell 2000 : chemins Fe3+ et O2, inhibition par Fe2+ | Pyrite (loi fournie par Thermoddem) |
| Utilisateur | Fonction Julia `(état, T, t) → r` | Cas particuliers |

avec `k(T) = k_ref · exp(−Ea/R · (1/T − 1/T_ref))` et `A` la surface réactive (section 1.7).

**Stoechiométrie de dissolution de la pyrite** : le rendement en sulfate `β` est un paramètre (Bouffard 2006 mesure β = 0,64 ; la thèse supposait β = 1) :

```
Fe(1−x)Co(x)S2 + (2+12β) Fe+++ + 8β H2O
    → (3−x+12β) Fe++ + x Co++ + 2β SO4-- + 2(1−β) S0 + 16β H+
```

**Soufre élémentaire** : `S0` est un solide produit, le minéral `S(alpha)` de Thermoddem. Il n'est pas un composant aqueux. Conséquences :
- une réaction cinétique peut déclarer des solides coproduits, avec leur coefficient ; le bilan des éléments se ferme sur l'ensemble solution + solides ;
- le redox étant découplé, `S(alpha)` est inerte vis-à-vis de la solution : pas d'indice de saturation, pas de dissolution spontanée ;
- son oxydation ultérieure (`S0 + 1,5 O2 + H2O → SO4-- + 2 H+`) s'ajoute comme une réaction cinétique ordinaire, biologique ou non.

**Loi de précipitation** avec nucléation et temps d'induction :

```
r_s^prec = k_p(T) · ( Ω_s^(1/ν) − 1 )^n · f_ind(t − t_sat)        si Ω_s > 1, sinon 0

f_ind(τ) = ½ · ( 1 + tanh( (τ − t_ind) / τ_n ) )
```

`t_sat` est l'instant où `Ω_s` franchit le seuil de sursaturation critique `Ω_crit` (événement, section 3.3). `ν` est le nombre d'ions de la formule.

Cette loi est empirique : un seuil, un retard constant et une croissance sans terme de surface. Elle reste disponible comme option.

**Seconde loi, prévue (décision 86)** : nucléation et croissance sur la surface. Le nombre de cristaux `N` devient un état du solide :

```
S       = Ω_s^(1/ν)                                       rapport de sursaturation par ion (croissance)
J       = A_n(T) · exp( −B_n(T) / ln²Ω_s )                nucléation, par kg d'eau (nulle à la saturation)
dN/dt   = J · W
dn/dt   = k_g(T) · A_c · ( S − 1 )^g  +  n_0 · J · W      croissance sur la surface présente + masse des germes
A_c     = (36π)^(1/3) · V_m^(2/3) · N^(1/3) · n^(2/3)     cristaux sphériques de même taille (fermeture du paquet)
A_n(T), k_g(T) : Arrhenius, deux énergies d'activation distinctes ; B_n(T) = B_n(T_ref) · (T_ref/T)³
```

Le temps d'induction et l'effet d'un ensemencement (`N` et `n` non nuls au départ) découlent de ces équations, sans seuil de sursaturation ni retard imposé. L'événement d'apparition existant allume la loi quand Ω passe 1 ; il est sans effet numérique (J et ses dérivées y sont nuls). `n_0` est la quantité de matière d'un germe (taille fixée, 1 nm par défaut) : sans ce terme, `n` reste nul quand il part de zéro. Formes lues sur le texte (Reiss et al. 2021, éq. 1, 3, 4 et 8 ; Bergwerff et van Paassen 2021, éq. 2 à 9) ; la nucléation y est écrite en ln² du rapport entier IAP/K, convention reprise ici pour que les valeurs publiées de `B_n` se comparent directement. La fermeture en (N, n) n'est dans aucune des deux sources : à sursaturation constante sans ensemencement, elle surestime la quantité précipitée d'un facteur 27/16 par rapport au calcul exact (même forme en t⁴), écart absorbé par les paramètres calés (décision 89).

**Solides "à l'équilibre"** (gypse par exemple) : traités en V1 par une cinétique rapide, avec une constante choisie pour que l'écart à l'équilibre reste faible. C'est l'approche de relaxation de la thèse, limitée ici aux seuls solides concernés. Le traitement exact par condition de complémentarité (`n_s ≥ 0`, `Ω_s ≤ 1`, `n_s·(1−Ω_s) = 0`) est prévu comme extension.

### 1.6 Solutions solides

Une solution solide est une phase à plusieurs pôles `e` (exemple : jarosite K / Na / NH4 / H3O, constantes `K_e` dans Thermoddem).

```
x_e = n_e / Σ n_e                     fraction du pôle dans le solide
a_e = x_e · λ_e(x, T)                 activité du pôle dans le solide
Ω_e = IAP_e / ( K_e(T) · a_e )        saturation vis-à-vis du pôle e
```

| Modèle de mélange | λ_e | Statut |
|---|---|---|
| Idéal | 1 | V1 |
| Margules régulier | `RT ln λ_e = Σ W_ef x_f² + termes croisés` | V2, paramètres W peu documentés |

**Composition d'une phase absente ou naissante** : pour éviter une fraction molaire indéfinie à `n_tot = 0`, la composition utilisée dans les lois est lissée par une quantité de germe `n*` :

```
x_e = ( n_e + n* · x_e^germe ) / ( n_tot + n* )
```

Elle vaut la composition du germe tant que la phase est négligeable et tend vers la composition réelle dès que `n_tot ≫ n*`. `n*` suit la règle des seuils (100 · abstol).

**Apparition de la phase** : tant que le solide est absent, sa composition n'est pas définie. Le critère utilise la saturation totale (solution solide idéale) :

```
Ω_tot = Σ_e IAP_e / K_e        précipitation possible si Ω_tot > Ω_crit
x_e (germe) = ( IAP_e / K_e ) / Ω_tot
```

**Croissance et dissolution** : chaque pôle suit sa propre vitesse, pondérée par sa fraction dans le solide : `r_e = x_e · k_p · (Ω_e^(1/ν) − 1)^n · f_ind`, de signe quelconque une fois la phase présente, avec `x_e` lissée par le germe. Le facteur `x_e` garantit qu'un pôle minoritaire ne devient pas négatif en sous-saturation (sans lui : −1,7e-10 mol mesuré) et garde la loi régulière à l'équilibre (267 pas, contre plus de 20 000 avec le facteur en dissolution seulement). L'état d'équilibre n'en dépend pas ; la trajectoire de composition, si. Aucune des sources publiques ne mesure cette trajectoire : c'est une hypothèse non vérifiable, documentée comme telle.

**Limite connue du facteur `x_e`** : dans une phase déjà présente, un pôle absent part de `x_e ≈ n*/n_tot`. Sa vitesse de croissance varie alors comme `x_e^(1−1/ν)` et dépend de la valeur numérique de `n*`. Un pôle nouveau ne s'incorpore donc pas de façon physique dans une phase existante. Contournement : déclarer comme phases distinctes un solide hérité (minerai) et un précipité néoformé, ce qui est aussi plus juste physiquement. Correction de fond envisagée : une vitesse par phase `r = k·(Ω_tot^(1/ν) − 1)^n`, répartie entre pôles selon la composition aqueuse `x_e^aq = (IAP_e/K_e)/Ω_tot` en croissance et selon la composition du solide en dissolution. Les deux répartitions coïncident à l'équilibre, d'où l'absence de cassure de pente. Décision 89 : non traité en phase 3b, écrit dans les limites connues ; à reprendre avec un cas synthétique dédié (l'état final de cette variante peut différer de l'équilibre calculé par PHREEQC).

Hypothèse : le solide est homogène (composition moyenne). La croissance zonée, où seule la couche externe échange avec la solution, n'est pas représentée.

### 1.7 Surface réactive

| Modèle | Expression | Données requises |
|---|---|---|
| Mono-taille | `A = A0 · (n/n0)^(2/3)` | Diamètre initial ou surface spécifique |
| Distribution de tailles | Table `A(Δl)`, `V(Δl)` calculée une fois à partir de la granulométrie, `Δl` = épaisseur consommée, supposée identique pour toutes les particules | Distribution granulométrique |
| Constante | `A = A0` | Surface spécifique |

**Variable d'état des solides à surface géométrique** : la quantité `n` seule (invariant linéaire, bilan des éléments exact). L'épaisseur consommée `Δl` est déduite de `n` par inversion de `V(Δl) = n · V_m` (analytique en mono-taille, Newton sur la table en distribution), puis donne `A(Δl)`. Condition de cohérence : `A(Δl) = −dV/dΔl`, testée. L'épuisement est détecté sur `(n/n0)^(1/3)`, qui décroît linéairement à l'approche. Seuil : même règle que pour les composants (section 3.5), `n < 100 · abstol_n`. L'écart sur la date d'épuisement vaut `(100 · abstol_n / n0)^(1/3)` en relatif : il est rapporté par le test. Les surfaces sont calculées avec `max(n, 0)`.

Historique : `Δl` en variable d'état avait été retenue pour lever la singularité de `dA/dn` en zéro. Le jalon a montré que cette singularité ne coûtait presque rien (les pas venaient d'un composant qui disparaît, section 3.5) et que `n` déduite de `Δl` ne tient le bilan qu'à la tolérance du solveur. Une seule variable d'état évite deux représentations de la même grandeur.

Le modèle à distribution généralise les abaques de la thèse : à chaque pas, le volume restant donne `Δl` par interpolation inverse, puis `A`. Les classes entièrement consommées disparaissent naturellement de la table.

### 1.8 Biologie (option)

```
μ      = μ_max(T) · m_Fe2 / (K_s + m_Fe2 · (1 + m_Fe3/K_i)) · C_O2 / (K_O2 + C_O2)
q_Fe2  = μ / Y + m_s                      (Pirt : croissance + maintenance)
r_bio  = q_Fe2 · X                        4 Fe++ + O2 + 4 H+ → 4 Fe+++ + 2 H2O
dX/dt  = (μ − k_d) · X − q_out · X / V
```

Variante conservée de la thèse : profil de biomasse imposé `X(t)`.
Les termes d'inhibition et de limitation par O2 se désactivent par configuration.

### 1.9 Phase gaz (phase 2)

```
N_g      = kLa_g · V_L · ( C*_g − C_g )            C*_g = y_g · P · K_H,g(T)
dn_g/dt  = F_in · y_g,in − F_out · y_g − N_g        F_out fixé par P constante
```

Deux niveaux : gaz en excès (composition `y_g` imposée, pas de bilan gaz) ou bilan complet de la phase gaz. Les constantes de Henry viennent des réactions de dissolution des gaz de Thermoddem.

Convention de pression : le XML Thermoddem exprime les constantes des gaz en **bar**, convention gardée dans le code. PHREEQC travaille en atm : le convertisseur XML vers PHREEQC décale les `log K` des gaz de `log10(1,01325) = 0,0057`.

### 1.10 Entrées, sorties, régulation

| Élément | Description |
|---|---|
| Alimentation | Composition (composants, solides, gaz), débit ou quantité |
| Soutirage | Fraction de la suspension homogène : toutes les quantités extensives sont réduites dans la même proportion |
| Déclencheur horaire | Liste de dates (ajouts ponctuels, prélèvements) |
| Déclencheur continu | Débit constant ou fonction du temps |
| Déclencheur sur condition | Franchissement d'un seuil par une grandeur calculée (pH, Eh, concentration) |
| Régulateur | Maintien d'une consigne par ajout d'un réactif (régulation de pH par acide, base ou calcite) |
| Courbe imposée | Quantité cumulée mesurée, interpolée (exemple : acide ajouté reconstitué de Hubau Fig. 3) |

### 1.11 Grandeurs calculées et contrôles

```
pH  = −log10( γ_H+ · m_H+ )
Eh  = E0(T) + (RT·ln10 / F) · log10( a_Fe3+ / a_Fe2+ )        E0(T) dérivé de Thermoddem
I   = ½ · Σ z_i² · m_i
```

Pour comparer à des mesures, un **opérateur d'observation** est associé à chaque grandeur mesurée. Exemple : fer total dissous = `b_Fe2 + b_Fe3` ; potentiel mesuré = `Eh` ci-dessus, ou corrélation de Yue et al. (2016) appliquée aux concentrations totales Fe(III)/Fe(II), qui est sa définition d'origine.

**Corrélation de Yue** (Yue, Guezennec, Asselin 2016, éq. 1, reprise de Yue et al. 2014) :

```
E (mV/ESH à 25 °C) = −1e-3·T² + 0,91·T + (2,303·R·T/F)·1e3·log10( C_Fe(III),nom / C_Fe(II),nom ) + 492      T en K, n = 1
```

| Point | Contenu |
|---|---|
| Contrôles | 674,42 mV à 25 °C, 678,90 mV à 40 °C (éq. 5 et 6 de l'article), 679,5 mV à 42 °C, pour un rapport de 1 |
| Variables | Concentrations nominales : fer total à chaque degré d'oxydation. Indépendante des concentrations de Fe(III) et de H2SO4 selon les auteurs. |
| Domaine | Établie à partir d'un modèle de spéciation de H2SO4-Fe2(SO4)3-FeSO4-H2O de 25 à 150 °C. Validée en 2016 sur des lixiviats complexes (Cu, autres métaux, bactéries) à température ambiante et vers 40 °C seulement. Les essais de Hubau à 48 et 55 °C sont hors de ce domaine validé. |
| Référence de potentiel | ESH à 25 °C. Les auteurs corrigent les mesures de deux termes thermiques (environ −5,8 et +9,8 mV à 40 °C). Les Eh publiés par Hubau et Mäkinen ne portent pas ces corrections : écart systématique de quelques mV, à intégrer dans l'incertitude d'observation (±10 mV). |
| Sensibilité | Une erreur de 20 % sur le rapport donne environ 5 mV. L'inverse (rapport déduit du potentiel) est très sensible : 3 à 4 mV d'erreur suffisent à fausser le rapport. |

Contrôles exécutés à chaque simulation :

| Contrôle | Critère |
|---|---|
| Conservation de chaque élément (réacteur + cumul entrées − cumul sorties) | Écart relatif < 1e-8 |
| Électroneutralité de la phase aqueuse | `|Σ z_i m_i| / Σ |z_i| m_i` < 1e-8 |
| Quantités de solides | ≥ 0 |

---

## 2. Thermodynamique

### 2.1 Base de données

Source : **Thermoddem** (BRGM, Licence Ouverte Etalab 2.0), fichier XML 2026 (1875 espèces).

Un chargeur lit le XML et construit, pour la liste de composants et de solides donnée en configuration :
- toutes les espèces aqueuses formées de ces composants (avec liste d'exclusion possible) ;
- les réactions et leur `log K(T)` : polynôme analytique de la base par défaut (identique à PHREEQC), interpolation des points tabulés en option ;
- les paramètres du modèle B-dot (A, B, B-dot) en fonction de T : interpolation linéaire des points tabulés par défaut, comme PHREEQC (accord à 1e-9 sur les 45 solutions de référence), spline en option (écart de l'ordre de 5e-3 à 42 °C). L'interpolation linéaire a une dérivée discontinue aux points tabulés : quand la température deviendra une variable d'état (bilan enthalpique), la spline passera par défaut ;
- une surcharge de `log K` par espèce ou par solide dans la configuration, avec source obligatoire. Cas connu : `Jarosite(Na)` vaut +6,74 dans Thermoddem (référence 93sto), soit un écart Na − K de 17,7 unités contre 3,6 à 3,9 dans `wateq4f.dat`, `llnl.dat` et `minteq.v4.dat`. Pour la solution solide, ce sont les écarts entre pôles qui fixent la composition. Ils ne dépendent pas des données de Fe+3, qui s'annulent. Jeu retenu pour les pôles de la jarosite (à 25 °C, réaction de Thermoddem, NH4+ en composant) :

| Pôle | Thermoddem brut | Écart au pôle K (Gaboreau et Vieillard 2004, tab. 2) | Valeur retenue |
|---|---|---|---|
| K | −10,99 | 0 | −10,99 (Thermoddem, ancrage) |
| Na | +6,74 | +3,94 | −7,05 |
| H3O | −5,14 | +3,83 | −7,16 |
| NH4 | −9,78 | +2,74 | −8,25 |

Les écarts de Gaboreau et Vieillard concordent avec `wateq4f.dat` (Na − K : 3,93 ; H − K : 3,82). Les valeurs absolues de ces sources ne sont pas reprises, car elles reposent sur d'autres données pour Fe+3. Les valeurs brutes de Thermoddem restent disponibles pour une analyse de sensibilité ;
- modes de surcharge de `log K(T)` :

| Mode | Expression | Usage |
|---|---|---|
| `shift` | `log K(T) = log K_base(T) + δ` | Valeur à 25 °C corrigée, dépendance en T de la base jugée fiable |
| `relative_to` | `log K(T) = log K_ref(T) + δ` | Pôle d'une solution solide calé sur un pôle de référence : les pôles partagent la dépendance en T de la référence |
| `value` | `log K(25 °C)` + `delta_h` optionnel (van 't Hoff) | Valeur reprise d'une source sans polynôme |

Les pôles Na, H3O et NH4 de la jarosite utilisent `relative_to: Jarosite(K)`. Le mode `shift` hériterait des ΔH de Thermoddem pour ces pôles (Na : −247,9 kJ/mol ; K : −103,2 kJ/mol), ce qui réduirait l'écart Na − K de 1,4 unité à 42 °C et de 2,3 unités à 55 °C. L'hypothèse de ΔH égaux entre pôles est une approximation, à signaler dans les limites connues ;
- pour les solides : formule, masse molaire, volume molaire, `log K(T)` ;
- pour les gaz : constante de dissolution ;
- `ΔH`, `S°`, `Cp` (réservés au bilan enthalpique, phase 3).

### 2.2 Modèles d'activité

```
abstract type ActivityModel end
ln_gamma!(lnγ, model, m, z, T)  →  coefficients d'activité + activité de l'eau
```

| Modèle | Domaine | Statut |
|---|---|---|
| Idéal (γ = 1) | Tests | V1 |
| Davies | I < 0,5 mol/kg | V1 |
| B-dot (Debye-Hückel étendu, modèle associé à Thermoddem) | I < 1 mol/kg environ | V1, modèle par défaut |
| SIT ou Pitzer | Solutions concentrées | Extension |
| ULPDHS (thèse) | Solutions concentrées | Non porté (code non libre) |

**Domaine de validité** : chaque modèle d'activité déclare la force ionique au-delà de laquelle il n'est plus fiable (Davies : 0,5 mol/kg ; B-dot : 1 mol/kg). Le paquet émet un avertissement quand la simulation la dépasse, avec la durée concernée.

**Mesure (phase 2, gypse, 25 °C, écart de solubilité B-dot / Pitzer)** : +1 % dans l'eau ; −35 % à 0,5 mol/kg de Na2SO4 (I = 1,0) ; −56 % à 2 mol/kg ; +2 % à 0,5 mol/kg de H2SO4 ; +52 % à 2 mol/kg. Les lixiviats en milieu Na2SO4 (neutralisation par NaOH, Mäkinen 2020) sont dans la zone de fort écart. `pitzer.dat` ne couvre pas Fe+3 : un modèle de Pitzer complet pour ces milieux demande des paramètres absents des bases libres.

**Limite à documenter** : les lixiviats de biolixiviation ont une force ionique de 0,5 à 2 mol/kg, au bord ou au-delà du domaine de B-dot. L'exemple 1 chiffre l'écart sur la solubilité du gypse en milieu Na2SO4 et H2SO4 jusqu'à 2 mol/kg, par comparaison automatisée avec PHREEQC et sa base `pitzer.dat`. Des données de solubilité de la littérature complèteront ce test plus tard.

### 2.3 Place de PHREEQC et Reaktoro

La thermodynamique est modulable à deux niveaux :

| Niveau | Ce qui est remplacé | Exemples | Jacobien |
|---|---|---|---|
| `ActivityModel` | Le calcul des coefficients d'activité. La spéciation reste dans le solveur du paquet. | Idéal, Davies, B-dot, modèle développé par l'utilisateur | Différentiation automatique |
| `SpeciationEngine` | Tout le calcul d'équilibre : totaux par composant en entrée, activités et molalités en sortie. | Natif (défaut), Reaktoro, PHREEQC | Natif : différentiation automatique. Moteur externe : différences finies, calcul plus lent. |

Avec un moteur externe, les équations de spéciation sortent du système (section 3.1) : le moteur est appelé à chaque évaluation des vitesses et le système se réduit aux bilans différentiels.

PHREEQC, avec la même base Thermoddem, sert aussi de **référence de vérification** du moteur natif. Aucun moteur externe n'est une dépendance obligatoire.

---

## 3. Résolution numérique

### 3.1 Forme du système

```
M · du/dt = f(u, p, t)

u = [ b (Nc) | n_s (Ns) | X | n_g | y (Nc+Nx−1) | W ]
M = diag( 1 ... 1 | 0 ... 0 )         lignes nulles = équations de spéciation
```

Système algébro-différentiel d'indice 1. Taille typique : 2·Nc + Nx + Ns, soit 30 à 150 inconnues pour les exemples.

Structure du jacobien : avec un modèle d'activité qui dépend de la force ionique (Davies, B-dot), chaque coefficient d'activité dépend de toutes les molalités, et les lignes d'action de masse sont pleines. Deux variantes sont mesurées au jalon de la phase 2 :

| Variante | Structure | Coût |
|---|---|---|
| Jacobien dense | Pleine | Négligeable sous ~150 inconnues (factorisation LU dense) |
| Force ionique `I` en inconnue auxiliaire, avec l'équation `0 = I − ½ Σ z_i² m_i` | Creuse | Une inconnue de plus, utile si la taille augmente |

Mesures du jalon de la phase 2 (31 et 70 inconnues) : le jacobien dense coûte quelques millisecondes pour une simulation de 14 jours, et `I` auxiliaire n'apporte que 25 à 40 %. **Défaut retenu : jacobien dense, résidu générique.** La variante creuse sera reprise si un système dépasse quelques centaines d'inconnues.

| Option | Solveur (DifferentialEquations.jl) | Jacobien | Rôle |
|---|---|---|---|
| Matrice de masse | Rodas5P (défaut, seul solveur garanti) ; FBDF expérimental | Différentiation automatique, jacobien dense | Recommandé par défaut |
| DAE implicite | IDA (Sundials) | Différences finies ou fourni | Alternative |
| Relaxation (thèse) | Tout solveur raide | Différentiation automatique | Secours : équations de spéciation remplacées par `dy/dt = −κ · résidu` |

Statut de FBDF (phase 2) : plus rapide de 2 à 4 fois, mais bilans à 1e-7 dès I ≈ 1,1 mol/kg et instable à I = 1,6. Rodas5P tient les bilans à 2e-14 sur toute la plage. FBDF reste disponible, signalé comme expérimental, avec un test en échec connu.

Le choix se fait par un paramètre de configuration. La formulation en composants devrait retirer l'essentiel de la raideur qui avait motivé la relaxation dans la thèse. C'est à confirmer sur l'exemple 4.

### 3.2 Initialisation

1. L'utilisateur donne des quantités de sels, d'acides et de solides, ou des totaux par composant, ou un pH cible à atteindre par ajustement d'un composant.
2. Résolution du problème de spéciation seul (Newton amorti sur `y`, départ d'une solution idéale).
3. Contrôle des bilans, puis lancement de l'intégration avec un état initial cohérent.

### 3.3 Événements

| Événement | Détection | Action |
|---|---|---|
| Sursaturation d'un solide absent | `Ω_s − Ω_crit` (ou `Ω_tot`) passe par 0 | Enregistre `t_sat`, active la loi de précipitation |
| Épuisement d'un solide | `n_s − ε` passe par 0 | Fige `n_s = 0`, désactive ses lois |
| Ajout ou prélèvement daté | Date | Modifie l'état, réinitialise la spéciation |
| Seuil sur grandeur calculée | Fonction de l'état | Action configurée (ajout, bascule de mode, arrêt) |

Après toute modification discontinue de l'état, la spéciation est recalculée avant de reprendre l'intégration.

La cohérence des équations algébriques est **à la charge du paquet**, pas du solveur : à t0 et après chaque événement, le paquet recalcule la spéciation par son propre Newton amorti, contrôle le résidu algébrique et s'arrête en erreur s'il dépasse la tolérance. La vérification interne du solveur est désactivée (`initializealg = NoInit()`). Raison (jalon de la phase 2) : FBDF vérifiait l'état interpolé à l'instant d'un événement continu, avant son application, et échouait à 2,3e-9 pour une tolérance de 1e-10. Ce choix rend le comportement identique pour tous les solveurs.

### 3.4 Tolérances

Variables en log pour la spéciation : tolérance absolue uniforme. Quantités en moles : tolérance absolue proportionnelle à l'échelle de chaque variable (le code d'origine imposait 1e-20 partout).

Avec `rtol = 1e-6` et `|ln m|` de 10 à 50, c'est le terme relatif qui fixe la précision sur `ln m` (de 1e-5 à 5e-5, soit la même précision relative sur `m`). Le résidu algébrique aux instants enregistrés est de l'ordre de `rtol`. Les grandeurs exportées (pH, Eh, Ω, molalités) sont recalculées par une spéciation sur les totaux enregistrés, cohérente à l'arrondi machine (option active par défaut).

### 3.5 Composants qui disparaissent

Quand le total `b_k` d'un composant passe sous sa tolérance absolue, l'intégrateur ne le résout plus : `b_k` n'est plus que du bruit numérique, il peut devenir négatif, et `ln m` n'a alors plus de solution. Le seuil est fixé par cette tolérance, pas par un choix arbitraire.

Traitement à taille fixe (gel du composant) :

| Étape | Action |
|---|---|
| Gel | Événement `b_k < c · abstol_k` (c de l'ordre de 10 à 100) : bilan `db_k/dt = 0` avec `b_k` conservé (la trace reste dans les bilans), équations des espèces du composant remplacées par `y_i = y_i(gel)`, contributions retirées de la force ionique et des vitesses |
| Réactivation | Événement : somme des termes de production du composant devenue positive. Équations rétablies, spéciation recalculée. |
| Absent à t0 | Composant démarré gelé, avec un total de trace documenté |

Le nombre d'inconnues ne change pas : la matrice de masse, les caches du solveur et la structure du jacobien restent valides. La désactivation avec redimensionnement de l'état est écartée.

---

## 4. Architecture logicielle (Julia)

```
MultiphaseReactors.jl/
├── src/
│   ├── database/        chargeur Thermoddem (XML), sélection des espèces, log K(T)
│   ├── chemistry/       composants, espèces, stoechiométrie, changement de base
│   ├── activity/        ActivityModel : Ideal, Davies, Bdot
│   ├── speciation/      résidus de spéciation, initialisation, grandeurs dérivées (pH, Eh, Ω)
│   ├── solids/          solides purs, solutions solides, modèles de surface
│   ├── kinetics/        RateLaw : TST, électrochimique, Holmes-Crundwell, précipitation, Monod-Pirt
│   ├── gas/             transfert gaz-liquide (phase 2)
│   ├── reactor/         assemblage du système, alimentations, soutirages, régulateurs, événements
│   ├── solve/           interface solveurs, tolérances, contrôles de bilans
│   ├── observe/         opérateurs d'observation, comparaison aux données
│   └── io/              lecture YAML, lecture des jeux de données, export des résultats
├── data/
│   ├── thermoddem/      base (licence Etalab 2.0, source citée)
│   └── experiments/     hubau2020/, makinen2020/ (CSV + metadata.yaml)
├── examples/            un dossier par exemple (section 6)
├── test/                tests unitaires et de vérification (section 7)
└── docs/                modèle mathématique, guide, limites connues
```

Types abstraits (points d'extension) : `ActivityModel`, `SpeciationEngine`, `RateLaw`, `SurfaceModel`, `MixingModel`, `FeedTrigger`, `ObservationOperator`.

Dépendances : sous-paquets OrdinaryDiffEqRosenbrock et OrdinaryDiffEqBDF (pas OrdinaryDiffEq complet), ForwardDiff, YAML, EzXML, CSV. En extensions de paquet (chargées seulement si l'utilisateur installe la dépendance) : Sundials (IDA), Reaktoro, PHREEQC. Pour le calage et la sensibilité : Optimization.jl, GlobalSensitivity.jl.

---

## 5. Configuration

Extrait (exemple 5, Mäkinen 100 g/L) :

```yaml
database: data/thermoddem/xml_thermoddem_lvl2_no-org_10jul26.xml
solvent: H2O
activity_model: bdot
temperature: 303.15          # K

components: [H2O, H+, SO4--, Fe++, Fe+++, Co++, Ni++, Zn++, K+, NH4+, Mg++, Ca++, Na+, HPO4--, O2(aq)]
exclude_species: []

solids:
  - name: Pyrite_Co
    formula: {Fe: 0.985, Co: 0.015, S: 2}
    initial: {mass_fraction: 0.675}
    surface: {model: monosize, d0: 10e-6}
    dissolution:
      law: electrochemical
      k_ref: 6.2e-6            # mol/m2/min, à caler
      Ea: 83000
      order: 0.57
      sulfate_yield: 0.64
  - name: Gypsum
    initial: 0
    precipitation: {law: fast_equilibrium}
  - name: Jarosite
    solid_solution: {end_members: [Jarosite(K), Jarosite(Na), Jarosite(NH4), Jarosite(H)], mixing: ideal}
    initial: 0
    precipitation: {law: nucleation, k: 1.0e-8, order: 2, omega_crit: 1.1, t_induction: 2880}

biology:
  model: monod_pirt
  mu_max: 1.0e-3
  Ks: 1.0e-3
  yield: 1.0e12
  maintenance: 0.0

reactor:
  volume: 1.0                 # L
  solid_load: 100             # g/L
  feeds:
    - name: pH_control
      reagent: H2SO4
      trigger: {type: controller, variable: pH, range: [1.5, 2.0]}

solver: {formulation: mass_matrix, method: Rodas5P, rtol: 1.0e-6}

observations: data/experiments/makinen2020/
```

Les valeurs numériques ci-dessus sont des emplacements à renseigner, pas des paramètres calés.

---

## 6. Exemples d'application

| # | Exemple | Données | Démontre | Critère de réussite |
|---|---|---|---|---|
| 1 | Spéciation Fe-SO4-H2O et saturations (jarosites, gypse), 25 à 60 °C | PHREEQC + Thermoddem (fichier `.dat` de la même version que le XML) ; sorties de référence versionnées dans `test/fixtures/` | Thermodynamique | Écart sur log m < 1e-3 et sur SI < 0,01 avec le même modèle d'activité et la même source de `log K(T)` |
| 2 | Précipitation d'une jarosite K/Na/NH4 en solution solide | Synthétique ; état final comparé à l'équilibre PHREEQC | Solutions solides, nucléation, induction | État final à moins de 1 % de l'équilibre ; bilans fermés |
| 3 | Lixiviation chimique d'un minerai multi-sulfures à 55 °C | Hubau 2020, essais abiotiques (Fig. 9, 10C-D) | Dissolution sans biologie, consommation d'acide | Calage reproduisant Fe, Co, Eh, H+ ; paramètres identifiables listés |
| 4 | Biolixiviation batch avec acide imposé | Hubau 2020, KCC 42 °C (Fig. 3, 4, 5) | Couplage complet en semi-batch | Paramètres de dissolution repris de l'exemple 3, seule la biologie est calée |
| 5 | Effet de la densité de pulpe | Mäkinen 2020, réacteurs 50 et 100 g/L (Fig. 2, 3) | Calage puis prédiction | Calage sur 50 g/L, prédiction de 100 g/L sans retouche, écart chiffré |
| 6 | Précipitation d'un sel minéral, hors biolixiviation (décision 86) | Publiées sous licence ouverte, jeu à choisir : plusieurs sursaturations initiales ou couple ensemencé / non ensemencé | Loi empirique comparée à la loi nucléation + croissance sur la surface ; second domaine d'application | Calage sur une partie des conditions, transposition aux autres ; critère écrit avant le calcul |
| 7 | Continu puis batch | Mäkinen 2020, mini-pilote (Fig. 4) | Régime continu, bascule de mode | Régime établi puis montée des rendements reproduits avec les paramètres de l'exemple 5 |
| 8 | Transfert O2/CO2 (phase 2) | Synthétique | Phase gaz | Solution analytique d'un transfert simple retrouvée |

Chaque exemple contient : la configuration, un script d'exécution, les figures modèle/données, et une note sur ce qui est calé, fixé par la littérature ou non identifiable.

Aucune des deux sources ne dose Fe(II) et Fe(III) séparément. Le potentiel est la seule information sur leur rapport, ce qui limite l'identification des paramètres biologiques. L'analyse de sensibilité (indices de Sobol ou Morris) et les profils de vraisemblance rendent cette limite explicite.

---

## 7. Vérification et tests

| Test | Référence | Tolérance |
|---|---|---|
| log K(T) relus depuis la base | Valeurs tabulées Thermoddem | 1e-6 aux points où le polynôme de la base est exact (0, 25, 300 °C). Ailleurs, l'écart polynôme/table est borné et documenté (médiane 5e-3 à 60 °C, 0,26 au pire). |
| Coefficients d'activité (Davies, B-dot) | Valeurs calculées à la main ; coefficients moyens NIST pour NaCl et KCl | 1e-10 ; écart documenté pour NIST |
| Spéciation : acide sulfurique, système carbonate, Fe-SO4 | PHREEQC | 1e-3 sur log m |
| Changement de base de composants | Résultat invariant | 1e-10 |
| Dissolution à vitesse constante, surface mono-taille | Solution analytique | 1e-6 |
| Surface avec distribution de tailles | Somme directe sur les classes | 1e-8 |
| Précipitation jusqu'à l'équilibre | Ω → 1, quantité précipitée égale à PHREEQC | 1 % |
| Solution solide idéale binaire | Diagramme de Lippmann analytique | 1e-4 |
| Monod en batch sans solide | Solution analytique implicite | 1e-6 |
| Réacteur continu, traceur inerte | `C(t) = C0 · exp(−t/τ)` | 1e-8 |
| Événements : apparition, épuisement, ajout daté | Dates et bilans | Bilans à 1e-8 |
| Conservation des éléments et de la charge sur tous les exemples | Section 1.11 | 1e-8 |
| Équivalence des formulations matrice de masse, IDA, relaxation | Trajectoires | 1e-3 relatif |

Intégration continue : tests à chaque modification, exemples 1 et 2 rejoués.

---

## 8. Feuille de route

| Phase | Contenu | État (10/12/2026) |
|---|---|---|
| 0 | Squelette du paquet, chargeur Thermoddem, lecture YAML, chimie (composants, stoechiométrie) | Fusionnée |
| 1 | Modèles d'activité, spéciation, initialisation, **exemple 1** | Fusionnée |
| 2 | Réacteur : solides purs, lois cinétiques, surface, événements, alimentations, contrôles de bilans | Fusionnée |
| 3 | Solutions solides, nucléation, **exemple 2** | Fusionnée |
| 4a | Biologie (Monod/Pirt), opérateurs d'observation, **exemple 3** (Hubau abiotique) | Fusionnée |
| 4b | Calage (moindres carrés pondérés, paramètres en échelle log) et sensibilité (Morris, Sobol, profils de vraisemblance) | Fusionnée, avec la consolidation 4b2 |
| Mécanismes | Loi générique, registre de lois, voies de dissolution parallèles, FeS-alt porteurs de Co (décisions 36 à 39, 49) | Fusionnée |
| Consolidation ex. 3 | H2S exporté, catalyse par le Cu, autres porteurs de Co, réévaluation à 1e-6 (décisions 57 à 60) | Fusionnée |
| 4c | **Exemples 4 et 5** (Hubau biotique à 42, 48 et 55 °C ; Mäkinen 50 et 100 g/L) | Fusionnée |
| 3b | Précipitation : loi nucléation + croissance sur la surface (niveau 1), **exemple 6** hors biolixiviation, comparaison B-dot / Pitzer sur la sursaturation (décision 86) | À faire, avant le passage en public |
| 4d | Alimentation en solide par lots, **exemple 7** (mini-pilote de Mäkinen) | À faire |
| 5 | Documentation, optimisation de la compilation, intégration continue, publication (dépôt public, DOI Zenodo) | À faire |
| 6 | Phase gaz (kLa, H2S), **exemple 8** | À faire, après le passage en public (décision 88 a) |
| 7 | Extensions : Margules, bilan enthalpique, SIT/Pitzer, complémentarité, moteurs externes | À faire |

### 8.1 Mise en place du dépôt (à faire en phase 0)

**Licence (double licence AGPL-3.0 + commerciale)**

| Tâche | Détail |
|---|---|
| Fichier `LICENSE` | Texte officiel "GNU Affero General Public License v3.0" (choix proposé par GitHub à la création du dépôt) |
| `Project.toml` | `license = "AGPL-3.0-only"` (décidé le 18/11/2026 ; "only" laisse au titulaire le choix de passer à une version future) |
| En-tête des fichiers source | `# SPDX-License-Identifier: AGPL-3.0-only` et `# Copyright (c) 2026 Younes AJEDDIG` |
| README, section "License" | Licence publique AGPL-3.0 ; phrase "Commercial licensing available" avec adresse de contact |
| `COMMERCIAL.md` | Qui est concerné (intégration dans un produit ou service non publié sous AGPL), comment demander une licence |
| `CONTRIBUTING.md` + accord de contribution (CLA) | Toute contribution externe accorde au titulaire le droit de la redistribuer sous les deux licences. Aucune contribution externe fusionnée avant sa mise en place. |
| `data/thermoddem/` | Fichier `NOTICE` : source BRGM, Licence Ouverte Etalab 2.0, version et date de la base |
| `data/experiments/` | Dans chaque dossier, `metadata.yaml` avec référence, DOI et licence de l'article source |
| Titulaire des droits | Younes AJEDDIG, personne physique |

**Dépôt**

| Tâche | Détail |
|---|---|
| Nom | `MultiphaseReactors.jl`, après vérification de disponibilité (registre Julia General, GitHub) |
| Structure | Arborescence de la section 4, générée avec PkgTemplates.jl (tests, intégration continue GitHub Actions, documentation Documenter.jl) |
| Langue | Anglais partout (code, commentaires, README, docs, messages de commit) |
| Version Julia | Version LTS courante comme minimum, testée aussi sur la version stable |
| Fichiers à ne jamais versionner | Code Fortran d'origine et ses sorties, PDF d'articles, données non publiées |
| Données d'entrée à copier | Thermoddem XML 2026 dans `data/thermoddem/` ; données publiques numérisées dans `data/experiments/`, scripts de numérisation dans `tools/digitization/` |

**Ordre de développement de la phase 0**

1. Squelette du paquet, licence, intégration continue qui passe à vide.
2. `database/` : lecture du XML Thermoddem, sélection des espèces à partir d'une liste de composants, évaluation de `log K(T)`. Test : valeurs tabulées de la base.
3. `chemistry/` : composants, matrice de stoechiométrie des espèces secondaires et des solides, changement de base. Test : conservation des éléments et de la charge pour chaque réaction.
4. `io/` : lecture de la configuration YAML (section 5) et construction du système chimique. Test : configuration de l'exemple 1 chargée sans erreur.

Jalon de risque : fin de phase 2. Si la formulation en matrice de masse ne converge pas sur un système Fe-SO4 avec pyrite et jarosite, basculer sur la relaxation avant d'aller plus loin.

---

## 9. Arbitrages

La numérotation des décisions est continue. Une décision ou un alinéa retiré de cette version publiée est remplacé par la mention « interne, non publiée ».

### Tranchés (18/11/2026)

| # | Sujet | Décision |
|---|---|---|
| 1 | Thermodynamique | Modulable à deux niveaux (section 2.3) : modèles d'activité natifs ou développés par l'utilisateur, et moteurs de spéciation externes (Reaktoro, PHREEQC) branchables |
| 2 | Formulation par défaut | Matrice de masse. IDA et relaxation en options. |
| 3 | Nom du paquet | `MultiphaseReactors.jl`, sous réserve de disponibilité sur le registre Julia et sur GitHub |
| 4 | Langue du dépôt | Anglais pour le code, le README et la documentation |
| 5 | Licence | Double licence : AGPL-3.0 publique + licence commerciale sur demande (section 8.1). Thermoddem redistribuée sous Etalab 2.0 avec mention de la source. |

### Tranchés après la phase 1 (19/11/2026)

| # | Sujet | Décision |
|---|---|---|
| 8 | Inconnues algébriques | `ln m` de tous les solutés (section 1.1). Écriture réduite gardée comme optimisation. |
| 9 | Dépendance en T | `log K` : polynôme par défaut. A, B, B-dot : interpolation linéaire par défaut, spline en option (section 2.1) |
| 10 | Pôles de la jarosite | Ancrage sur la jarosite-K de Thermoddem, autres pôles par les écarts de Gaboreau et Vieillard 2004 (section 2.1). Appliqué en phase 3. |
| 11 | Soufre élémentaire | Solide coproduit `S(alpha)`, inerte par défaut (section 1.5) |
| 12 | Gaz | Bar en natif, décalage dans le convertisseur PHREEQC (section 1.9) |
| 13 | Référence en milieu sulfate | Comparaison avec `pitzer.dat` sur le gypse (section 2.2) |
| 14 | pH cible à l'initialisation | Recherche de racine externe autour de la spéciation, sur la quantité d'un réactif neutre (`adjust_with: H2SO4`) |

### Tranchés après la phase 2 (19/11/2026)

| # | Sujet | Décision |
|---|---|---|
| 16 | Solveur | Rodas5P par défaut et seul garanti. FBDF expérimental ; son comportement à force ionique élevée dépend de l'environnement, cas gardé dans `benchmark/` |
| 17 | Rendement en sulfate de la pyrite | Exprimé par le coefficient du coproduit `S(alpha)` (`2(1−β)`). Ce coefficient doit pouvoir être un paramètre calé (phase 4) |
| 18 | Domaine de validité de l'activité | Chaque `ActivityModel` déclare une force ionique maximale ; avertissement en sortie quand elle est dépassée |
| 19 | Solutions solides | Un pôle par variable d'état ; une entité « phase » regroupe les pôles pour l'apparition et les sorties (section 1.6) |

### Tranchés après la phase 3 (19/11/2026)

| # | Sujet | Décision |
|---|---|---|
| 20 | Loi par pôle | Facteur `x_e` conservé (section 1.6) |
| 21 | Dérivées pour le calage | ForwardDiff si le scénario n'a pas d'événement dépendant de l'état ; différences finies sinon (apparition, épuisement). Avec ~70 ms par simulation et une dizaine de paramètres, un gradient coûte moins d'une seconde. Pas de sensibilité des dates d'événements à développer. |
| 22 | Solide alimenté en continu (ancienne question 15) | Lots de particules préalloués, un par fenêtre d'alimentation (taille de fenêtre en configuration, par défaut une fraction du temps de séjour), démarrés vides et activés par événement. Les soutirages retirent la même fraction de chaque lot. Sorties et lois agrégées par minéral. Le modèle à écoulement ségrégé est écarté : il suppose une solution de composition fixe, ce qui n'est pas le cas ici. |

### Tranchés en phase 4a (19/11/2026)

| # | Sujet | Décision |
|---|---|---|
| 23 | Monod | Concentrations nominales (Fe(II) total, Fe(III) total), cohérentes avec les constantes de la littérature, ajustées sur des totaux |
| 24 | Exemple 3 | Série « eau acidifiée » de Hubau seule (les séries 0Km ont développé une biomasse). Une réaction par grandeur observée : fraction soluble en état initial, gangue acidivore agrégée, oxydation de Fe(II) par O2, sulfure porteur de Co, précipitation de Fe(III) |
| 25 | Jarosites de l'exemple 3 | Jarosite du minerai et précipité néoformé déclarés comme deux phases distinctes |
| 26 | Eh à 55 °C | Nernst comme opérateur principal (Yue hors du domaine validé), Yue tracé pour information. Convention supposée pour les Eh publiés par Hubau et al. 2020 : ESH à la température de la solution, sans correction de cellule thermique (déduit de Yue et al. 2016, non confirmé par Hubau) |
| 27 | Puits de Fe(III) de l'exemple 3 (révisée le 20/11) | Deux variantes de modèle comparées, au même nombre de paramètres libres. **J (référence)** : croissance de la jarosite (K, H3O) du minerai, qui sert de germe, avec une source de K par dissolution des silicates potassiques (biotite, feldspath K) aux vitesses de la littérature, sans paramètre libre ajouté. **G** : précipitation de goethite. La littérature désigne la jarosite à pH < 2 et donne la goethite cinétiquement inhibée (demi-vies de plusieurs mois). Les deux puits retirent le même Fe(III) et ne sont pas identifiables ensemble avec les mesures disponibles (ni K ni sulfate dans cet essai) : pas de modèle qui contient les deux. |
| 28 | Principe P1 | Tout ce que l'exemple 3 construit en Julia (même minéral dans deux phases, `NominalRatioRate`) doit être exprimable dans le YAML avant la fin de la 4b |
| 29 | pO2 | Corrigée de la pression de vapeur d'eau (0,177 atm à 55 °C sous air saturé) |
| 30 | Rendement en sulfate β (exemple 3) | Fixé à 0,92 (déduit du bilan de la Fig. 11), non calé : il est corrélé au facteur d'oxydation. Inclus dans l'analyse de sensibilité et dans un profil de vraisemblance croisé avec ce facteur |
| 31 | Oxydation de Fe(II) et activité résiduelle | Loi de Wermink et Versteeg (2017) avec un facteur d'acidité borné à [1, 10] (extrapolation de [H2SO4]^−0,6 à pH 1,7). Variante avec un terme biotique résiduel à un paramètre, testée dès le calage : Hubau et al. mesurent jusqu'à 5,7e5 copies/mL dans cet essai. Le multiplicateur actuel de 300 sort de la borne : il est le signe d'un mécanisme manquant, pas un paramètre acceptable |

### Tranchés après la phase 4b (20/11/2026)

| # | Sujet | Décision |
|---|---|---|
| 32 | Pondération des observations | Une incertitude par type de grandeur (Eh, H+, Co, Fe), estimée à partir des résidus (vraisemblance concentrée : Σ_k n_k·ln(SSR_k/n_k)). L'erreur de lecture reste un plancher. Les intervalles et les profils utilisent cette échelle : avec la seule erreur de lecture, l'objectif vaut 20 à 180 fois le nombre de points et les intervalles seraient beaucoup trop étroits |
| 33 | Régulateur pendant le calage | Option de régulateur continu (proportionnel, constante de temps courte) à la place du tout ou rien, pour rendre l'objectif lisse. Le tout ou rien reste disponible |
| 34 | Résultat de l'exemple 3 (révisé le 21/11) | **Non conclusif sur la biologie.** Le besoin d'un terme biotique vient de l'oxydation brute de Fe(II) que réclame le modèle (22 mg/L/h), elle-même gonflée par la consommation de Fe(III) de la pyrite (β = 0,92, loi de Bouffard hors domaine). Hubau, thèse 2019, tableau 22, dans le même type de réacteur, donne un facteur d'acidité d'environ 8 sur la loi de Wermink (décision 44), soit 2 à 5 mg/L/h à 55 °C pour 1 à 1,5 g/L : au-dessus de l'oxydation nette de 1 à 2 mg/L/h qu'exige la montée de Eh. À refaire après les corrections des décisions 40 à 44 |
| 35 | Optimiseurs | Implémentations propres (Levenberg-Marquardt borné, recherche par motif, Morris, Sobol), testées. Écart à la §4 accepté ; un accès à Optimization.jl et GlobalSensitivity.jl par extension de paquet est à étudier en phase 5 |

### Mécanismes de dissolution (20/11/2026)

| # | Sujet | Décision |
|---|---|---|
| 36 | Lois de vitesse | Loi générique en YAML : `r = s · k(T) · A · Π a_i^n_i · Π C_nom,j^p_j · (1 − Ω^θ)^η`, affinité optionnelle, surface optionnelle (réactions en solution), `Ea` et `T_ref`. Elle couvre les lois actuelles et reste calable (principe P1). En complément, un registre `register_rate_law(nom, constructeur)` permet d'utiliser depuis le YAML une loi écrite en Julia (Holmes-Crundwell, lois utilisateur) |
| 37 | Voies de dissolution parallèles | `dissolution` accepte une liste de voies, chacune avec son nom, sa loi, sa stoechiométrie et ses coproduits, sur la surface commune du solide. Les voies sources de la polysulfure (sulfures solubles dans l'acide : pyrrhotite, sphalérite, pentlandite) sont ainsi exprimables |
| 38 | Stoechiométrie | Ordre de résolution : (1) réaction de la base de données quand l'espèce y figure ; (2) bilan des éléments et de la charge s'il a une solution unique ; (3) sinon, clé `stoichiometry` explicite obligatoire, contrôlée (éléments, charge), avec un message d'erreur qui le demande |
| 39 | Soufre réduit | Niveau 1 (maintenant) : voie acide écrite avec l'oxydation rapide de H2S incluse, `FeS + 2 H+ + ½ O2 → Fe2+ + S0 + H2O`, loi en `a(H+)^n`. Pas de composant S(-II), la règle du redox découplé est inchangée. Niveau 2 (phase 6, avec la phase gaz) : composant HS-, réduction de Fe(III) par H2S, départ de H2S par le gaz |

### Après relecture des notes de lecture de l'auteur, hors dépôt (20/11/2026)

| # | Sujet | Décision |
|---|---|---|
| 40 | Domaine de la loi de Bouffard | Vérifiée sur l'article : 45-75 °C, Fe(III)/Fe(II) de 10 à 300, β = 0,64 ± 0,02, croissant avec le potentiel (50 à 70 % attendus), pyrite inerte sous log(rapport) = -1. Le code avertit quand la loi est utilisée hors de ce domaine. Exemple 3 : log(rapport) d'environ -1,4 à +0,9, donc hors domaine |
| 41 | Rendement en sulfate de l'exemple 3 | β = 0,92 tiré de la Fig. 11 de Hubau sort de la plage physique de la pyrite : le sulfate mesuré vient aussi d'autres phases. Revenir à β = 0,64 (Bouffard) par défaut, 0,92 en sensibilité |
| 42 | Complexes Fe(III)-sulfate | Thermoddem : FeHSO4+2 à log K = 2,48 sur Fe3+ + SO4-2 + H+ (valeur cohérente avec les bases PHREEQC : 4,468), et Fe(SO4)2- absent. Clé `extra_species` (réaction, log K, ΔH, source) et surcharge de FeHSO4+2 ; variante de sensibilité « Thermoddem corrigé » sur Eh (Nernst) et sur l'indice de saturation de la jarosite |
| 43 | Dépendance en T de la jarosite-K | ΔrH publiés très dispersés (Baron et Palmer : -45 ± 5 kJ/mol ; Thermoddem : -103,2 ; `wateq4f.dat` et `minteq.v4.dat` : environ -131). À 55 °C, l'écart entre extrêmes vaut environ 1,4 unité de log K. À inclure dans l'analyse de sensibilité de l'exemple 3 (comparaison J / G) |
| 44 | Facteur d'acidité de l'oxydation de Fe(II) par O2 | Ancrage indépendant : Hubau (thèse 2019, tableau 22) mesure 61 mg/L/h d'oxydation abiotique (2 L, milieu 0Km, 9 g/L de Fe(II), 40 °C, 100 L/h d'air à 1 % CO2, 400 rpm, réacteur non stérilisé, pente maximale). La loi de Wermink et Versteeg sans correction d'acidité donne 7,3 mg/L/h dans ces conditions : facteur ≈ 8. Utilisé comme a priori du calage, borne haute relevée à 20 |
| 45 | Minéralogie de Sotkamo (Hubau 2020, vérifiée) | Porteurs de Co : pyrite (0,09 à 1,27 % en masse de Co, confirmé par EMPA, porteur principal selon les auteurs), violarite (3,6 %, un seul grain, 0,06 % du minerai), pyrrhotite (0,07 à 0,13 %), FeS-alt et Fe-Ox/CO3 (jusqu'à 0,08 %). Pentlandite 0,01 % : négligeable. Phases à inclure : gypse 2,70 % (équilibre rapide), Fe-Ox/CO3 2,69 % (acidivore), chlorite 2,72 %, trémolite 4,03 %, biotite 0,97 %. Sulfure dissous à 81 % et S0 produit dans l'essai en eau acidifiée |

### Après la phase 4b2 (21/11/2026)

| # | Sujet | Décision |
|---|---|---|
| 46 | Conclusion de l'exemple 3 | Avec le Co entièrement dans la pyrite, dissoute par Fe(III) seul, aucune variante sans biologie n'ajuste les quatre courbes. Cette hypothèse est déjà la plus favorable à la chimie (0,49 % de Co dans la pyrite, le maximum compatible avec le Co total), mais elle n'est pas imposée par les données : d'après les bornes EMPA de Hubau 2020, les FeS-alt peuvent porter jusqu'à 96 mg/kg de Co (55 % du total), les Fe-Ox/CO3 et la violarite environ 22 mg/kg chacun, la pyrrhotite au plus 4 mg/kg. Conclusion maintenue comme conditionnelle jusqu'au test de la partie D |
| 47 | Puits de Fe(III) | La variante G est présentée comme un puits de Fe(III) effectif, représenté par la goethite. La littérature donne la précipitation de goethite cinétiquement inhibée à pH < 2 : le résultat ne démontre pas la formation de goethite |
| 48 | Convention des constantes | `logk_overrides` et `extra_species` prennent tous deux une réaction écrite explicitement, et le log K s'applique à la réaction telle qu'écrite. Plus de convention implicite (formation ou dissociation) |
| 49 | Premier cas de la partie D | Porteur de Co soluble dans l'acide : FeS-alt (oxyhydroxysulfates de fer à sulfures résiduels), voies acide et ferrique en parallèle. La part du Co dans les FeS-alt est un paramètre borné par l'EMPA (0 à 96 mg/kg). La pyrrhotite, qui porte au plus 2 % du Co, n'est pas le cas décisif |

### Après la partie D (22/11/2026)

| # | Sujet | Décision |
|---|---|---|
| 50 | Conclusion de l'exemple 3 | Avec les FeS-alt porteurs de Co (96 mg/kg, intervalle 82 à 96), le Co ne demande plus de biologie. Le potentiel et le fer dissous demandent une source d'oxydation de Fe(II) au-delà de la loi de l'O2 non catalysée (facteur d'acidité en butée à 20). Une oxydation biologique résiduelle est cohérente avec les copies de gènes mesurées ; une catalyse par le Cu dissous n'a pas été testée. Formulation à garder dans la doc et les PR |
| 51 | Soufre de la voie acide des FeS-alt | Fraction φ du soufre réduit qui finit en S0 (0 à 1), le reste quitte le réacteur en H2S entraîné par l'air (sortie comptée dans les bilans, sans consommation d'oxydant). φ est calé sur le S0 mesuré. Justification : aération de 120 L/h à 55 °C, et dégagement de H2S signalé par Hubau et al. 2020 |
| 52 | β de la pyrite | Reste fixé à 0,64. La préférence des données pour 0,92 (13 points) est à revoir une fois le S0 corrigé par la décision 51 |
| 53 | Borne du Co dans les FeS-alt | 96 mg/kg reste ferme (teneur EMPA maximale × QEMSCAN). Variante de sensibilité : autres porteurs solubles en milieu acide, Fe-Ox/CO3 (≤ 22 mg/kg) et violarite (≤ 22 mg/kg) |
| 54 | Tolérance des calages | rtol = 1e-4 accepté pour le calage, à condition de réévaluer à 1e-6 les meilleurs jeux et les extrémités des profils. Écart toléré sur l'objectif : 1 unité |
| 55 | Exemple 4 (4c) | Départ du bassin FeS-alt, le reste du Co dans la pyrite (qui se dissout quand Eh est élevé dans les essais biotiques). Calage conjoint sur KCC 42 °C, TW48 48 °C et N55 55 °C pour identifier les énergies d'activation (voie acide des FeS-alt, biologie). Mêmes grandeurs que l'exemple 3 ; Zn, Ni, Cu reportés. Biomasse contrainte par les copies de gènes publiées si elles existent pour ces essais, sinon a priori de la littérature vérifiée (notes de lecture de l'auteur, hors dépôt) |
| 56 | Compléments à 50, 53 et 55 (22/11/2026) | (a) Les 96 mg/kg sont la teneur EMPA **maximale** : le bassin FeS-alt suppose tous les grains au maximum, à écrire dans la note de l'exemple 3. (b) Variante « catalyse par le Cu dissous » sur l'oxydation de Fe(II) par O2 (loi générique, un paramètre, ordre tiré d'une source citée), à passer avant d'écrire « biologie résiduelle » dans la doc publique. (c) Exemple 4 : la part de Co entre FeS-alt et pyrite est recalée sur les essais biotiques, pas reprise à 96 ; Hubau 2020 indique que le Co n'entre en solution qu'après la montée de Eh vers 800 mV. (d) Mäkinen : pH régulé entre 1,5 et 2,0 dans les réacteurs de 1 L ; consommations totales d'acide et de base publiées utilisées comme observations finales. (e) Nommage des branches : `phase-4c`, puis `phase-4d-particle-lots` pour la 4d de la feuille de route |
| 57 | Organisation et outils avant la 4c (22/11/2026) | (a) Étapes de consolidation de l'exemple 3 (réévaluation à 1e-6, fraction de S0, variante Cu, autres porteurs) sur une branche à part, fusionnée avant la 4c. (b) H2S sorti : pseudo-solide inerte « H2S exporté » (formule H2S) déclaré comme coproduit, compté dans les bilans, exclu des indices de saturation ; remplacé par le transfert gaz-liquide en phase 6. (c) Calage multi-essais : objectif sur plusieurs configurations, paramètres partagés ou propres à un essai, une incertitude par type de grandeur partagée entre essais d'un même laboratoire (option par essai) ; plan d'architecture à valider avant code. (d) Catalyse par Cu : source à vérifier sur le texte primaire avant usage ; Cu dissous de l'essai numérisé (Fig. 10A de Hubau 2020, 1,0 à 1,65 mM), imposé dans le modèle comme une concentration interpolée dans le temps, sur le modèle de la biomasse imposée, sans composant Cu ni solide porteur ; domaine très en dessous des sources (Wermink et al. 2019 : 16 à 500 mM), avertissement de domaine obligatoire |
| 58 | Catalyse par le Cu et autres porteurs (22/11/2026) | (a) Terme additif `r = k_Cu · [Fe(II)] · [Cu]^n`, n = 1 (Huffman et Davidson 1956, seule mesure à Cu en trace, 30,5 °C), variante n = 0,28 (Mathews et Robins 1972, source secondaire). k_Cu calé, a priori log-normal centré sur 4·k9 = 7,6e-3 M⁻¹·s⁻¹ avec un écart-type d'une décade. Variantes G+Cu et J+Cu sans terme biotique ; pas de variante combinant Cu et biologie (deux termes d'oxydation non identifiables ensemble). Rapporter k_Cu calé rapporté à la valeur de Huffman et Davidson, et la forme des résidus sur Eh (biologie ∝ copies mesurées, Cu ∝ [Cu]·[Fe(II)]). Réserves : ordre 0 en O2, pas d'inhibition par Fe(III) (Wermink et al. 2019 rapportent un ordre apparent négatif), Cu de l'essai hors de tous les domaines publiés. (b) Autres porteurs de Co : un pseudo-solide unique acido-soluble, part de 0 à 44 mg/kg prise sur celle des FeS-alt (la somme des bornes égale déjà le Co non soluble au départ), constante calée ; testé seulement sur les deux meilleures variantes |
| 59 | Lecture de φ = 0 (22/11/2026) | Avec biologie, φ en butée à 0 : 30 à 70 mmol de soufre sortiraient en H2S (21 à 40 % du soufre sulfure du minerai, environ 13 à 25 ppm en moyenne dans l'air de sortie), sans réagir avec Fe(III). Hubau et al. 2020 supposent au contraire que le H2S de la pyrrhotite réduit le fer, ce qui produirait du S0, que les mesures n'admettent pas. Ce n'est pas une preuve d'erreur, mais le bassin « Co dans les FeS-alt » repose désormais sur une sortie de H2S non mesurée et contraire à l'hypothèse des auteurs. Le porteur du Co n'est pas identifiable sur l'essai abiotique ; les essais biotiques (Co libéré après la montée de Eh) doivent trancher. La conclusion sur l'oxydation de Fe(II) supplémentaire n'en dépend pas |
| 60 | Lecture de la consolidation de l'exemple 3 (22/11/2026, corrigée) | (a) Le critère d'information ne sépare pas G+bio (279,8), G+bio constant (278,9) et G+Cu (280,9) : écarts inférieurs à 2. La forme de Eh les distingue : le Cu manque la dernière semaine (−62 mV sur les jours 17 à 24), la biomasse constante dépasse la première (+46 mV sur les jours 0 à 7, contre +22 pour G+bio, −8 en dernière semaine). Les deux échecs disent la même chose : l'oxydation supplémentaire doit être faible au départ et plus forte ensuite. (b) La biomasse imposée de G+bio est une exponentielle passant par les deux seuls dosages (2,3e5 copies/mL à 14 jours, 5,7e5 à 24 jours), extrapolée sans mesure de 0 à 14 jours (6,5e4 copies/mL au départ). La partie qui la favorise, la première semaine, est donc la partie extrapolée. Hubau et al. 2020 décrivent ces copies comme « quite stable » et écrivent que, dans les essais sans nutriments, « no active biomass developed ». Autre lecture possible de la première semaine : une consommation de Fe(III) par le H2S des sulfures solubles dans l'acide, comme le supposent les auteurs, non représentée au niveau 1 du soufre réduit (décision 39). Formulation retenue : oxydation supplémentaire de Fe(II) nécessaire ; la forme du potentiel la demande faible au départ et plus forte ensuite ; la biomasse imposée le reproduit par une extrapolation non mesurée ; la catalyse par le Cu n'est pas exclue comme contribution. (c) Test décisif en 4c : activité spécifique par copie de gène calée sur les essais biotiques (environ 150 fois plus de copies à 14 jours) et appliquée à l'essai sans nutriments. (d) k_Cu calé (0,55 fois Huffman et Davidson pour G) est rapporté à la valeur à 30,5 °C, sans correction de température ni de pression d'O2 : rapport indicatif. (e) 0d : constante bornée en bas seulement (256 pour G+bio, intervalle jusqu'à la borne de 1000) ; 6 à 9 mg/kg (3 à 5 % du Co) libérés dans les premiers jours, en plus des 32,3 % en solution au premier point de l'essai (jour 0,08). Lecture : une fraction rapide qui continue de se dissoudre après le premier prélèvement ; pas d'identification d'un porteur. La comparaison avec la Fig. 5 (19 à 30 %, essais biotiques) ne s'applique pas : l'essai en eau acidifiée est déjà au-dessus. (f) La famille J reste 52 à 80 points d'AIC derrière la variante G à oxydation égale (37 avec l'enthalpie de la jarosite de wateq4f.dat). (g) G+bio avec 0d (264,2) devient la meilleure variante sans enthalpie non vérifiée. (h) 4c, fraction soluble initiale : paramètre propre à chaque essai, avec un a priori gaussien centré sur la valeur de la Fig. 5 de l'essai, écart-type de 10 % relatifs (incertitude sur la teneur), bornes larges (0 à 50 %) |
| 61 | Sources de l'activité par copie de gène pour la 4c (22/11/2026) | Vérifié sur Hubau et al. 2020 : les essais abiotiques avec nutriments (série 0Km, minerai d'origine et minerai autoclavé) atteignent 2,0e7 et 3,0e7 copies/mL à 14 jours, stables ensuite, avec Sb. thermosulfidooxidans B1 comme seule souche détectée, comme dans l'essai en eau acidifiée. Le N55 (55 °C) est dominé par B1 (plus de 90 % aux jours 1,8 et 7,8), avec 3,4e7 copies/mL à 14 jours. Ces essais à 55 °C, même souche et même réacteur, sont la base du test de la décision 60 (c) : l'activité par copie y est calée, puis appliquée à l'essai en eau acidifiée, sans correction de température. Les séries 0Km, écartées de l'exemple 3 par la décision 24 parce qu'une biomasse s'y est développée, entrent donc dans le calage multi-essais. Limite : les copies publiées sont peu nombreuses (une à deux dates par essai dans le texte). Inventaire complet des copies publiées (texte, figures, matériel supplémentaire) à faire au début du plan |
| 62 | Plan de la 4c, arbitrages (23/11/2026) | (a) Architecture `JointProblem` et interface commune acceptées ; T_ref = 328,15 K. (b) 3,4e7 copies/mL attribué au N55 de comparaison (Fig. 9 et 10, 120 L/h) par le contexte, non écrit explicitement. Fig. S2 (croissance microbienne des essais biotiques, matériel supplémentaire) : absente des dépôts ouverts consultés ; plan mené sans elle. (c) Régulateur continu (pH 1,7, acide seul), H gardé en observation, au lieu de l'acide imposé. Le pH était ajusté à la main lors du suivi quotidien : approximation documentée. (d) Fraction soluble initiale : pas d'a priori centré sur le premier point mesuré (la donnée compterait deux fois). 0Km (deux essais) et N55 de comparaison, même milieu 0Km : centre 19,2 % (Fig. 5, N55), écart-type 20 % relatifs. Eau acidifiée : bornes seules (0 à 50 %). (e) Activité par copie partagée seulement entre les essais à 55 °C (0Km ×2, N55 de comparaison, eau acidifiée). KCC et TW48 n'ont aucune copie publiée : biologie propre à chaque essai, deux paramètres libres (μ_max et activité, biomasse initiale fixée à une valeur nominale), pas d'Ea biologique. Correction du plan : le KCC est dominé par Sb. thermosulfidooxidans et la souche UN1, L. ferriphilum y est minoritaire. (f) Ea de la pyrite fixée à 83 kJ/mol (Bouffard 2006 ; 42 °C est juste sous le domaine 45-75 °C, à signaler). Ea de la gangue et du puits de Fe(III) partagées et calées ; si leur profil est plat, fixées à 0 avec sensibilité. (g) φ : le départ du H2S dépend du débit d'air. φ partagé entre essais de même débit (60 L/h : Fig. 3 ; 120 L/h : Fig. 9 et 10), pas entre débits. (h) Test décisif : troisième forme de biomasse de l'eau acidifiée remplacée par une interpolation linéaire 0 au jour 0, 2,3e5 au jour 14, 5,7e5 au jour 24. Si Monod-Pirt ne donne pas le plateau « stable » des 0Km après 14 jours, plafond logistique par essai accepté comme simplification documentée. (i) Point de Fig. 9 `H_abiotique_0Km_solide_sterilise` à t = 99,99 j : vérifié sur la figure, c'est t = 0 (25,5 mmol) ; corrigé dans le CSV du dépôt avec une note. (j) Exemple 5 (Mäkinen) en campagne séparée, même architecture ; régulation à deux bornes et Na+ à ajouter ; hors domaine de B-dot, comparaison à lire avec l'avertissement |
| 63 | Matériel supplémentaire de Hubau 2020 (23/11/2026) | (a) Fig. S2 numérisée : biomasse en cellules/mL (comptage microscopique), KCC, TW48 et N55 de la Fig. 3, 9 points chacun de 0 à 14 jours, environ 5e8 cellules/mL au départ dans les trois essais. Révise 62 (e) : KCC et TW48 ont une biomasse observée ; activité par cellule propre à chaque essai ; Ea biologique toujours confondue avec le consortium, non calée. (b) Cellules et copies ne sont pas convertibles : N55 de la Fig. 3 environ 3,8e9 cellules/mL au jour 14 (liquide), N55 de comparaison 3,4e7 copies/mL (pulpe), autres méthodes et autre débit d'air. Deux unités de biomasse, deux familles d'activité ; le test décisif reste en copies. (c) Fig. S1 : triplicat N55 à 55 °C sur 11 jours avec écarts-types ; source de l'erreur de répétabilité, à numériser plus tard pour contrôler les incertitudes calées. (d) FeS-alt : Hubau et al. les définissent comme un mélange de soufre élémentaire, de sulfures et de sulfates (mélantérite, coquimbite, schwertmannite, copiapite) ; l'EMPA (tableau S1, 10 grains) les donne surtout comme oxyhydroxysulfates de fer (S total 0,7 à 6,0 %, Fe 36 à 58 %, Co 0,05 à 0,08 %). Le bilan chimique du soufre (S= 26,1 g/kg ± 14 %, moins environ 15,8 g/kg dans les autres sulfures de la QEMSCAN aux stoechiométries idéales) laisse 6,6 à 14 g/kg de soufre sulfure à placer dans les FeS-alt, soit 5,5 à 11,7 % de leur masse, plus que le soufre total de presque tous les grains analysés. Les deux sources ne concordent pas. (e) Variante à tester sur l'exemple 3 avant l'étape 3 de la 4c : FeS-alt à deux pools. Pool oxydé (schwertmannite de Thermoddem, Majzlan et al. 2004) porteur du Co, dissolution acide qui libère Fe(III), sulfate et Co ; pool réduit sans Co, dimensionné par le bilan S=. Questions : la source de Fe(III) réduit-elle l'oxydation supplémentaire exigée (décisions 50 et 60) ; φ reste-t-il en butée à 0 ; le porteur du Co devient-il identifiable |
| 64 | Étape 1 de la 4c et pools des FeS-alt (23/11/2026) | (a) Interface commune `AbstractCalibrationProblem`, `JointProblem` et format de campagne (`per_trial`, `trial:`, `sd_relative`) validés. (b) Groupes d'incertitude : correspondance explicite série → groupe dans le fichier de campagne, plutôt qu'une déduction par le nom ; erreur au chargement si un groupe mélange des unités ou des opérateurs différents. Biomasse en cellules et en copies : deux groupes distincts, résidus en log10. Un groupe de moins de 10 points garde une incertitude fixée (copies : 0,3 en log10), sans estimation par vraisemblance concentrée, instable avec si peu de points. (c) État actuel de l'exemple 3 (rapporté) : FeS-alt modélisés comme sulfure seul, 6,1 g sur les 25,6 g de la QEMSCAN, 69,5 mmol de soufre réduit pris comme résidu du bilan S= ; partie oxydée absente ; 43,8 mmol de Fe soluble initial en Fe(II), cohérent avec le premier Eh (rapport Fe(III)/Fe(II) de 0,08) ; pyrrhotite, sphalérite et chalcopyrite non modélisées (17,2 mmol de S=) ; S0 initial du minerai (environ 55 mmol) absent. (d) Schwertmannite de Thermoddem vérifiée : Fe8O8(OH)6SO4·8H2O, 917 g/mol, log K = 8,98 constant en température (ΔH absent), réaction avec 22 H+. Pool oxydé = masse QEMSCAN moins pool réduit, environ 19,5 g, soit environ 170 mmol de Fe(III). Borne du Co recalculée sur la masse du pool oxydé (0,08 % au plus, environ 73 mg/kg de minerai) ; loi acide en a(H+)^n, n = 1 fixé, sensibilité à 0,5. (e) S0 initial du minerai : sans effet dans l'exemple 3 (S0 inerte sans biologie), mais à inclure dans les essais biotiques de la 4c, où il est un substrat des oxydants du soufre et une source d'acide. (f) Les tests ne réécrivent plus de fichiers versionnés : sorties des exemples dans un répertoire temporaire pendant la suite (g) Pool oxydé (validé le 23/11) : dissolution sans terme d'affinité (indice de saturation très négatif à pH 1,7, log K sans dépendance en T non utilisé), donc irréversible ; Co²⁺ substitué à Fe³⁺ avec un H+ de plus dans le solide. Bilan du Fe à rapporter : Fe libéré par chaque solide et Fe retiré par le puits ; si le pool oxydé et le puits font tous deux circuler beaucoup plus de Fe que le Fe dissous mesuré (rendement de 17,9 % à 24 jours), le cycle n'est pas identifiable et doit être signalé |
| 65 | Résultat de la 2b et réconciliation minéralogique (23/11/2026) | (a) Deux pools des FeS-alt : résultat négatif, à garder dans la doc. Le pool oxydé libère son Fe(III) tôt, alors que le potentiel le demande tard (−84 mV sur les jours 17 à 24) ; il se dissout à 95-100 % et le puits retire 207 à 240 mmol de Fe, un cycle schwertmannite → goethite non identifiable. Il n'explique pas la montée de Eh ; la conclusion des décisions 50 et 60 tient. La 4c repart d'un pool avec les porteurs rapides. (b) Cycle déjà présent à un pool : le puits retire 97 mmol, 4,6 fois le Fe dissous final ; aucun précipité de Fe(III) n'est mesuré dans l'essai. À écrire dans les limites. (c) Borne inférieure indépendante de la minéralogie, à calculer : le Fe dissous mesuré baisse au cours de l'essai, et Fe(II) ne précipite pas à pH 1,7 ; la baisse, corrigée des prélèvements et du Fe(III) initial, donne une quantité minimale de Fe(II) oxydé, à comparer à l'oxydation non catalysée par O2 sur 24 jours. (d) Fe des minéraux : la QEMSCAN aux formules idéales donne 368 mmol de Fe sans le pool oxydé (538 avec) pour 288 mmol dans l'analyse chimique (75,3 g/kg ± 0,5 %). Avant l'étape 3 : réconciliation des masses minérales par moindres carrés pondérés, inconnues = masses des minéraux (positives), a priori = QEMSCAN avec 30 % relatifs (hypothèse, l'incertitude de la QEMSCAN n'est pas publiée), équations = éléments du tableau 1 avec leurs incertitudes (Fe, S en sulfate, sulfure et S0, K, Ca, Mg, Zn, Cu, Ni, Co), compositions idéales sauf FeS-alt et Fe-Ox/CO3 (moyennes EMPA). Outil générique du paquet, sorties : masses réconciliées, écarts à la QEMSCAN, résidus par élément. Puis recalage de G+bio + porteurs rapides seul, pour vérifier que les conclusions de l'exemple 3 tiennent. (e) Rendement en Fe de 17,9 % (Fig. 11) contre 9 % dans le liquide : les rendements à 14 jours de la Fig. 5 sont calculés sur les résidus (légende) ; la Fig. 11 suit probablement la même méthode, non précisée. Un rendement sur résidu dépend de la masse du résidu, du lavage à pH 1,7 (qui dissout les sels et les précipités frais) et des prélèvements. Il n'est pas utilisé comme observation du Fe ; le Fe du liquide reste l'observation. Le rendement en S2- de la Fig. 11 est de même nature, à garder avec cette réserve. (f) Rendement de croissance Y : aucune valeur vérifiée en cellules par mole de Fe dans les sources du projet (les valeurs d'Ojumu sont par mole de carbone). Laissé libre, bornes larges ; la Fig. S2 le contraint dans les essais de la Fig. 3 |
| 66 | Réconciliation minéralogique, choix (23/11/2026) | (a) Moyennes du tableau S1 de Hubau 2020 (b.d. compté 0), en % massique. FeS-alt, 10 grains de type schwertmannite (le grain 6, pentlandite altérée, exclu) : S 2,94 ; Fe 44,4 ; Cu 0,056 ; Co 0,054 (0,05 à 0,08, 8 grains détectés sur 10) ; Zn 0,26 ; Ni 0,091 ; Mn 0,14. Fe-Ox/CO3, 6 grains : S 0,81 ; Fe 49,5 ; Cu 0,005 ; Co 0,067 ; Zn 0,38 ; Ni 0,010 ; Mn 0,15. Totaux EMPA de 37 à 59 % : le reste (O, H, eau) n'est pas dosé. Co de la pyrite : plage seule (0,09 à 1,27 %), pas de moyenne publiée. (b) Soufre de la partie EMPA des FeS-alt compté en sulfate ; soufre réduit porté par une phase FeS libre, S0 par une phase libre, conformément à la définition des FeS-alt par Hubau et al. (mélange de S0, de sulfures et de sulfates). Version retenue : avec les deux phases libres. (c) Équations : éléments majeurs seulement (Fe, S en sulfate, sulfure et S0, K, Ca, Mg, Na). Co, Ni, Zn et Cu exclus : une part est en sels solubles absents de la QEMSCAN, et la teneur en Co de la pyrite n'est connue qu'à un ordre de grandeur près ; ils restent traités par le calage et les fractions solubles initiales. (d) Incertitude de chaque équation = incertitude analytique combinée à un plancher de composition de 5 % relatifs (les compositions idéales sont des approximations) ; a priori de 30 % relatifs sur les masses maintenu. (e) Conséquences à reporter dans l'exemple 3 : la borne du Co des FeS-alt devient 0,08 % de la masse réconciliée de la classe FeS-alt (partie EMPA + FeS libre), de l'ordre de 50 mg/kg au lieu de 96 ; le pool réduit et la pyrite baissent. Recalage de G+bio + porteurs rapides avec ces masses ; rapporter AIC, porteur du Co, φ, oxydation supplémentaire et bilan du Fe. (f) Borne d'oxydation indépendante de la minéralogie (65 c) acceptée : sur les seuls totaux, 15,8 mmol au moins, au-delà de la loi sans facteur d'acidité ; avec le potentiel (Nernst, potentiel formel calé sur le premier point), 31,6 mmol sur les jours 7,5 à 16,5, soit 4,2 mg/L/h, trois fois la loi au facteur 20. Ajouter la sensibilité à une dérive de ± 10 mV du potentiel formel |
| 67 | Exemple 3 avec la minéralogie réconciliée (23/11/2026) | (a) Masses réconciliées adoptées comme base de l'exemple 3 et de la 4c (même minerai) : tous les éléments majeurs ferment à moins de 1,2 σ ; la partie EMPA des FeS-alt baisse de 71 %, au-delà de l'a priori, ce qui signale que la masse QEMSCAN de cette classe n'est pas compatible avec le Fe dosé (à écrire comme constat, conditionné aux 10 grains EMPA et aux compositions idéales). (b) G+bio réconcilié : AIC 270,7 contre 279,8, même nombre de paramètres ; optimum unique (trois départs à 244,7) ; oxydation supplémentaire maintenue (4,1 à 22 mg/L/h) ; facteur d'acidité en butée à 20 ; Co porté surtout par la pyrite (101 mg/kg, dissoute à 45 %), FeS-alt 17 mg/kg (13,5 à 21,2) ; φ = 0, 23,6 mmol de H2S (environ 10 ppm en moyenne dans l'air de sortie). (c) Réserve : 45 % de pyrite dissoute dans un essai abiotique va contre la lecture de Hubau et al. (« acid insoluble minerals such as pyrite, which cannot be leached rapidly without microbial Fe-oxidizing activity »). En sens inverse, le rendement en S2- de la Fig. 11 (80,9 %, sur résidu) demanderait plus de 75 % de la pyrite réconciliée si on le prenait tel quel. Contrôle a posteriori à rapporter, sans calage : fraction de soufre sulfure dissous par le modèle à 24 jours face aux 80,9 %, et S0 formé face aux 11,3 mmol mesurés. (d) Formulation du porteur du Co dans la doc : avec la minéralogie réconciliée, le Co de l'essai abiotique est porté surtout par la pyrite ; résultat conditionné à la réconciliation et à une dissolution de la pyrite que les auteurs jugent peu probable sans activité microbienne. Les essais biotiques de la 4c restent le test. (e) Porteurs rapides pris sur la pyrite, part des FeS-alt fixée à sa valeur calée : accepté |
| 68 | Porteurs rapides avec les masses réconciliées, choix pour la 4c (24/11/2026) | (a) G+bio + porteurs rapides réconcilié : AIC 266,6 contre 264,2 avec les masses QEMSCAN ; sans porteurs, 270,7 contre 279,8. Les données ne départagent pas les deux jeux de masses une fois les porteurs ajoutés. Les masses réconciliées sont retenues pour une raison indépendante du calage : elles ferment le Fe et le soufre dosés. Le porteur du Co (pyrite) en dépend : à écrire comme conditionnel à la réconciliation. (b) Co de la pyrite calé : 91 mg/kg de minerai pour 28,8 g/kg de pyrite, soit environ 0,32 % de Co dans la pyrite, dans la plage EMPA (0,09 à 1,27 %). (c) Départs dispersés avec porteurs (244,3 / 238,6 / 297,0) : multistart à porter à 10 départs au moins ; profil de la part du Co des FeS-alt (0 à 35,5 mg/kg) en présence des porteurs, puisqu'elle a été fixée depuis le calage sans porteurs. (d) Contrôles a posteriori de 67 (c) à rapporter. Estimation à partir du bilan rapporté : environ 20 mmol de pyrite dissoute, donc environ 14 mmol de S0 avec β = 0,64, pour 11,3 mesurés ; environ 190 mmol de Fe(III) consommés par la pyrite ; soufre sulfure dissous de l'ordre de 45 % du S= réconcilié, contre 80,9 % (Fig. 11, sur résidu). (e) 4c : masses réconciliées pour la pyrite, le pool réduit, la jarosite, les Fe-Ox et le gypse (+22 %, le sulfate est mesuré dans le N55). Silicates et gangue non reportés : leurs écarts viennent des compositions idéales imposées à Ca et Mg ; la gangue reste un terme agrégé calé. (f) Autres variantes de l'exemple 3 (G, J, Cu, deux pools) : laissées sur les masses QEMSCAN, avec une note dans le README ; pas de recalcul |
| 69 | Multistart, profil du Co et test décisif (25/11/2026) | (a) Calage en une étape validé : plusieurs paramètres peuvent viser le même nombre du YAML (somme des contributions) ; le Co de la pyrite est le reste après FeS-alt et porteurs rapides, avec contrôle qu'il reste positif sur tout le domaine des bornes. Remplace 67 (e). (b) Résultat : 9 départs sur 11 à moins de 3,1 points ; activité par copie stable (2,4e-11 à 2,5e-11) ; part du Co des FeS-alt bornée en bas seulement (entre 5 et 10 mg/kg jusqu'à 35,5) ; deux familles pour le facteur d'acidité (3,4 à 7,2, ou 20 en butée). (c) La pyrite absorbe 70 à 85 % du Fe(II) oxydé dans le modèle (186 à 221 mmol de Fe(III) sur 269 à 310 oxydées). L'ampleur du terme biologique (environ 256 mmol) découle du choix de la pyrite comme porteur du Co ; les mesures seules n'exigent que la borne (au moins 39 mmol sur l'essai, environ 4 mg/L/h en deuxième semaine). À écrire dans le README. (d) Test décisif de l'étape 3 rapporté avec deux références, plutôt qu'en fixant le Co de la pyrite : q_modèle (activité par copie calée sur l'eau acidifiée) et q_min (activité par copie qui fournit tout juste la borne indépendante de la minéralogie, avec les copies interpolées). Lecture : q* des essais biotiques × copies de l'eau acidifiée sous q_min → la biologie n'explique pas même le minimum ; au-dessus de q_modèle → elle explique tout le besoin du modèle ; entre les deux → réponse dépendante du porteur du Co. (e) S0 formé mesuré à 11,3 ± 10 mmol (différence de deux teneurs à ± 13 % sur résidu) : φ n'est contraint qu'à environ 2 σ (φ = 1 donnerait environ 36 mmol de S0). La tension de la décision 59 est à écrire avec cette faiblesse. (f) Essais biotiques : part du Co des FeS-alt libre entre 0 et 35,5 mg/kg, partagée entre essais de Hubau (56 c) |
| 70 | Étape A : identifiabilité de l'activité par copie (25/11/2026) | (a) Constat : q* non identifiable (au moins 2,4e-12 à 9,0e-12 mol Fe(II)/copie/j), le long d'une vallée taux de croissance / biomasse initiale ; elle contient les trois q_min. Le meilleur point de la vallée a μ_max de 3 à 3,8 /j. Or la Fig. S2 (N55 de la Fig. 3, même consortium, 55 °C) montre une croissance nette de 0,67 /j au plus (premier jour) et d'environ 0,15 /j sur 14 jours (facteur 8,0). (b) Retard de croissance : ajouter à l'étape A le N55 de la Fig. 3 avec la biomasse de la Fig. S2 (9 points, en cellules). μ_max et K_s sont sans unité de biomasse : partagés entre essais en cellules et en copies ; activité q et rendement Y propres à chaque unité. Biomasse initiale : mesurée pour le N55 de la Fig. 3 (4,66e8 cellules/mL) ; a priori en log pour le N55 de comparaison, centré sur 3,4e7 / 8,0 ≈ 4,2e6 copies/mL (facteur de croissance de la Fig. S2, sans conversion cellules-copies), écart-type 0,5 décade ; libre pour les 0Km, borne basse 1e-3 copie, documentée comme date d'apparition (minerai autoclavé stérile au départ, contamination possible selon les auteurs). Pas de paramètre de latence. A priori en échelle log à ajouter au paquet. (c) K_s libre et partagé. q_min, calculé à saturation, ne dépend pas de K_s ; q_modèle est recalé à l'étape B avec K_s* fixé. (d) Avant l'étape B : fraction Fe(III) du Fe soluble initial propre à chaque essai, contrainte par le premier Eh ; mortalité k_d partagée si le palier de la Fig. S2 la demande. Reportés à l'étape 4 et documentés : second puits de Fe, granulométrie de la pyrite (Co final trop haut, épuisement vers J20), jarosite d'ammonium et phosphates de fer. (e) Méthode : profils par continuation depuis les deux extrémités, meilleure valeur des deux retenue ; multistart sur des bornes resserrées (± 1 décade autour de l'optimum), 6 départs au moins. (f) Co des FeS-alt en butée haute (35,5 mg/kg) dans les essais biotiques : à surveiller ; peut signaler une masse réconciliée des FeS-alt trop basse ou un autre porteur précoce |
| 71 | Étape A révisée : q* et passage à l'étape B (27/11/2026) | (a) q* = 1,46e-12 mol Fe(II)/copie/j (profil à 95 % : environ 9e-13 à 2,3e-12, points majorants), μ_max = 0,41 /j, K_s = 2,0e-4 mol/kg ; vallée fermée par la Fig. S2 et l'a priori sur l'inoculum. Selon le critère écrit avant le calcul : q* sous les trois q_min. Ordre de grandeur : à q*, la biomasse mesurée de l'eau acidifiée fournit environ 0,8 mg/L/h au jour 14 (2,3e5 copies/mL) et 2 mg/L/h au jour 24 (5,7e5), contre au moins 4,2 mg/L/h exigés en deuxième semaine. Conclusion conditionnelle au modèle (écarts de structure importants : acide, Fe, palier de Eh des N55). (b) k_d hors modèle (1 /j en butée, agit comme un seuil de Fe(II), pas comme une mortalité) ; le gain qu'il apporte sur Eh (environ 70 points) est noté comme défaut de structure (palier de potentiel), à traiter à l'étape 4. (c) Incertitude des cellules : 0,3 log10 maintenu à l'étape A (erreur de modèle comprise, 9 points) ; sensibilité à 0,15 sur q* et μ_max ; estimée par vraisemblance concentrée à l'étape 4 avec KCC et TW48 (27 points). (d) Acide : définition identique pour la Fig. 3 et la Fig. 9 (méthodes de Hubau : consommation calculée depuis le pH initial du milieu, ajouts d'acide et suivi du pH, eau ajoutée contre l'évaporation). L'écart d'un facteur 1,8 entre les deux N55 est donc une différence entre essais. H, Fe et Co du N55 de la Fig. 3 dans des groupes d'incertitude propres à cet essai, pour ne pas gonfler les incertitudes partagées. Latence des N55 : documentée, étape 4. (e) Profil de q_copy resserré et convergé entre 1,8e-12 et 3,1e-12 avant de conclure, surtout pour la forme constante (marge d'un facteur 1,35). (f) Étape B, deux parties : (1) eau acidifiée avec la biologie fixée à (q*, μ_max*, K_s*), trois formes de biomasse, écart d'objectif au meilleur ajustement libre ; (2) même chose avec en plus le terme de catalyse par le Cu libre. La biologie étant fixée par les essais biotiques, Cu et biologie deviennent identifiables ensemble (levée de la réserve de 58 a). Rapporter k_Cu calé face à Huffman et Davidson, et les résidus de Eh par semaine |
| 72 | Étape A convergée, étape B, derniers tests sur l'exemple 3 (28/11/2026) | (a) Étape A recalée avec les groupes propres à la Fig. 3 : q* = 1,47e-12 mol Fe(II)/copie/j, μ_max 0,42 /j, K_s 2,1e-4. Profil convergé : à q_min de la forme constante (3,1e-12), l'objectif n'est qu'à 2,94 du minimum (seuil 3,84), donc cette valeur est dans l'intervalle de q* ; borne haute estimée vers 3,5e-12, non calculée. q* n'est tenu que par trois comptages au jour 14 et l'a priori d'inoculum. Profil à prolonger jusqu'à 8,8e-12. (b) Forme « biomasse constante » gardée comme borne haute non mesurée : 5,7e5 copies/mL dès le jour 0, pour 2,3e5 mesurées au jour 14 (écart de 0,4 log10 pour une incertitude de 0,3). « La biologie n'explique pas le minimum » vaut pour les formes exponentielle et linéaire, pas pour la constante. Pour aucune forme elle n'explique l'oxydation qu'exige un Co porté par la pyrite. (c) Étape B (1), biologie fixée à (q*, K_s*) : résidus de Eh de −73 à −88 mV en semaines 3 et 4 ; pyrite dissoute à 6-8 %, autres porteurs en butée haute (44 mg/kg). L'objectif bouge peu parce que le calage échange le potentiel contre le fer (incertitudes estimées) : la lecture se fait sur les résidus par semaine. (d) Étape B (2), q* + Cu : AIC 236, 32 points sous la référence (268,4) ; k_Cu à 0,44-0,47 fois Huffman et Davidson, identique pour les trois formes de biomasse ; résidus de Eh +46, +11, −50, −62 mV. Le Cu fournit la quantité d'oxydation, pas son calendrier. (e) Constat de structure : aucun calage n'ajuste à la fois Eh et Fe (Eh à 19 mV avec Fe à 100 mg/L ; Fe à 26-34 mg/L avec Eh à 45-47 mV). Hypothèse : le puits de Fe(III) cinétique (goethite, toujours très sursaturée à pH 1,7) retire Fe(III) sans limite ; le modèle ne peut pas garder du Fe(III) dissous en fin d'essai. (f) Deux derniers tests sur l'exemple 3, base q* + Cu. Diagnostic préalable sans calage : indices de saturation de la schwertmannite et de la jarosite le long des trajectoires. T1 : puits limité par une solubilité (schwertmannite de Thermoddem, terme d'affinité, log K effectif calé avec a priori centré sur 8,98, pas de ΔH) ; estimation à la main, à vérifier : saturation vers 8 mM de Fe(III) à pH 1,7, pour 13,6 mM de Fe dissous mesurés en fin d'essai. T2 : soufre de la voie acide qui réduit Fe(III) (hypothèse ii de Hubau et al.) à la place de la sortie en H2S ; avec le pool réduit réconcilié (23,6 mmol), le S0 formé resterait à environ 1,5 σ de la mesure. Critère écrit avant calcul : résidus de Eh des semaines 3 et 4 dans ± 25 mV, Fe à 40 mg/L au plus, AIC non dégradé. Après ces tests, l'exemple 3 est rédigé en l'état et l'étape 4 commence. (g) Porteur du Co : il dépend de l'oxydation retenue (pyrite si l'oxydation est forte, porteurs rapides à q*). Révise 67 (d) : non identifiable tant que l'oxydant n'est pas établi |
| 73 | Clôture de l'exemple 3 (29/11/2026) | (a) Profil de q_copy convergé jusqu'à 8,8e-12 : intervalle de q* borné en haut à 3,6e-12. q_min de la forme constante (3,1e-12) est dans l'intervalle ; ceux des formes exponentielle et linéaire (8,6e-12 et 8,9e-12) sont à 19,3 du minimum, cinq fois le seuil. Avec l'activité par copie des essais biotiques, la biomasse mesurée ne fournit pas l'oxydation minimale pour ces deux formes ; pour la forme constante, borne haute non mesurée, ce n'est pas exclu. (b) Correction de 72 (e) et (f) : l'estimation à la main d'une saturation de la schwertmannite vers 8 mM de Fe(III) était fausse de plus de deux ordres de grandeur (indice de −10 à −16 le long des trajectoires ; l'activité de Fe3+ ne vaut que 1,4e-3 fois le Fe(III) dissous). Le puits goethite n'est pas sans limite : il est déjà limité par une solubilité, vers 1,1 à 1,5 mmol/kg de Fe(III), et la solution n'est sursaturée que de 2,5 à 14 fois. La jarosite du minerai est à l'équilibre (indice −0,22). (c) T1 (puits schwertmannite à log K calé) et T2 (H2S réduisant Fe(III)) : négatifs. Le potentiel des semaines 3 et 4 reste hors de ± 25 mV (−36 et −47 mV au mieux) ; T1 demande un log K à 8 écarts-types de Thermoddem ; T2 revient à 0 ; T1 + T2 ajuste un peu mieux hors a priori mais place le S0 à 2,8 σ. Le défaut des semaines 3 et 4 n'est ni dans le puits de fer ni dans le devenir du soufre. (d) Conclusions de l'exemple 3, à rédiger en l'état : (1) une oxydation de Fe(II) au-delà de l'O2 non catalysé est nécessaire, au moins 39 mmol sur l'essai et 4,2 mg/L/h en deuxième semaine, sans hypothèse sur les minéraux ; (2) la biomasse mesurée, à l'activité des essais biotiques, ne la fournit pas pour deux formes sur trois ; (3) la catalyse par le Cu, à 0,47-0,70 fois Huffman et Davidson, en donne la quantité et le meilleur AIC (236), mais pas le calendrier : les mesures demandent une accélération après le jour 14 qu'aucune variante ne reproduit ; (4) aucun calage n'ajuste à la fois Eh et Fe ; (5) le porteur du Co n'est pas identifiable tant que l'oxydant ne l'est pas ; (6) la sortie de H2S reste une indication faible ; (7) le puits de Fe(III) fait circuler environ 4 fois le Fe dissous final sans précipité mesuré. Pistes non testées, à citer sans les développer : loi du Cu d'une autre forme, croissance de la biomasse au-delà des comptages, cinétique du puits. (e) Variante de référence exécutée par l'exemple : q* + Cu, biomasse exponentielle (paramètres rattachés à des données indépendantes), avec son défaut documenté. (f) Organisation : PR de la branche phase-4c maintenant (calage conjoint, réconciliation minéralogique, exemples 3 et 4 jusqu'à l'étape B), puis étape 4 (KCC, TW48, énergies d'activation) et exemple 5 sur une nouvelle branche. Étape 4 bornée : un calage conjoint documenté avec ses défauts, sans nouvelle série de tests de structure |
| 74 | Plan de l'étape 4 : KCC et TW48 (29/11/2026) | (a) Périmètre : campagne séparée avec KCC (42 °C) et TW48 (48 °C) seuls ; paramètres partagés de l'étape A fixés à leurs valeurs à 55 °C (T_ref = 328,15 K). Conséquence à écrire : les incertitudes de l'étape A ne sont pas propagées. q* et la variante de référence de l'exemple 3 ne bougent pas. (b) Énergies d'activation. Pyrite : 83 kJ/mol fixée (Bouffard 2006, 42 °C sous le domaine). Loi de l'O2 : la valeur de 62,1 kJ/mol proposée n'est pas dans la spec et n'a pas été vérifiée ici ; source, équation et page à citer dans la configuration avant usage. Gangue, puits de Fe(III) et voie acide des FeS-alt (prévue par la décision 55) : calées, partagées, bornes 0 à 100 kJ/mol ; profil plat → fixée à 0 avec sensibilité. Porteurs rapides : 0. Oxydation du soufre : vitesse propre à chaque essai, donc sans Ea. (c) Biologie propre à chaque essai (consortiums différents) : μ_max, activité par cellule, K_s (bornes d'une décade autour de 2,1e-4), vitesse sur le soufre, et mortalité k_d bornée à [0 ; 0,2] /j. La borne vient des comptages de la Fig. S2, qui baissent après le jour 8 d'environ 0,06 /j (KCC) et 0,09 /j (TW48). Révise 71 (b) pour ces deux essais seulement ; pas d'Ea biologique. (d) État initial propre à chaque essai : fractions solubles avec l'a priori de la Fig. 5 (décision 60 h), part ferrique libre, biomasse initiale au comptage de t = 0 (points superposés sur la figure, lecture moins sûre). (e) Contrôle de robustesse à la place de tests de structure : les Ea calées sur KCC seul, puis sur TW48 seul. Si elles concordent, elles sont crédibles ; sinon l'effet du consortium est confondu avec celui de la température, à écrire. (f) Contrôles a posteriori, sans calage : rendements à 14 jours de la Fig. 5 (sur résidus), K et P retirés de la solution (Fig. 7). Potentiel : Nernst, Yue tracé pour information. (g) Branche `phase-4c-step4`. Défauts documentés et non traités : latence, palier du potentiel, puits de fer unique, taille de particule unique |
| 75 | Étape 4, premier calage et révision (29/11/2026) | (a) Ea de la loi de l'O2 vérifiée sur l'article : Wermink et Versteeg 2017, partie 2 (Ind. Eng. Chem. Res. 56, 3789-3796), éq. 8, 62,1 kJ/mol, domaine 50 à 90 °C et Fe(II) de 0,13 à 1,0 mol/L ; les essais à 42 et 48 °C sont sous ce domaine. Sans poids ici : moins de 0,5 mmol oxydé par O2 en 14 jours. (b) Premier calage conjoint (522,0) : les trois Ea en butée (gangue 0, voie acide 0, puits 100 kJ/mol), k_d en butée à 0,2 /j, vitesse sur le soufre à zéro. Fer dissous de KCC 2 à 3 fois trop bas (682 contre 2 294 mg/L au jour 6) : la jarosite du modèle retire 99 % du K et environ 49 mmol de Fe, soit à peu près l'écart observé. Ces Ea ne mesurent pas un effet de température : elles ne sont pas rapportées comme résultats. (c) Acide de KCC au départ : relu sur la Fig. 3. Le point à 0 est un marqueur à l'origine des axes, probablement le départ commun des trois séries avant l'ajout du solide ; le premier point propre à KCC est caché dans l'amas vers 0,45 à 0,5 mol/kg. Cas de base : 0,47 (statut attribution incertaine) ; 0 en sensibilité. (d) Calage révisé avec des mesures publiées non encore utilisées, une valeur par essai à 14 jours, incertitude fixée : K retiré du liquide (Fig. 7 : 70,4 % à 42 °C, 95,0 % à 48 °C, 97,4 % à 55 °C) ; S0 oxydé (Fig. 5 : 41,0 ; 45,0 ; 45,6 %). La croissance de la jarosite reçoit une Ea calée avec un a priori centré sur 87 kJ/mol (Dutrizac 2010, jarosites NH4 et Na sur germe, 70 à 100 °C, valeur relevée sur le résumé de l'article, à vérifier sur le texte). Contrôle à 55 °C : K retiré simulé du N55 de la Fig. 3 face à 97,4 %. (e) Ea de la gangue : fixée à partir des rendements à 14 jours de Mg et Al (Fig. 7), qui croissent avec la température (Mg 18,8 ; 24,4 ; 28,3 % ; Al 22,0 ; 26,5 ; 28,5 %). Estimation à la main entre 42 et 55 °C : 17 à 27 kJ/mol, à refaire par régression sur les trois températures ; sensibilité à 0 et 40. (f) Ea de la voie acide et du puits : calées ; règle du profil plat inchangée. Pas de profils sur des Ea en butée. Une seule itération de révision, puis documentation en l'état |
| 76 | Étape 4, résultat et clôture (30/11/2026) | (a) Résultat retenu : énergie d'activation de la croissance de la jarosite, 104 kJ/mol [87 ; 121], calée sur le K retiré à 14 jours et le fer ; profil borné des deux côtés ; même valeur sur KCC seul (105) et TW48 seul (98) ; insensible à l'Ea de la gangue (103 à 104,5) et au départ de la courbe d'acide. Cohérente avec Dutrizac (87 kJ/mol en 2010, 106 en 1996, valeurs relevées sur les résumés, 70 à 100 °C). Réserves : a priori 87 ± 20 inclus dans le calage (valeur sans a priori à rapporter), extrapolation sous le domaine publié. (b) Corrigé par la révision : K retiré (66,6 et 92,1 % simulés pour 70,4 et 95,0) et S0 oxydé (37,8 et 38,5 % pour 41,0 et 45,0). (c) Correction de 75 (b) : la jarosite n'explique pas l'écart sur le fer. Le fer dissous reste 750 à 830 mg/L sous la mesure et l'écart naît dans les trois premiers jours (KCC : 1 070 → 2 033 mg/L mesurés, 1 036 → 1 085 simulés) ; l'acide reste 0,33 à 0,48 mol/kg trop bas. Le même déficit existe à 55 °C sur le N55 de la Fig. 3 (fer 653 mg/L, acide 0,44 mol/kg). (d) Ea du puits et de la voie acide : non identifiées (butées, et le puits saute d'une butée à l'autre le long du profil de la jarosite). Fixées à 0 dans le calage stocké, sensibilité à 100 pour le puits ; elles ne sont pas des résultats. Ea de la gangue : 22 kJ/mol d'après Mg et Al (régression : 26,9 ± 5,2 et 17,0 ± 4,9) ; l'acide mesuré en préférerait 0, autre signe du déficit d'acide de début d'essai. (e) Limite de fond, à écrire : la série de la Fig. 3 (60 L/h) libère plus de fer et consomme plus d'acide en début d'essai que le modèle calé sur la série des Fig. 9 et 10 (120 L/h). Les deux essais N55, même inoculum et même température, diffèrent déjà d'un facteur 1,8 sur l'acide : un modèle à paramètres partagés ne peut pas ajuster les deux séries. Piste non testée, à chiffrer sans calage : le rapport entre l'acide et le fer manquants des premiers jours (estimation à la main : environ 2,6 H+ par Fe, proche de la dissolution d'un oxyhydroxysulfate ferrique, 2,75 pour la schwertmannite). (f) k_d : la borne de 0,2 /j confondait taux net et taux brut (la baisse nette observée de 0,06 à 0,09 /j vaut k_d moins la croissance). Les données en demandent au moins 0,2 ; borne gardée, défaut documenté (cellules simulées encore en croissance après le jour 8). (g) Étape A non rouverte. Une sensibilité seulement : étape A recalée avec le S0 oxydé du N55 de la Fig. 3 (45,6 %) en observation, pour mesurer le déplacement de q*, K_s et de la gangue ; le calage stocké ne change pas si q* reste dans son intervalle (9e-13 à 3,6e-12). (h) Choix validés : incertitudes de 5 points (K retiré) et 11 points (S0 oxydé), écart-type de 20 kJ/mol sur l'a priori, option `offset` de l'opérateur de concentration totale. Les sources sont citées par référence et DOI, sans paramètre de suivi dans les liens. Ensuite : PR de l'étape 4, puis exemple 5 |
| 77 | Étape 4, valeurs finales (30/11/2026) | (a) Révise 76 (a) : l'Ea de la jarosite dépend de l'hypothèse faite sur le puits de Fe(III). Calage stocké (Ea du puits et de la voie acide à 0) : 86,9 kJ/mol [69 ; 105] ; avec le puits à 100 : 103,2 [87 ; 120]. Résultat rapporté comme la plage 87 à 104 kJ/mol. L'a priori ne la fixe pas (87,0 et 105,5 sans lui). La plage recouvre les valeurs de Dutrizac (87 et 106). (b) Fixer l'Ea du puits à 0 coûte 13,7 sur l'objectif, par le fer : dans ce modèle les données préfèrent 100. La valeur n'est pas retenue comme résultat, parce qu'elle compense le déficit de fer du début d'essai ; « non identifiée » est remplacé par « non interprétable ». (c) Sensibilité de l'étape A avec le S0 oxydé du N55 de la Fig. 3 : q* inchangé (1,47e-12), K_s et gangue inchangés, vitesse sur le soufre 5,0e-16 mol S/cellule/j, S0 oxydé simulé 41,1 % pour 45,6. Calage stocké de l'étape A conservé. (d) Fer et acide manquants des premiers jours, série de la Fig. 3 : 33 à 40 mmol de fer et 106 à 203 mmol d'acide en trois jours, soit 3,2 à 5,1 H+ par Fe (2,6 à 3,8 sur six jours). L'estimation à la main de 2,6 ne valait que pour un cas sur six : un oxyhydroxysulfate ferrique pourrait donner le fer manquant, pas tout l'acide. Piste écrite, non testée. (e) Références : un DOI n'entre dans le dépôt que s'il a été vérifié (titre et auteurs). Celui de Dutrizac 2010 ne l'a pas été : retiré jusqu'à vérification, la référence reste citée par revue, volume et pages, avec la mention « lu sur le résumé ». (f) Interne, non publié |
| 78 | Plan de l'exemple 5 : Mäkinen 2020, réacteurs de 1 L (30/11/2026) | (a) Branche `phase-4c-example5`, campagne séparée, aucune constante reprise de Hubau (autre minerai, autre consortium, 30 °C). Calage sur 50 g/L, prédiction de 100 g/L sans retouche. Périmètre borné comme l'étape 4. (b) Régulation du pH : deux régulations continues à sens unique (acide au-dessus de 2,0, base au-dessous de 1,5), sans événement. Le pH mesuré descend à 1,33 et 1,26 en fin d'essai : il reste une observation hors objectif ; une sensibilité avec la borne basse au pH minimal mesuré encadre le total de base. (c) Observations du calage : Eh, rendements Co et Ni, Zn avec une incertitude élargie (rendement au-delà de 100 %, base de calcul non publiée), Fe dissous final, total de base. Total d'acide : rapporté sous deux hypothèses (acide de la pré-oxydation du FeSO4, environ 0,14 mol H+, compté ou non), hors critère. (d) Critère de la prédiction à 100 g/L, écrit avant le calcul : Co et Ni à 10 points d'écart quadratique au plus, Eh à 30 mV au plus, Fe final à 20 % près, total de base à 30 % près ; en complément, chaque écart est rapporté au résidu du calage à 50 g/L (au plus deux fois). Zn et total d'acide rapportés sans critère. (e) Limitation par l'oxygène : le Co dissous par litre en 14 jours est presque le même aux deux densités (environ 7,9 et 7,1 mmol/L), ce qui évoque un transfert d'O2 limitant. Ordre de grandeur à la main, à refaire : l'oxydation de 80 % de la pyrite à 50 g/L demande environ 0,8 mol d'O2 par litre en 14 jours, soit environ 80 mg/L/h. Deux variantes de prédiction : A, O2 dissous imposé comme aujourd'hui (prédiction pure) ; B, transfert kLa·(C* − C) à gaz imposé (niveau « gaz en excès » de la section 1.9), kLa étant le seul paramètre ajusté sur 100 g/L, avec contrôle que le calage à 50 g/L n'est pas dégradé. B n'est faite que si le terme s'exprime sans le module de phase gaz. (f) Fer et sodium : le Fe dissous de 100 g/L (8 → 23 g/L) est bas au regard du rendement en Co ; la soude de neutralisation apporte assez de Na pour former de la jarosite de sodium. Pôles K, Na, NH4, H3O de la jarosite actifs (décision 10), composant Na+. (g) Minéralogie réconciliée avec l'outil (Zn et Cu ne bouclent pas). Cobaltpentlandite définie par sa formule, en cinétique seule ; part du Co entre pyrite et cobaltpentlandite : paramètre borné. Loi de Bouffard utilisée à 30 °C, sous son domaine (45 à 75 °C) : avertissement. (h) Biologie en paramètres effectifs (aucune mesure de biomasse), biomasse initiale nominale. Milieu : KCl et Ca(NO3)2 remplacés par leurs sulfates (quantités faibles), documenté. Au plus 8 à 10 paramètres calés pour une trentaine de points ; tableau des paramètres fixés ou calés, avec source, à fournir avant le calage. Force ionique de 1 à 3 mol/kg : hors du domaine de B-dot pendant tout l'essai, à écrire en tête de l'exemple |
| 79 | Exemple 5, arbitrages avant calage (01/12/2026) | (a) Oxygène : O2 dissous n'est pas une variable aujourd'hui (réactions ouvertes, O2 imposé). La variante B de 78 (e) demande deux changements du paquet (décomposition des formules avec O2 en composant, terme O2 de Monod lu sur le composant) et les données ne montrent pas de plafond : la demande en O2 à 100 g/L monte à 185 mg/L/h en fin d'essai, au-dessus du maximum atteint à 50 g/L (112). L'hypothèse d'un transfert limitant n'est pas soutenue. Variante A seule ; B reportée à la phase 6, sauf si les résidus de A dessinent un plafond. Demande moyenne confirmée : 82 mg/L/h à 50 g/L, 96 à 100 g/L. (b) Soufre : 9 paramètres calés, soufre de la pyrite entièrement oxydé en sulfate (rendement en sulfate 1, pas de S0, pas de paramètre d'oxydation du soufre). Justification à refaire dans le code : avec un rendement de 0,64 sans oxydation du S0, la lixiviation de la pyrite consomme de l'acide (bilan net de 4β − 3 H+ par pyrite), alors que 0,27 mol de base sont consommées à 50 g/L. Le total de base devient un contrôle sans paramètre dédié. Sensibilité : rendement 0,64 sans oxydation du S0. (c) Sulfures rapides : une constante commune (sphalérite, pyrrhotite, pentlandites) ; la forme de la loi (Fe(III) ou acide) est écrite dans le README. (d) État initial : le passage de 885 à 647 mV à l'ajout du résidu n'est pas négligeable pour les sulfures rapides. Estimation à la main, à refaire : environ 0,1 mol de Fe(III) réduit sur 0,143, soit environ 0,05 mol de sulfure oxydé, pour un stock de sulfures rapides d'environ 0,065 mol à 50 g/L. Cas de base : départ à l'état décrit par les auteurs (fer oxydé jusqu'à +885 mV, résidu ajouté à t = 0), le premier Eh mesuré servant d'observation. Repli si la simulation est trop raide : départ au Eh mesuré avec retrait, par bilan d'électrons, des sulfures déjà oxydés et mise en solution de leurs métaux. (e) Validés : clé `range` du déclencheur `proportional` ; hypothèses de la réconciliation (30 % sur les masses, 5 % sur l'analyse, sulfure de fer oxydé pris comme oxyhydroxyde à 44 % de Fe, sulfure de cuivre libre supposé, sphalérite relevée de 33 % pour boucler le zinc) ; incertitudes (Eh 10 mV, Co et Ni en un groupe à 3 points, Zn 10 points fixés, Fe final 2 g/L, base 10 %) ; biomasse initiale nominale de 1e8 cellules/mL, paramètres biologiques effectifs |
| 80 | Exemple 5 : calage à 50 g/L, prédiction à 100 g/L (02/12/2026) | (a) Calage à 50 g/L accepté : 9 paramètres, 30 points, objectif 29,5, six départs au même point ; écarts Eh 16,6 mV, Co 1,1 point, Ni 2,0, Zn 8,1 ; Fe final 20,7 g/L pour 21,0. Taux de croissance non identifié (0,29 à 5 /j), demi-saturation proche de sa butée haute. (b) Prédiction à 100 g/L sans retouche : échec sur les cinq critères écrits avant le calcul (Co 31,4 points, Ni 14,0, Eh 232 mV dont 64 sur 14 jours, Fe final +76 %, base −33 %). Les trois premiers jours sont prédits ; ensuite le modèle va deux fois trop vite. Résultat gardé tel quel dans la doc. (c) Lecture : dans le régime calé, l'oxydation biologique est d'ordre 1 en Fe(II) (Fe(II) très inférieur à K_s = 6,6e-3) et la cinétique est limitée par la surface de la pyrite ; doubler la charge solide ne déplace presque pas Eh dans le modèle, alors que la mesure est 50 à 70 mV plus bas à 100 g/L avec une vitesse par litre presque égale. Les mesures décrivent une capacité d'oxydation par litre saturée. Une seule densité de pulpe ne permet pas de distinguer ces deux régimes. Raisonnement à vérifier sur la simulation (Fe(II) face à K_s, écart de Eh simulé entre les deux densités). (d) Test suivant, sans changement du paquet : calage conjoint des deux densités, mêmes 9 paramètres partagés, borne basse du taux de croissance abaissée à 0,01 /j, plusieurs départs dont un départ « capacité limitante » (K_s vers 1e-4, croissance lente, pyrite plus rapide). Critère écrit avant le calcul : mêmes seuils que 78 (d) sur chaque essai. S'ils sont tenus, la structure suffit et l'exemple montre un défaut d'identifiabilité à une seule densité ; sinon une limite par litre manque (transfert d'O2 ou plafond de biomasse), documentée et reportée à la phase 6. Contrôle croisé si le calage conjoint réussit : calage sur 100 g/L, prédiction de 50 g/L. (e) Variante B de 78 (e) : toujours reportée à la phase 6. (f) Base et acide : le total de base échoue dès 50 g/L (0,091 mol simulé pour 0,274), mais le bilan net base moins acide concorde (−0,037 pour −0,032 mol) si l'acide publié ne compte pas la pré-oxydation ; la régulation réelle a ajouté les deux réactifs en excès. Les deux lectures sont rapportées, sans changer le critère après coup. Rendement en sulfate de 0,64 exclu par le pH et la base, comme prévu en 79 (b). (g) État initial à +885 mV validé : 0,117 mol de Fe(III) réduit, dont 0,082 par les sulfures rapides. Délai de 1 h avant la première mesure gardé comme hypothèse ; sensibilité à 6 h par simulation. (h) Force ionique : correction de 78 (h). La valeur de 1 à 3 mol/kg est la force ionique formelle ; calculée après spéciation, elle vaut 0,32 à 0,81 mol/kg à 50 g/L et jusqu'à 1,59 à 100 g/L. L'en-tête donne les deux. (i) Jarosite de sodium : aucune ne se forme dans le modèle (9,9 et 13,5 mmol de jarosite, 0 % de Na) ; le Fe final bas de l'essai à 100 g/L n'est pas expliqué par elle. (j) Corrections du paquet acceptées (composant absent au départ apporté par une régulation continue ; contrôle de bilan rapporté aux entrées). À confirmer : objectifs stockés des exemples 2 à 4 inchangés |
| 81 | Exemple 5 : calage conjoint des deux densités (02/12/2026) | (a) Vérifications : régime du calage à 50 g/L confirmé (Fe(II) de 0,05 à 0,7 fois K_s, écart de Eh simulé entre densités de −6 à +16 mV pour −45 à −97 mesurés) ; exemples 2 à 4 inchangés après les corrections du gel (15 objectifs stockés identiques) ; délai de 6 h sans effet sur le verdict. (b) Calage conjoint (68 points, 9 paramètres partagés), meilleur point 128,45, atteint par quatre départs : croissance 0,080 /j (0,066 à 0,096), activité 1,30e-12 mol/cellule/j, K_s sur sa borne basse, biomasse saturée du jour 3 au jour 14 aux deux densités. Second minimum à 211 dans le régime limité par la surface (Co à 19,5 points à 50 g/L). (c) Critère de 78 (d), lu tel qu'écrit : non tenu. Tenus : Co (3,4 et 2,2 points), Ni (3,0 et 2,4), Fe final à 100 g/L (14 %). Non tenus : Eh (46,0 et 35,8 mV pour 30), Fe final à 50 g/L (22 % pour 20), base (39 et 35 % pour 30). Hors critère, pour information : Eh à partir du jour 3 à 29,7 et 14,4 mV ; l'écart vient des deux premiers jours (Eh simulé 70 mV trop haut aux deux densités). (d) Révise l'alternative de 80 (d), trop tranchée. Ce que le calage conjoint établit : la même structure reproduit, aux deux densités, les rendements en Co et Ni, la demande en O2 par litre et l'écart de Eh entre densités (−52, −37, −42, −58 mV simulés pour −45, −55, −46, −97 mesurés). La limite par litre existe donc dans le modèle : c'est la capacité d'oxydation de la biomasse. Ce qui échoue (Eh des deux premiers jours, totaux de base, Fe final à 50 g/L de peu) ne relève pas d'une limite par litre. (e) La demande en O2 par litre croît dans le temps aux deux densités (58 à 112 et 64 à 185 mg/L/h) : c'est la signature d'une capacité qui grandit, pas d'un transfert d'O2 à kLa constant. Les données de Mäkinen n'appellent pas la variante B ; la phase 6 reste au programme pour la phase gaz en général. Les trois paramètres biologiques ne portent que le niveau et la pente de cette capacité : sans mesure de biomasse, ils restent effectifs. (f) Défaut commun aux exemples 4 et 5 : pas de latence de la biologie (Eh trop haut en début d'essai). Noté pour les extensions, non traité. (g) Leçon de l'exemple, à écrire en tête : une seule densité de pulpe ne permet pas de savoir si la cinétique est limitée par la surface du minéral ou par la capacité d'oxydation ; la prédiction de 50 vers 100 g/L échoue pour cette raison. Dernier calcul de l'exemple : calage sur 100 g/L seul puis prédiction de 50 g/L, pour savoir si l'essai à forte densité identifie seul le régime. (h) Contrôle de bilan : changement du paquet autorisé. Chercher d'abord la cause sur un cas minimal (solide porteur d'un élément en trace dissous jusqu'à l'épuisement). Si la trace du solide est perdue à l'épuisement, la conserver dans le bilan, comme pour les composants gelés. Si c'est du bruit d'intégration sur un élément peu abondant, tolérance combinée absolue et relative, déduite des tolérances du solveur et documentée ; pas d'option qui désactive le contrôle. Une simulation perturbée rejetée ne doit plus arrêter `calibrate` : nouvel essai avec un autre pas de différences finies, dans le paquet. Puis reprise des deux départs arrêtés vers 170 et confirmation du meilleur point |
| 82 | Clôture de l'exemple 5 (03/12/2026) | (a) Contrôle de bilan : la cause était un défaut d'échelle, ni une trace perdue à l'épuisement (cas minimal fermé à 3e-15) ni du bruit d'intégration. Les deux équations écrites en cellules avaient des coefficients 1e11 fois ceux des bilans en moles et attiraient les pivots ; elles sont pondérées par l'inverse du rendement dans la matrice de masse. Bilan de l'exemple 5 : de 1,8e-8 à 5e-15. Tolérance de 1e-8 inchangée, sans option. `calibrate` relance une simulation perturbée rejetée avec un autre pas. Exemples 2 à 4 inchangés (15 objectifs à 2,2e-5 près). (b) Calage conjoint confirmé : 128,44, sept départs dans le régime de capacité (128,44 à 129,72), trois sur le second minimum (211). (c) Calage sur 100 g/L seul, puis prédiction de 50 g/L : échec symétrique sur les cinq critères (Co 21,8 points). Les huit départs finissent dans le régime de surface (objectif 41,0, K_s sur sa borne haute). Chaque essai seul est mieux ajusté dans le régime de surface (29,5 et 41,0, contre 66,5 et 61,1 au calage conjoint) ; seuls les deux essais ensemble identifient le régime de capacité. Interprétation gardée comme hypothèse : un K_s élevé sert de pseudo-latence et reproduit le Eh des premiers jours, ce qui favorise le régime de surface dans les calages à un seul essai. (d) Exemple 5 clos. Limites à lister dans le corps de PR : force ionique jusqu'à 1,59 mol/kg à 100 g/L, au-delà du domaine de B-dot ; loi de Bouffard utilisée à 30 °C, sous son domaine. (e) Interne, non publié. (f) Interne, non publié |
| 83 | Interne, non publiée | |
| 84 | Interne, non publiée | |
| 85 | Branche pre-publication : relecture et corrections avant fusion (04/12/2026) | (a) Schwertmannite, correction de 64 (d) : dans Thermoddem, Majzlan, Navrotsky et Schwertmann (2004, Geochim. Cosmochim. Acta 68, 1049-1059) est la source de l'énergie de Gibbs ; le volume molaire (245,2 cm3/mol) y est référencé à Roberts, Campbell et Rapp (1990, Encyclopedia of Minerals) ; la masse molaire vient de la formule. Les configurations de l'exemple 3 attribuent ces grandeurs à leur vraie source. (b) Davies : l'article de 1938 est cité pour la forme de l'équation ; le coefficient 0,3 utilisé par le paquet est donné comme celui de PHREEQC (Parkhurst et Appelo, 2013), sans l'attribuer à l'article de 1938. (c) État de lecture : Gaboreau et Vieillard (2004) passe à « tableau 2 lu » (vérifié pendant le projet). Les huit autres références sans état restent « not recorded » ; leur vérification est inscrite dans `TODO.md`. (d) Acceptés : page `docs/src/references.md`, clés des métadonnées traduites hors bloc lu par le code, « Ajeddig » en casse bibliographique dans `CITATION.cff`, question 6 écrite comme tranchée, intégration continue sur les étiquettes de version. (e) Interne, non publié |
| 86 | Précipitation : seconde loi et exemple hors biolixiviation (06/12/2026) | (a) Constat : la loi de la section 1.5 est un seuil, un retard constant et une croissance sans terme de surface. `Ω_crit`, `t_ind`, `τ_n` et l'ordre n'ont été confrontés à aucune mesure ; seule la constante de croissance de la jarosite l'a été (exemple 4). Le retard constant ne se transpose pas d'une sursaturation à une autre, et la loi ne représente ni l'ensemencement ni l'accélération quand le solide s'accumule. (b) Seconde loi, dite de niveau 1 (section 1.5) : nombre de cristaux `N` en état, nucléation `J = A_n·exp(−B_n/ln²S)`, croissance proportionnelle à la surface. La loi actuelle est gardée comme option ; les exemples 2 à 5 ne changent pas. Écartés pour l'instant : méthode des moments (seulement si un jeu de données mesure des tailles) ; bilan de population complet avec agglomération et brisure (hors périmètre). (c) Échelle : l'équation en nombre de cristaux est pondérée dans la matrice de masse, comme celles en cellules (82 a). (d) Solutions solides : nucléation sur `Ω_tot`, composition du germe inchangée. Le défaut lié à `n*` (section 1.6) est traité dans le même lot, ou écrit dans les limites connues. (e) Limites à écrire dans la doc : le préfacteur `A_n` se cale, la théorie n'en donne pas la valeur ; avec un seul essai, `A_n` et `k_g` sont corrélés ; en présence de solide (pulpe), la nucléation est hétérogène et les paramètres sont effectifs. (f) Exemple 6 : précipitation d'un sel minéral présent dans Thermoddem, sur données publiées sous licence ouverte. Critères du jeu de données : plusieurs sursaturations initiales ou un couple ensemencé / non ensemencé, température connue, force ionique dans le domaine de B-dot si possible. L'exemple compare les deux lois : ajustement, puis transposition d'une partie des conditions aux autres, avec un critère écrit avant le calcul. (g) Premier repérage, pages lues par extraits, choix non fait : Ossorio et al. 2017 (Minerals 7, 140, DOI 10.3390/min7080140, CC BY : gypse sans ensemencement, 50 à 150 mmol/L à 21 °C, 4 à 40 °C à 50 mmol/L, fraction cristallisée par diffraction en fonction du temps, temps d'induction en tableaux supplémentaires S3 à S6) ; Peters et al. 2023 (Ind. Eng. Chem. Res. 63, 78-88, DOI 10.1021/acs.iecr.3c03612, CC BY 4.0 : barytine, turbidité, 5 sursaturations et 7 rapports Ba/SO4 à 20 °C ; demande un opérateur de diffusion de la lumière) ; Reiss et al. 2021 (Minerals 11, 141, DOI 10.3390/min11020141, revue, CC BY : formes des lois pour le gypse) ; Bergwerff et van Paassen 2021 (Crystals 11, 1318, DOI 10.3390/cryst11111318, CC BY : carbonates de calcium, paramètres recalculés, pas de séries temporelles). (h) Thermodynamique de l'exemple : la sursaturation calculée par le moteur natif (B-dot) est comparée à celle de PHREEQC en Pitzer, avec l'outillage de vérification existant, et l'effet de l'écart sur les paramètres calés est chiffré. Le branchement d'un moteur externe (`SpeciationEngine`) reste en phase 7. Point de licence à vérifier avant tout branchement : le paquet JPhreeqc.jl est sous GPL-3.0 ; PHREEQC lui-même peut être appelé par sa bibliothèque IPhreeqc |
| 87 | Interne, non publiée | |
| 88 | Phase 3b : choix du système et état des sources (06/12/2026) | (a) Phase gaz : après le passage en public (question 8 tranchée, décision du titulaire). (b) Système de l'exemple 6 : précipitation du gypse. Raisons : présent dans Thermoddem et dans les tests du paquet, ni gaz ni régulation de pH, milieu NaCl couvert par `pitzer.dat`, lien direct avec les lixiviats des exemples 3 à 5. (c) Secteurs écartés pour cet exemple : cristallisation de molécules organiques (pharmacie, chimie fine). L'export Thermoddem utilisé exclut les organiques ; la sursaturation y est créée par refroidissement ou par ajout d'un autre solvant, ce qui demande un bilan d'énergie et un modèle de solubilité en solvant mixte ; la grandeur d'intérêt est la distribution de tailles, donc un bilan de population. Aucun de ces trois éléments n'est dans le paquet. (d) Jeu de données principal : Ossorio et al. 2017 (DOI 10.3390/min7080140, CC BY). Lu sur le texte de l'article : 14 conditions (tableau 1) ; sans additif, 50 mmol/L à 4, 12, 21, 30 et 40 °C, puis 75, 100 et 150 mmol/L à 21 °C ; solutions faites par mélange équimolaire de CaCl2 et de Na2SO4, agitation à 350 tr/min ; indices de saturation du gypse de 0,46 à 1,13, calculés par les auteurs avec PHREEQC et `minteq.v4` ; grandeur suivie : `α(t)`, aire normalisée du pic (020) de diffraction, ajustée par les auteurs avec `α = 1 − exp(−(k·(t − t_ind))^n)`, n fixé à 1 ; à 50 mmol/L, k de 1,58e-4 s⁻¹ (4 °C) à 8,98e-4 s⁻¹ (40 °C), temps d'induction d'environ 2000 s à 4 °C et 200 s à 40 °C, énergie d'activation apparente de 35,2 ± 0,6 kJ/mol. Les courbes `α(t)` ne sont publiées qu'en figures (3 et 4) : à numériser. Tableaux supplémentaires S3 à S6, lus (10/12/2026) : pour chaque condition et trois réflexions ((020), (041), (021)), temps d'induction `t_ind` (début du signal de diffraction) et constante k, n = 1. Système pur, réflexion (020) : à 21 °C, `t_ind` = 1250, 125, 60 et 40 s et k = 2,55e-4, 36,0e-4, 61,8e-4 et 115,9e-4 s⁻¹ pour 50, 75, 100 et 150 mmol/L ; à 50 mmol/L, `t_ind` = 2400, 1800, 1250, 700 et 700 s de 4 à 40 °C (R² de l'ajustement à 40 °C : 0,72). Le texte donne « environ 2000 s » à 4 °C, le tableau 2400. Contrôle de forme, calculé à partir de ces valeurs et des indices de saturation du tableau 1 (S = Ω^(1/2)) : ln `t_ind` est linéaire en 1/ln²S à 21 °C (pente 1,67, R² = 0,998 sur 4 points ; 1,53 sans le point à 50 mmol/L), ce qui est la forme de la théorie classique ; k varie comme (S − 1)^3,3. Figure S3 : Ca²⁺ et Mg²⁺ dosés hors ligne dans le temps (environ 53 à 39 mmol/L de Ca en 250 min, chute à partir de 130 min environ) pour « une solution à 50 mmol/L de CaSO4 à 21 °C », avec environ 53 mmol/L de Mg²⁺ : condition absente du tableau 1, à clarifier avant usage ; seule série en concentration de l'article. Séries avec Mg ou acide citrique : hors exemple. (e) Limites connues du jeu : pas d'essai ensemencé ; quatre sursaturations seulement à 21 °C ; `α` est une fraction normalisée, pas une concentration ; les auteurs décrivent une précipitation en plusieurs étapes (particules primaires, agrégation, cristallisation), dont la loi de niveau 1 ne représente que le bilan global. (f) Recherche d'un essai de gypse ensemencé, avec séries temporelles et licence ouverte : rien trouvé à cette date. Écartés : Chagwedera et al. 2022 (données sur demande), séries de la mer Morte (force ionique de 3 à 10 mol/kg), Peters et al. 2023 (barytine, turbidité) gardé en réserve. (g) Ordre de travail : plan d'architecture de la loi de niveau 1 et tests sur cas synthétiques d'abord ; données et calage ensuite |
| 89 | Phase 3b : arbitrages du plan (10/12/2026) | (a) Nucléation écrite en ln² du rapport entier IAP/K, comme les sources ; croissance en (Ω^(1/ν) − 1)^g. Section 1.5 corrigée. (b) J par kg d'eau, dN/dt = J·W ; terme de masse des germes n_0·J·W, taille de germe fixée à 1 nm par défaut, effet montré par une sensibilité (la théorie classique la fait varier avec la sursaturation : simplification documentée). (c) Température : B_n en (T_ref/T)³ sans paramètre de plus ; énergies d'activation distinctes pour A_n et k_g. Raison, calculée sur les valeurs d'Ossorio à 50 mmol/L : l'indice de saturation baisse de 0,59 à 0,46 entre 4 et 40 °C, si bien que le terme exponentiel seul ferait baisser J d'un facteur 0,54 (B_n = 6,7) à 0,09 (B_n = 27), alors que le temps d'induction mesuré baisse d'un facteur 3,4 (énergie d'activation apparente de 1/t_ind : 27 kJ/mol). Sans énergie d'activation sur A_n, la série en température ne peut pas être ajustée. (d) Valeur de B_n : la pente de ln t_ind contre 1/ln²Ω à 21 °C (6,7) ne vaut B_n que si t_ind est proportionnel à 1/J (Reiss, éq. 4). Avec germes, croissance et seuil de détection, t_ind varie comme (J·G³)^(−1/4) à sursaturation constante, ce qui donne un B_n de l'ordre de 27. Aucune des deux valeurs n'est un a priori : B_n est calé, et sa valeur rapportée avec le régime qui la produit. (e) Fermeture en (N, n), cristaux de même taille : acceptée ; biais de 27/16 vérifié à la main (exact : π/3·V_m²·K³·J·W·t⁴ ; fermeture : 9π/16), testé par le cas synthétique nucléation + croissance. (f) Solutions solides : option A (vitesse par pôle multipliée par la surface) ; défaut lié à n* écrit dans les limites connues ; option B hors du lot. (g) Nom de la loi : `nucleation_growth`. L'ancienne loi garde sa clé `nucleation` ; la documentation la nomme « retard empirique ». Clés des deux lois mélangées : refus avec message. Ordre g ≥ 1 exigé. (h) Opérateur « fraction cristallisée » : normalisation par la fin de simulation, un instant donné, ou la quantité précipitable à l'équilibre calculée par le paquet (option ajoutée) ; dépendance à la normalisation écrite. (i) Opérateur « temps d'induction » : instant de franchissement lu sur l'interpolation continue, résidu en log10. Seuil non atteint : prolongement continu t_sim = t_fin · (seuil/α(t_fin))^(1/4), égal à t_fin au seuil et fondé sur la croissance en t⁴ du début de précipitation, plutôt qu'une simulation échouée qui priverait l'optimiseur d'information ; simulation échouée seulement si α(t_fin) est nul. (j) Ordres de grandeur du plan à recalculer : facteur sur J entre 50 et 150 mmol/L (33 avec B_n = 6,7, 1,2e6 avec B_n = 27 : le plan donne 150) et sensibilité de ln J (unité à revoir) |
| 90 | Phase 3b : loi écrite, suite (11/12/2026) | (a) Loi `nucleation_growth` acceptée : solides purs et solutions solides (option A), 2430 tests, objectifs des exemples 3 à 5 identiques à 13 chiffres. Correctif séparé accepté : un solide que l'ajout ponctuel d'un réactif rend sursaturé s'allume désormais (défaut qui touchait aussi l'ancienne loi). (b) Événement d'apparition à Ω = 1 gardé ; section 1.5 reformulée (« sans seuil de sursaturation ni retard imposé »). (c) Clés `reference_size` (échelle de l'équation de N, 1 µm par défaut) et `crystal_size` ou `count` dans `initial` d'une solution solide : acceptées. `reference_size` ne doit changer aucun résultat : test d'invariance de 0,1 à 10 µm. (d) Avant la PR : expliquer l'écart de 4,5e-5 de la table de l'exemple 2 avec la table versionnée, présent sans les changements de la 3b. Comparer les versions des dépendances résolues ici à celles de la dernière exécution d'intégration continue verte ; noter la version de ForwardDiff et sa borne dans `[compat]`, puisque le comportement des nombres duals nuls en dépend. (e) Coût de calcul : temps d'une simulation d'une condition d'Ossorio, à rapporter avant le calage (huit conditions, multistart). (f) Données d'Ossorio et al. 2017 pour l'exemple 6 : tableau 1 vérifié sur l'article (indices de saturation du gypse calculés par les auteurs avec PHREEQC et `minteq.v4`) ; tableaux S3 à S6 transcrits pour le système pur (23 lignes : 8 conditions, réflexions (020), (041), (021), sans (021) à 4 °C), en CSV aux noms de colonnes anglais. `t_ind` et les indices des auteurs servent d'observations et de comparaison ; les constantes k de l'ajustement d'Avrami n = 1 ne sont pas des mesures, elles servent seulement de comparaison. Les courbes α(t) des figures 3 et 4 restent à numériser. (g) Incertitude sur `t_ind` : écart entre réflexions, souvent large (à 50 mmol/L : 2400 et 1400 s à 4 °C ; 700, 225 et 180 s à 40 °C, où l'ajustement de (020) a R² = 0,72). Observation retenue : réflexion (020), comme les auteurs pour l'énergie d'activation ; incertitude en log10 fixée à partir de l'écart entre réflexions, groupe de moins de 10 points. (h) Instant zéro : les mesures démarrent avant le mélange, la solution de Na2SO4 est injectée en environ 15 s (article, section 3.1). Zéro pris au mélange ; ± 15 s pèsent environ 0,15 en log10 sur le `t_ind` de 40 s à 150 mmol/L, à inclure dans l'incertitude. (i) Composition : mélange 1:1 de CaCl2 et Na2SO4 (40 mL + 40 mL), concentrations du tableau 1 après mélange ; Na+ et Cl- présents en quantités égales à 2c, force ionique formelle 6c |
| 91 | Phase 3b : opérateurs, données et choix avant calage (11/12/2026) | (a) Écart de l'exemple 2 : reproductibilité au niveau de la tolérance du solveur, dépendante du noyau d'algèbre linéaire (1,7e-5 à 4,5e-5 selon le noyau OpenBLAS) ; table versionnée inchangée, comparée avec tolérance. À écrire dans le README de l'exemple 2. Borne `[compat]` de ForwardDiff restreinte à « 1 » (la série 0.10 traite autrement les duals nuls et n'est jamais testée). (b) Coût : 21 ms par simulation, 0,31 s pour un objectif des huit conditions ; pas d'optimisation du parallélisme. (c) Courbes α(t) du système pur : toutes dans la figure 3 de l'article (3a : 50 mmol/L sur 0 à 200 min, 75, 100 et 150 mmol/L en encart sur 0 à 10 min, à 21 °C ; 3b : 50 mmol/L de 4 à 40 °C sur 0 à 300 min). La figure 4 porte sur les additifs : hors exemple. Corrige 88 (d) et 90 (f) (« figures 3 et 4 »). À vérifier à la numérisation : la courbe à 50 mmol/L et 21 °C figure en 3a et en 3b ; à vue, la seconde atteint α = 1 plus tôt. (d) Normalisation des courbes : par la valeur du modèle à l'instant du dernier point de chaque courbe. Les auteurs normalisent par l'aire finale du pic, et le plateau n'est pas atteint partout (à 4 °C, l'ajustement des auteurs donne α ≈ 0,92 à 300 min). La normalisation par l'équilibre reste disponible pour d'autres jeux. Les courbes portent la forme et la position dans le temps, pas la quantité formée. (e) Temps d'induction : les valeurs des tableaux S3 à S6 sont tirées des mêmes mesures de diffraction que les courbes. Dès que les courbes sont numérisées, `t_ind` n'est plus une observation du calage principal (sinon la même information compte deux fois). Il reste : (1) une variante de calage sur `t_ind` seuls, rapide, qui montre la limite d'identifiabilité relevée (les temps seuls ne voient que A_n·k_g³ et Ea_n + 3·Ea_g ; 8 fois plus de germes croissant 2 fois moins vite donnent les mêmes résidus) ; (2) un contrôle a posteriori du calage principal. Seuil fixé à 2 %, sensibilité à 1 et 5 %. Règle d'incertitude de `t_ind` acceptée (σ de 0,05 à 0,32 en log10). (f) Modèle d'activité : B-dot pour le calage, cohérent avec le reste du paquet. Sensibilité : calage refait avec Davies, déplacement de A_n, B_n et des énergies d'activation rapporté. Référence : indices de saturation calculés par PHREEQC avec `pitzer.dat` pour les huit conditions (comparaison prévue en 86 h ; milieu NaCl de 0,22 à 0,62 mol/kg). Contrôle à faire : log K(T) du gypse de Thermoddem face à `minteq.v4` de 4 à 40 °C (l'indice du paquet baisse de 0,06 sur cet intervalle, celui des auteurs de 0,13 ; l'écart pèse sur Ea_n). (g) Choix validés : quantité à l'équilibre calculée sur l'état de fin ; α hors semences ; opérateurs relus à chaque évaluation ; plancher de 0,05 sur l'écart entre réflexions et 15 s d'injection en écart-type ; 1 L = 1 kg d'eau. Les valeurs marquées PLACEHOLDER ou PROVISIONAL disparaissent avant la PR. (h) Identifiabilité : la séparation de A_n et k_g repose sur les courbes α(t) ; à démontrer par les profils après calage |
| 92 | Numérisation de la figure 3 d'Ossorio et al. 2017 (11/12/2026) | (a) Source : image matricielle intégrée au PDF de l'article (946 × 1369 pixels), lue sans rééchantillonnage. Étalonnage sur les graduations détectées (3a : 3,42 px/min ; encart : 36,5 px/min ; 3b : 2,46 px/min ; α : 536,5, 278,5 et 537 px par unité). (b) Méthode : marqueurs repérés par couleur, centres par transformée de distance et par le reflet du marqueur (décalage reflet-centre mesuré sur les marqueurs de légende), puis affectation un pour un à la grille d'échantillonnage. (c) Échantillonnage régulier constaté : 10 min à 4 °C, 5 min à 12 et 21 °C, 2,5 min à 30 et 40 °C, 20 s dans l'encart. Colonne `t_nominal_min` = pas de la grille (déduit, non publié) ; `t_min` = temps lu. (d) Résultat : 249 points sur 8 séries (50 mmol/L à 4, 12, 21, 30, 40 °C ; 75, 100, 150 mmol/L à 21 °C), dont 24 partiellement masqués par d'autres marqueurs (statut `partly_hidden`, centre estimé sur la partie visible). La série à 50 mmol/L et 21 °C figure en 3a et en 3b : prise en 3a (échelle plus grande). (e) Contrôle de précision : cette série lue sur les deux panneaux concorde à 0,001 près en α (écart-type ; 0,002 au plus) et à 0,16 min près en temps (0,46 au plus). (f) Points absents, cachés sans partie visible : 4 °C à 100 min ; 12 °C à 0, 10 et 25 min ; 100 mmol/L à 0,33 et 9,33 min ; 75 mmol/L à 0,33, 0,67 et 9,67 min. Le trou de 45 à 60 min à 21 °C est dans les deux panneaux : absence de mesure. (g) Quelques valeurs lues hors de [0, 1] (−0,004 à 1,002) : bruit de lecture, gardées telles quelles. (h) Courbe de contrôle superposée à la figure : conservée hors dépôt, jamais distribuée (décision 83 c). Fichier CSV en colonnes anglaises : figure, CaSO4_mmol_L, T_C, t_nominal_min, t_min, alpha, status |
| 93 | Exemple 6 : lecture des calages et suite (11/12/2026) | (a) Correction de 91 (e) et (h) : les courbes α(t) ne séparent pas nucléation et croissance. Avec des cristaux de même taille et une croissance proportionnelle à la surface, multiplier A_n par x³ et diviser k_g par x laisse n(t) inchangé, sursaturation comprise ; seuls A_n·k_g³ et Ea_n + 3·Ea_g sont identifiables par une mesure de quantité. L'invariance n'est exacte que si la masse des germes est négligeable. Les séparer demande un essai ensemencé ou une mesure du nombre ou de la taille des cristaux. Résultat de la forme de Kolmogorov-Johnson-Mehl-Avrami (k⁴ ∝ J·G³), que la relation t_ind ∝ (J·G³)^(−1/4) de 89 (d) contenait déjà. (b) Calage principal : A_n, B_n et Ea_n calés, k_g et Ea_g fixés et déclarés arbitraires ; résultats rapportés sous forme des produits identifiables. Valeur de k_g choisie pour que la masse des germes reste négligeable, contrôlée. (c) Lecture des résultats : la loi de niveau 1 rend la dépendance du temps d'induction à la sursaturation et à la température (B_n de 22,6 sur t_ind seuls à 25,9 sur les courbes, de l'ordre de 27 prévu en 89 d ; (Ea_n + 3·Ea_g)/4 ≈ 26 kJ/mol, face à 27 kJ/mol d'énergie d'activation apparente de 1/t_ind en 89 c). Elle ne rend pas la forme des courbes après le démarrage : sigmoïde en t⁴ simulée, démarrage brutal puis ralentissement mesurés (forme d'Avrami n = 1, celle de l'ajustement des auteurs). La loi empirique rend la forme mais pas la dépendance de t_ind à la sursaturation (retard calé de 1660 s, unique pour les huit conditions). L'ordre de croissance calé de 4,6 n'a pas de sens physique : non retenu. Lecture cohérente avec le chemin en plusieurs étapes décrit par les auteurs (particules précurseurs présentes dès le mélange, gypse formé à partir d'agrégats existants). Le contrôle sur t_ind n'est pas une validation indépendante : t_ind et le démarrage des courbes viennent des mêmes mesures. (d) Test borné à faire : loi empirique avec temps d'induction de forme classique, t_ind = τ_0·exp(B/ln²Ω_0)·exp(E/R·(1/T − 1/T_ref)), Ω_0 pris à l'instant du franchissement, croissance inchangée. Critère écrit avant le calcul : écart quadratique sur α à 100 et 150 mmol/L au plus 0,08 et sur les cinq courbes à 50 mmol/L au plus celui de la loi empirique plus 0,02 ; t_ind en contrôle a posteriori à 2 σ près. Une itération, puis rédaction en l'état. (e) Classement des calages : rapporté aussi avec une seule incertitude commune à toutes les courbes, l'objectif à incertitude par courbe masquant en partie les courbes ratées. (f) Masse des germes : le paquet calcule et rapporte la fraction du solide issue des germes ; avertissement au-delà de 1 % en fin de simulation. (g) Défauts du paquet (valeur d'un paramètre non calé ignorée dans une campagne ; recherche à plusieurs départs arrêtée par un départ en échec) : corrigés dans la branche, commits séparés, avec tests. (h) Instant zéro : pas de décalage par courbe ; sensibilité à ± 15 s sur les trois courbes de 10 min. (i) Thermodynamique, résultat à garder : B-dot reste à 0,025 près de PHREEQC en Pitzer sur les huit conditions (milieu NaCl jusqu'à 0,62 mol/kg) ; les indices des auteurs (minteq.v4) sont de 0,05 à 0,15 au-dessus de 75 à 150 mmol/L. Écart de dépendance en température expliqué par trois constantes de minteq.v4. Le log K(T) du gypse de Thermoddem reste à confronter à des solubilités mesurées publiées (plus tard, sans bloquer) |
| 94 | Exemple 6 : clôture avant PR (11/12/2026) | (a) Calage principal accepté (A_n, B_n, Ea_n calés ; k_g = 1e-4 mol/m²/s et Ea_g fixés, arbitraires ; germes de 1e-15 à 1e-10 du gypse). Intervalle de B_n à rapporter avec l'effet de l'instant zéro : 25,0 à 26,2 par le profil, 23,0 à 26,4 avec ± 15 s sur les courbes de 10 min ; l'instant zéro domine l'incertitude statistique. Ea_n + 3·Ea_g : 102 kJ/mol [91 ; 114]. Profils calculés sur une fenêtre locale de 13 points : à écrire. (b) Ordre de croissance : le calage principal garde un ordre fixé a priori, pas choisi sur l'ajustement (l'ajustement s'améliore jusqu'à l'ordre 4,6, non physique). Ordre 2 en calage principal seulement si une source vérifiée donne cet ordre pour la croissance du gypse (vérification dans Reiss et al. 2021, déjà lu, puis ses références) ; sinon ordre 1 en principal et ordre 2 en sensibilité, présentés côte à côte. (c) Test borné de 93 (d), loi empirique à retard de forme classique : critère non rempli. Forme des courbes rendue (écart quadratique global 0,076, le meilleur ; 0,020 et 0,039 à 100 et 150 mmol/L), à 40 °C l'écart dépasse le seuil de 0,001 ; temps d'induction non rendus (−1,4 à −11,6 σ). Calage non convergé (limite d'itérations, ordre sur sa borne de 4). Cause probable : largeur du basculement proportionnelle au retard (choix accepté et documenté), qui fait monter α bien avant le retard. Barrière calée de 7,8 sur la forme t_ind ∝ 1/J, cohérente avec la pente de 6,7 de 89 (d). Pas d'autre itération : résultat rédigé en l'état. (d) Conclusions de l'exemple 6, à rédiger : (1) la nucléation de forme classique rend la dépendance du temps d'induction à la sursaturation et à la température ; (2) une croissance proportionnelle à la surface à partir de germes ne rend pas la forme des courbes ; (3) une loi à retard rend la forme mais, dans les deux formes testées, pas les temps d'induction ; (4) une mesure de quantité n'identifie que A_n·k_g³ et Ea_n + 3·Ea_g ; (5) B-dot reste à 0,025 près de Pitzer sur ces solutions. Lecture physique gardée comme hypothèse : chemin en plusieurs étapes décrit par les auteurs. (e) Avant la PR : suite complète relancée en entier. Corps de PR en un seul bloc Markdown brut, une ligne par paragraphe et par puce |
| 95 | Clôture de la phase 3b (12/12/2026) | (a) Ordre de croissance du calage principal : 2, d'après Reiss et al. 2021 (section 3.2.3, éq. 8 : n = 2 pour la plupart des études de croissance du gypse en solution ; études citées non lues, notées « as cited in »). Réserve écrite : la revue rapporte un ordre qui monte loin de l'équilibre (Ω de 1,2 à 1,7 dans les études concernées), alors que Ω vaut 3 à 11 au mélange dans l'exemple 6 ; l'ordre 2 y est une extrapolation. Ordre 1 présenté à côté. Valeurs à l'ordre 2 : B_n = 18,3 (profil 17,6 à 19,0 ; 16,4 à 20,5 avec l'instant zéro), Ea_n + 3·Ea_g = 136 kJ/mol (129 à 143), t_ind rendus à environ 1 σ. (b) Non-régression : écart au 6e chiffre sur les objectifs des exemples 3 à 5 dû au changement de machine en cours de session (noyau OpenBLAS) ; identiques à 13 chiffres avec le noyau de la machine précédente, code inchangé. README de l'exemple 2 corrigé. (c) Corps de PR accepté avec trois retouches : fusion des deux phrases sur t_ind (non calés, mais issus des mêmes mesures que les courbes : contrôle de cohérence) ; mention du calage non convergé du test hybride ; ajout aux limites de l'extrapolation de l'ordre 2. (d) Suite : fusion par le titulaire, puis audit du contenu de `main` en lecture seule (aucune trace d'outil, ni Fortran, ni essais BRGM, ni PDF, ni figure d'article), puis bascule vers le dépôt public selon l'option d'historique retenue par le titulaire. (e) Audit en lecture seule de l'arbre de la branche (454 fichiers, arbre 9a6e8410) : aucune trace d'outil, aucun chemin de l'environnement de travail, aucun Fortran, aucun essai BRGM, aucun PDF ni document bureautique, aucune figure d'article ni image de contrôle ; 9 PNG d'exemples produites par le paquet, 2 SVG de schémas ; en-têtes SPDX présents. Après la fusion, contrôle que l'arbre de `main` est bien 9a6e8410. Décision 26 reformulée (« Eh publiés par Hubau et al. 2020 ») |
| 96 | Interne, non publiée | |
| 97 | Dépôt public et version 0.1.0 (13/12/2026) | (a) Dépôt public `yajeddig/MultiphaseReactors.jl` : un commit (49fc0e4), arbre 9a6e8410 (celui audité en 95 e). (b) Version `v0.1.0` publiée, archivée par Zenodo : DOI de la version 10.5281/zenodo.25159715. (c) DOI « toutes versions » (concept) : 10.5281/zenodo.25159714, lu sur la fiche Zenodo de la version (titre, auteur, version, date vérifiés ; les deux DOI se résolvent). Branche `citation-doi` : concept dans le champ `doi` de `CITATION.cff` et dans le badge du README ; DOI de version dans `identifiers`. Texte de citation du README sur le DOI concept, le DOI de version donné pour la reproductibilité, pour ne pas avoir à le changer à chaque version. Licence affichée par la fiche Zenodo à vérifier (identifiant « apgl-v3 » relevé) ; corriger les métadonnées de la fiche si besoin. (d) Restent : documentation publiée (`DEPLOY_DOCS`, GitHub Pages), inscription au registre Julia General, phase 4d, phase gaz |
| 98 | Phase 5, lot 1 : niveaux de tests (18/12/2026) | (a) Mesures : 85 % du temps de la suite est de la compilation à la volée (Julia 1.10 ; 89 % en 1.13). Cause : `simulate` assemble ses rappels dans un `CallbackSet(callbacks...)` de longueur variable, le solveur est recompilé pour chaque structure de modèle. Couverture : +31 %, envoyée nulle part. Vérification des bornes : sans effet. Calages et profils : 2 min sur 38. Documentation : 13 à 19 s, aucun code exécuté. (b) Deux niveaux, une seule suite, variable `MR_TEST_LEVEL` (`fast` par défaut en local, niveau annoncé en tête ; toujours fixée par l'intégration continue). Complet = la suite actuelle entière. Rapide = tout sauf 14 testsets (calages, profils, sensibilité, exécution complète des exemples 3 à 6), plus un chargement de toutes les configurations et une simulation courte des exemples 3 à 6. Testsets différés affichés comme sautés, avec leur nom. (c) Rapide : Julia 1.10 seule, `--optimize=1`, sans couverture ; sur push et PR. Complet : Julia 1.10 et 1, optimisation par défaut, sans couverture ; sur étiquettes `v*`, lancement manuel avec choix du niveau, et chaque semaine sur le dépôt public seulement. (d) Avant chaque PR qui touche au paquet ou aux exemples, la suite complète est lancée en local et son résultat est écrit dans le corps de la PR. (e) Non-régression des objectifs stockés des exemples : assertion en relatif à 1e-4 dans le niveau complet ; comparaison à 13 chiffres en procédure locale documentée, noyau OpenBLAS fixé. (f) Sorties attendues : avertissements vérifiés par `@test_logs`, impressions d'information muettes sauf `MR_TEST_VERBOSE=true`, variable de portée ambiguë renommée. (g) Lot suivant (2) : assemblage des rappels de `simulate` à structure fixe, pour supprimer la recompilation par modèle (25 à 40 s à la première simulation de chaque modèle pour les utilisateurs), avec une charge de précompilation représentative. Tolérance : objectifs stockés des exemples 2 à 6 à 1e-6 en relatif, écarts rapportés |
| 99 | Lot 1 accepté, suite (19/12/2026) | (a) Lot 1 accepté : rapide 2201 tests et 14 testsets différés (2205 annoncés à tort : 4 fichiers locaux non versionnés), 6 min 38 en local ; complet 2943 tests sur un clone propre (2947 annoncés), 33 min (Julia 1.10) et 42 min (1.13) ; non-régression à 1e-4, pire écart 2,4e-5 ; outil `tools/regression/objectives.jl` à 13 chiffres. (b) À vérifier au premier passage sur GitHub : durée réelle du rapide ; publication de la documentation déclenchée par un push sur `main` du dépôt public, indépendamment du niveau. (c) Exemple 4, fichiers publiés qui ne se construisent pas seuls : deux configurations à coefficients liés arrondis (déséquilibre de charge 4,7e-4) et 17 configurations dont la section `calibration` n'est utilisable que dans une campagne. Lot de nettoyage court, après le lot 2 : coefficients liés écrits avec assez de chiffres pour fermer la charge (objectifs stockés inchangés à 1e-4, écarts rapportés) ; README de l'exemple 4 avec la liste des fichiers autonomes et des fichiers de campagne ; un test qui construit chaque fichier par le chemin documenté |
| 100 | Phase 5, lot 2 : compilation de `simulate` (20/12/2026) | (a) Constat sur GitHub (PR 16, fusionnée) : niveau rapide en 12 min 43 à 14 min 54, dont 4 min 29 de tests et 6 min 49 de précompilation des dépendances (pile SciML mise à jour entre deux passages, aucun `Manifest` versionné). Objectif de 10 min révisé : moins de 10 min avec un cache chaud, jusqu'à 15 min quand la pile a changé ; accepté. (b) Mesure sur `main` : première simulation de chaque modèle 35 à 133 s, relance 0,03 à 5 s ; `saveat` en intervalle recompile 26 à 43 s de plus. (c) Lot 2 accepté : événements d'état regroupés dans un seul rappel vectoriel, événements datés dans un seul rappel discret ; `saveat`, `reltol`, `maxiters` convertis en types fixes avant le solveur ; charge de précompilation avec PrecompileTools (nouvelle dépendance acceptée). Gain sur le prototype : première simulation de 35 à 133 s à 0,2 à 7 s ; suite complète de 33 à 9 min. Coût : précompilation du paquet de 7 à environ 60 s, image de 46 Mo. (d) Charge de précompilation : fichier YAML dédié sous `src/`, indépendant des exemples, couvrant les lois les plus utilisées (dissolution à affinité, loi électrochimique, deux lois de précipitation, solution solide, biologie, régulation) sur un petit système ; précompilation du paquet sous 90 s, mesurée. Base de données lue depuis le fichier Thermoddem du dépôt. (e) Écarts sur les objectifs stockés (noyau fixé) : 30 sur 38 identiques à 13 chiffres, exemple 5 `100alone` 3,9e-6 et `joint_capacity` 1,2e-6 ; acceptés et rapportés (six fois sous l'effet d'un changement de noyau). Valeurs stockées inchangées. (f) Changements de comportement acceptés et documentés dans la page du réacteur et les limites, chacun avec un test : franchissement dans le mauvais sens (pas arrêté, état inchangé) ; événements d'état simultanés appliqués ensemble ; deux événements datés au même instant donnent une seule paire de points enregistrés. (g) `[compat]` restreint à la pile testée (SciMLBase 3 et versions d'OrdinaryDiffEq testées) : l'ancienne pile, jamais testée, déplace déjà les objectifs jusqu'à 1,75e-4 avec le code actuel. (h) Charge de précompilation gardée en intégration continue (environ 1 min) : l'intégration continue teste ce que reçoivent les utilisateurs. (i) Compilation des simulations différentiées (calages) : non mesurée, à mesurer dans le rapport du lot 2 sans la traiter |
| 101 | Lot 2 accepté (21/12/2026) | (a) Mesures : première simulation des exemples 2 à 6 de 35 à 133 s à 1,1 à 5,0 s ; précompilation du paquet 62 s (76 s avec les drapeaux de `Pkg.test`), image de 45 Mo ; rapide 2241 tests et 14 testsets différés en 3 min 12 ; complet 2983 tests en 10 min 10 (1.10) et 9 min 28 (1.13.5) ; objectifs : 30 sur 38 identiques à 13 chiffres, exemple 5 à 3,9e-6 et 1,2e-6, pire écart au stocké 3,7e-5. (b) Bornes `[compat]` SciMLBase 3.62, OrdinaryDiffEqRosenbrock 2.8, OrdinaryDiffEqBDF 2.5 acceptées (l'interface du rappel vectoriel a changé à l'intérieur de SciMLBase 3) ; une interface plus ancienne lève une erreur explicite. (c) Un échec de la charge de précompilation donne un avertissement et n'empêche pas le chargement : accepté, avec un test qui exécute la charge par le même chemin, pour qu'un échec fasse échouer les tests au lieu de passer inaperçu. (d) La charge ne déclenche ni action de régulateur ni apparition du gypse : accepté, la compilation restante mesurée sur les exemples 3 à 5 est d'environ 1 s. (e) Point supplémentaire enregistré lors d'un arrêt dans le mauvais sens : accepté, documenté. (f) Constat hors lot : la date d'épuisement d'un scénario sensible change de 4e-7 en relatif selon ce qui a tourné avant dans la même session. Petit lot d'investigation après la fusion, plan d'abord, avant le nettoyage de l'exemple 4 : rechercher un état partagé entre simulations (cache, point de départ de la spéciation, variable globale) ; une simulation doit donner le même résultat quel que soit l'historique de la session. (g) Première compilation d'une simulation différentiée : 27 à 31 s, et 20 à 30 s de plus pour chaque fonction différentiée ou nombre de dérivées ; noté, lot possible plus tard (charge de précompilation avec dérivées), non programmé. (h) Prochaine version : la restriction de `[compat]` et les trois changements de comportement en font une version 0.2.0 (en 0.x, un changement incompatible relève de la version mineure) ; date décidée plus tard, avec l'inscription au registre General. (i) Effet sur l'intégration continue : relevé au premier passage de la PR |

### Ouverts, puis tranchés

| # | Question | Suite |
|---|---|---|
| 6 | Données Hubau (article sous CC BY-NC-ND) dans le dépôt | Tranchée : valeurs numérisées incluses avec citation et notice (`data/experiments/hubau2020/NOTICE`) |
| 7 | Interne, non publiée | |
| 8 | Phase gaz avant ou après le passage en public | Tranchée le 06/12/2026 (décision 88 a) : après. Exception : le niveau « gaz en excès » de la section 1.9 est fait avant si le jeu de données de l'exemple 6 l'exige (système carbonate ouvert à l'atmosphère). Raisons : aucune donnée publique repérée pour tester la phase gaz (exemple synthétique) ; les données de Mäkinen n'appellent pas de transfert d'O2 limitant (81 e) ; le niveau 2 du soufre réduit (39) rouvre l'exemple 3 |

---

## 10. Écarts avec la thèse et le code d'origine

| Sujet | Thèse / Fortran | V3 |
|---|---|---|
| Inconnues | 31 espèces + 20 avancements | Totaux par composant + log-molalités de tous les solutés |
| Équilibres | Relaxés en cinétiques rapides | Algébriques (relaxation gardée en secours) |
| Constantes d'équilibre | Fichier figé à 42 °C | `log K(T)` Thermoddem |
| Complexes fer-sulfate | Absents | Inclus, selon la base (FeSO4+, FeHSO4++, FeSO4 aq... ; Fe(SO4)2- absent de l'export Thermoddem utilisé) |
| Activité | ULPDHS | B-dot par défaut, interface ouverte |
| Jarosite | Composition fixe K0,33(NH4)0,67 | Solution solide à pôles Thermoddem |
| Transition de phase | Rampe K_TRANS en 8 paliers | Événement + fonction d'induction |
| Soufre de la pyrite | 100 % sulfate | Rendement β paramétrable |
| Régulation du pH | Détournement de la réaction calcite | Alimentations et régulateurs génériques |
| pH calculé | Sur des moles (décalage de 0,30 unité) | Sur l'activité en échelle molale |
| Potentiel | Corrélation de Yue appliquée aux activités | Nernst sur activités, ou Yue sur concentrations totales |
| Granulométrie | Abaques précalculés | Table générée depuis la distribution, ou mono-taille |
| Jacobien | Numérique (DISCo) | Différentiation automatique |
| Tolérances | 1e-20 uniforme | Adaptées à chaque variable |
| Tests | Aucun | Section 7 |
| Mode opératoire | Batch | Batch, semi-batch, continu |

---

## 11. Références

- Ajeddig Y. (2022). Modélisation mathématique de la cinétique d'oxydation des minerais sulfurés en réacteur chimique triphasique discontinu. Thèse, Université de Pau et des Pays de l'Adour.
- Blanc P., Lassin A., Piantone P., Azaroual M., Jacquemet N., Fabbri A., Gaucher E.C. (2012). Thermoddem: A geochemical database focused on low temperature water/rock interactions and waste materials. Applied Geochemistry 27, 2107-2116. https://doi.org/10.1016/j.apgeochem.2012.06.002. Base : https://thermoddem.brgm.fr
- Bouffard S.C., Rivera-Vasquez B.F., Dixon D.G. (2006). Leaching kinetics and stoichiometry of pyrite oxidation from a pyrite-marcasite concentrate in acid ferric sulfate media. Hydrometallurgy 84, 225-238. https://doi.org/10.1016/j.hydromet.2006.05.008
- Gaboreau S., Vieillard P. (2004). Prediction of Gibbs free energies of formation of minerals of the alunite supergroup. Geochimica et Cosmochimica Acta 68, 3307-3316. https://doi.org/10.1016/j.gca.2003.10.040
- Holmes P.R., Crundwell F.K. (2000). The kinetics of the oxidation of pyrite by ferric ions and dissolved oxygen: an electrochemical study. Geochimica et Cosmochimica Acta 64, 263-274. https://doi.org/10.1016/S0016-7037(99)00296-3
- Hubau A. (2019). Conception d'un procédé de biolixiviation pour la valorisation des métaux contenus dans les déchets de cartes électroniques. Thèse, Université Paris sciences et lettres. NNT 2019PSLEC001, HAL tel-02862060.
- Hubau A., Guezennec A.-G., Joulian C., Falagán C., Dew D., Hudson-Edwards K.A. (2020). Bioleaching to reprocess sulfidic polymetallic primary mining residues: Determination of metal leaching mechanisms. Hydrometallurgy 197, 105484. https://doi.org/10.1016/j.hydromet.2020.105484
- Mäkinen J., Salo M., Khoshkhoo M., Sundkvist J.-E., Kinnunen P. (2020). Bioleaching of cobalt from sulfide mining tailings; a mini-pilot study. Hydrometallurgy 196, 105418. https://doi.org/10.1016/j.hydromet.2020.105418
- Parkhurst D.L., Appelo C.A.J. (2013). Description of input and examples for PHREEQC version 3. U.S. Geological Survey Techniques and Methods 6-A43. https://doi.org/10.3133/tm6A43
- Rackauckas C., Nie Q. (2017). DifferentialEquations.jl: a performant and feature-rich ecosystem for solving differential equations in Julia. Journal of Open Research Software 5, 15. https://doi.org/10.5334/jors.151
- Yue G., Guezennec A.-G., Asselin E. (2016). Extended validation of an expression to predict ORP and iron chemistry: Application to complex solutions generated during the acidic leaching or bioleaching of printed circuit boards. Hydrometallurgy 164, 334-342. https://doi.org/10.1016/j.hydromet.2016.06.027
