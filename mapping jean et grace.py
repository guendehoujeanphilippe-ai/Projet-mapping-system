"""
mapping.py : bilan de qualité d'un fichier de mapping au format SAM

A QUOI SERT CE TRAVAIL ?
Après le séquençage, les reads (les fragments d'ADN lus) sont placés sur une
séquence de référence : c'est le mapping. Son résultat est un fichier SAM.
Ce programme lit ce fichier UNE SEULE FOIS et répond à 4 questions :

    1. Combien de reads sont mappés ?
    2. Comment les reads (et les paires de reads) sont-ils mappés ?
    3. Où les reads sont-ils mappés ? (distribution le long du chromosome)
    4. Avec quelle qualité les reads sont-ils mappés ?



Auteurs : Jean-philippe GUENDEHOU et Grace BAZABIDILA
"""

import argparse
import os
import sys

#  CONSTANTES : les dictionnaires de traduction pour les biologistes

# Chaque bit du FLAG a un sens. Le FLAG d'un read est la somme des valeurs qui s'appliquent à lui. Chaque élément est un couple (valeur, sens).
SENS_DES_BITS = [
    (1, "read d'une paire"),
    (2, "paire bien alignée"),
    (4, "read non mappé"),
    (8, "partenaire non mappé"),
    (16, "brin -"),
    (32, "partenaire sur le brin -"),
    (64, "1er read de la paire"),
    (128, "2e read de la paire"),
    (256, "alignement secondaire"),
    (512, "échec du contrôle qualité"),
    (1024, "duplicat"),
    (2048, "alignement supplémentaire"),
]

# Chaque lettre du CIGAR décrit une partie de l'alignement du read.
NOM_OPERATIONS = {
    "M": "bases alignées sur la référence (identiques ou avec une différence)",
    "I": "insertion (bases en plus dans le read)",
    "D": "délétion (bases manquantes dans le read)",
    "N": "région sautée de la référence",
    "S": "soft clipping (bases du bord non alignées, gardées dans la séquence)",
    "H": "hard clipping (bases du bord non alignées, retirées de la séquence)",
    "P": "padding",
    "=": "bases identiques à la référence",
    "X": "bases différentes de la référence",
}


#  ETAPE 1 : RECUPERER LES PARAMETRES TAPES PAR L'UTILISATEUR


# argparse lit les mots tapés dans le terminal, vérifie leur type et fabrique l'aide (--help).
analyseur = argparse.ArgumentParser(description="Bilan de qualité d'un fichier de mapping SAM")
analyseur.add_argument("fichier_sam", help="chemin du fichier SAM à analyser")
analyseur.add_argument("-q", "--seuil-qualite", type=int, default=30,
                       help="seuil de qualité de mapping (MAPQ), 30 par défaut")
analyseur.add_argument("-e", "--entiers-seulement", action="store_true",
                       help="pour les FLAG : ne compter que les reads entièrement mappés")
analyseur.add_argument("-w", "--taille-fenetre", type=int, default=10000,
                       help="taille des fenêtres de la distribution, en bases (10000 par défaut)")
options = analyseur.parse_args()

chemin = options.fichier_sam
seuil = options.seuil_qualite
entiers_seulement = options.entiers_seulement
taille_fenetre = options.taille_fenetre

if not os.path.isfile(chemin):
    print("Erreur : le fichier", chemin, "est introuvable.")
    sys.exit(1)
if taille_fenetre < 1:
    print("Erreur : la taille des fenêtres doit être supérieure à 0.")
    sys.exit(1)


#  ETAPE 2 : PREPARER LES COMPTEURS ET LES DICTIONNAIRES (tous vides au départ)

# Compteurs simples (des nombres qu'on augmente de 1)
nb_lignes_ignorees = 0        # lignes incomplètes
nb_reads_total = 0            # tous les reads
nb_mappes = 0                 # reads mappés
nb_non_mappes = 0             # reads non mappés
nb_entiers = 0                # reads mappés sur toute leur longueur (CIGAR du type 100M)
nb_partiels = 0               # reads mappés en partie seulement (CIGAR du type 97M3S)
nb_avec_insertion = 0         # reads mappés qui contiennent au moins une insertion (I)
nb_avec_deletion = 0          # reads mappés qui contiennent au moins une délétion (D)
nb_avec_clipping = 0          # reads mappés dont un bord n'est pas aligné (S ou H)
nb_brin_plus = 0              # reads mappés sur le brin +
nb_brin_moins = 0             # reads mappés sur le brin -
nb_bien_alignes = 0           # reads mappés dans une paire "bien alignée"
nb_mapq_inconnue = 0          # reads mappés dont la qualité n'est pas disponible (255)
somme_mapq = 0                # pour calculer la qualité moyenne
nb_qualite_haute = 0          # reads mappés de qualité >= seuil
nb_qualite_basse = 0          # reads mappés de qualité < seuil

# Dictionnaires : des feuilles de pointage "étiquette -> nombre"
par_flag = {}                 # {99: 87656, 147: 87656, ...}
par_tranche = {}              # {0: 33753, 10: 233, ...} (tranches de qualité de 10)
par_fenetre = {}              # {("Reference", 0): 3300, ...} (référence, début de la fenêtre)
nb_operations = {}            # {"M": ..., "I": ..., "D": ...} nombre d'opérations du CIGAR
nb_bases = {}                 # {"M": ..., "I": ..., "D": ...} nombre de bases concernées
longueurs_reference = {}      # {"Reference": 1000000} lues dans l'en-tête du fichier

# Les 6 catégories de paires possibles, toutes à 0 au départ.
paires = {
    "entier + entier": 0,
    "entier + partiel": 0,
    "entier + non mappé": 0,
    "partiel + partiel": 0,
    "non mappé + partiel": 0,
    "non mappé + non mappé": 0,
}
# Les reads dont le partenaire n'a pas encore été lu : {nom du read: son état}.
en_attente = {}


#  ETAPE 3 : LIRE LE FICHIER UNE SEULE FOIS, LIGNE PAR LIGNE

fichier = open(chemin, "r")

for ligne in fichier:
    if ligne.startswith("@"):
        if ligne.startswith("@SQ"):
            nom_reference = ""
            longueur_reference = 0
            for champ in ligne.strip().split("\t"):
                if champ.startswith("SN:"):
                    nom_reference = champ[3:]              # le texte sans les 3 premiers caractères
                elif champ.startswith("LN:"):
                    longueur_reference = int(champ[3:])
            longueurs_reference[nom_reference] = longueur_reference
        continue                                           # passe à la ligne suivante

    colonnes = ligne.split("\t", 6)
    if len(colonnes) < 7:
        nb_lignes_ignorees = nb_lignes_ignorees + 1
        continue

    nom = colonnes[0]                 # colonne 1 : nom du read
    flag = int(colonnes[1])           # colonne 2 : FLAG
    chromosome = colonnes[2]          # colonne 3 : nom de la référence
    position = int(colonnes[3])       # colonne 4 : position sur la référence
    mapq = int(colonnes[4])           # colonne 5 : qualité de mapping
    cigar = colonnes[5]               # colonne 6 : CIGAR

    nb_reads_total = nb_reads_total + 1

    # Le FLAG est une somme de valeurs. La valeur 4 veut dire "read non mappé".
    # "not flag & 4" est vrai quand le 4 n'est PAS dans le FLAG : le read est mappé.
    if not flag & 4:
        nb_mappes = nb_mappes + 1

        # Comment le read est-il mappé ? Le brin (valeur 16) et la paire (valeur 2)
        if flag & 16:
            nb_brin_moins = nb_brin_moins + 1
        else:
            nb_brin_plus = nb_brin_plus + 1
        if flag & 2:
            nb_bien_alignes = nb_bien_alignes + 1

        # Le CIGAR : entier ou partiel ?
        # "100M" = les 100 bases collent à la référence : read ENTIER.
        # Tout autre CIGAR (97M3S, 55M1D45M...) : read PARTIEL.
        if cigar.endswith("M") and cigar[:-1].isdigit():
            statut = "entier"
            nb_entiers = nb_entiers + 1
            nb_operations["M"] = nb_operations.get("M", 0) + 1
            nb_bases["M"] = nb_bases.get("M", 0) + int(cigar[:-1])
        else:
            statut = "partiel"
            nb_partiels = nb_partiels + 1

            # On lit le CIGAR lettre par lettre. Exemple : "26M1I73M"
            #   "26" est mis de côté, puis la lettre "M" arrive : 26 bases alignées ; "1" est mis de côté, puis "I" : 1 base insérée ; etc.
            a_insertion = False
            a_deletion = False
            a_clipping = False
            nombre = ""
            for caractere in cigar:
                if caractere.isdigit():
                    nombre = nombre + caractere     
                elif nombre != "":                          
                    longueur = int(nombre)
                    nb_operations[caractere] = nb_operations.get(caractere, 0) + 1
                    nb_bases[caractere] = nb_bases.get(caractere, 0) + longueur
                    if caractere == "I":
                        a_insertion = True
                    elif caractere == "D":
                        a_deletion = True
                    elif caractere == "S" or caractere == "H":
                        a_clipping = True
                    nombre = ""                             # on repart à zéro pour la suite
            if a_insertion:
                nb_avec_insertion = nb_avec_insertion + 1
            if a_deletion:
                nb_avec_deletion = nb_avec_deletion + 1
            if a_clipping:
                nb_avec_clipping = nb_avec_clipping + 1

        # OU le read est-il mappé ? Distribution le long du chromosome
        debut_fenetre = (position - 1) // taille_fenetre * taille_fenetre
        cle = (chromosome, debut_fenetre)                   # un couple (référence, début)
        par_fenetre[cle] = par_fenetre.get(cle, 0) + 1

        # --- AVEC QUELLE QUALITE ? ---
        if mapq == 255:                                     # 255 = qualité non disponible
            nb_mapq_inconnue = nb_mapq_inconnue + 1
        else:
            somme_mapq = somme_mapq + mapq
            tranche = mapq // 10 * 10                       
            par_tranche[tranche] = par_tranche.get(tranche, 0) + 1
            if mapq >= seuil:
                nb_qualite_haute = nb_qualite_haute + 1
            else:
                nb_qualite_basse = nb_qualite_basse + 1
    else:
        statut = "non mappé"
        nb_non_mappes = nb_non_mappes + 1

    # 3d. Compter les reads pour chaque FLAG
    # Avec l'option -e, on ne compte que les reads entièrement mappés.
    if entiers_seulement == False or statut == "entier":
        par_flag[flag] = par_flag.get(flag, 0) + 1

    # 3e. Les paires de reads
    if flag & 1 and not flag & 256 and not flag & 2048:
        if nom in en_attente:
            statut_du_partenaire = en_attente.pop(nom)
            deux_statuts = sorted([statut_du_partenaire, statut])
            categorie = deux_statuts[0] + " + " + deux_statuts[1]
            paires[categorie] = paires[categorie] + 1
        else:
            en_attente[nom] = statut

fichier.close()

# A partir d'ici le fichier est fermé : tout est dans les compteurs et les dictionnaires.

if nb_reads_total == 0:
    print("Aucun read trouvé dans le fichier", chemin)
    sys.exit(1)

if len(longueurs_reference) == 0:
    for cle in par_fenetre:
        fin_fenetre = cle[1] + taille_fenetre
        if fin_fenetre > longueurs_reference.get(cle[0], 0):
            longueurs_reference[cle[0]] = fin_fenetre

# Pour les pourcentages : on évite une division par zéro s'il n'y a aucun read mappé.
base_mappes = max(nb_mappes, 1)

#  ETAPE 4 : AFFICHER LE BILAN (rédigé pour des biologistes)

print("=" * 72)
print("BILAN DU MAPPING : fichier", chemin)
print("=" * 72)
print("Un read est un fragment d'ADN lu par le séquenceur. Le mapping place chaque")
print("read sur la séquence de référence. Ce bilan résume la qualité de ce placement.")
print()
for nom_reference in longueurs_reference:
    print(f'Référence décrite dans l\'en-tête : "{nom_reference}" ({longueurs_reference[nom_reference]} bases)')
print("Reads lus dans le fichier :", nb_reads_total)
if nb_lignes_ignorees > 0:
    print("Lignes incomplètes ignorées :", nb_lignes_ignorees)

# ---------------------------------------------------------------------
print()
print("-" * 72)
print("1. COMBIEN DE READS SONT MAPPES ?")
print("-" * 72)
print("Un read est mappé quand le logiciel a trouvé sa place sur la référence.")
print(f"  Reads mappés     : {nb_mappes:>8} ({100 * nb_mappes / nb_reads_total:.2f} %)")
print(f"  Reads non mappés : {nb_non_mappes:>8} ({100 * nb_non_mappes / nb_reads_total:.2f} %)")

# ---------------------------------------------------------------------
print()
print("-" * 72)
print("2. COMMENT LES READS SONT-ILS MAPPES ?")
print("-" * 72)

print()
print("2a. Le FLAG : un code qui décrit la situation de chaque read")
print("    (mappé ou non, 1er ou 2e read de la paire, brin, partenaire...).")
if entiers_seulement:
    print("    Option -e : seuls les reads entièrement mappés sont comptés ici.")
for flag in sorted(par_flag):
    sens = ""
    for valeur, texte in SENS_DES_BITS:
        if flag & valeur:
            if sens != "":
                sens = sens + ", "
            sens = sens + texte
    print(f"    FLAG {flag:>4} : {par_flag[flag]:>7} reads  ({sens})")

print()
print("2b. Le brin sur lequel les reads mappés se placent")
print(f"    Brin + : {nb_brin_plus} reads | Brin - : {nb_brin_moins} reads")
print(f"    Reads mappés dans une paire bien alignée (sens opposés, bonne distance) : {nb_bien_alignes}")

print()
print("2c. L'alignement de chaque read mappé (lu dans le CIGAR)")
print(f"    Reads entièrement mappés (toutes les bases collent à la référence) : {nb_entiers} ({100 * nb_entiers / base_mappes:.2f} % des reads mappés)")
print(f"    Reads partiellement mappés (une insertion, une délétion ou un bord ignoré) : {nb_partiels} ({100 * nb_partiels / base_mappes:.2f} %)")
print(f"        dont avec un bord non aligné (clipping S ou H) : {nb_avec_clipping}")
print(f"        dont avec au moins une insertion (I)           : {nb_avec_insertion}")
print(f"        dont avec au moins une délétion (D)            : {nb_avec_deletion}")
print("        (un même read peut cumuler plusieurs cas)")
print("    Détail des opérations lues dans tous les CIGAR :")
for lettre in "MIDNSHP=X":
    if lettre in nb_operations:
        print(f"        {lettre} : {nb_operations[lettre]:>8} opérations, {nb_bases[lettre]:>10} bases -> {NOM_OPERATIONS[lettre]}")

print()
print("2d. Les paires de reads, classées selon l'état de leurs deux reads")
print("    (entier = entièrement mappé, partiel = mappé en partie, non mappé)")
for categorie in sorted(paires):
    print(f"    {categorie:<24} : {paires[categorie]:>7} paires")
print("    Reads dont le partenaire est absent du fichier :", len(en_attente))

# ---------------------------------------------------------------------
print()
print("-" * 72)
print("3. OU LES READS SONT-ILS MAPPES ? (distribution le long du chromosome)")
print("-" * 72)
print("Le chromosome est découpé en fenêtres de", taille_fenetre, "bases. Pour chacune, on compte")
print("les reads mappés. Si les nombres sont proches, l'alignement est homogène.")

for nom_reference in longueurs_reference:
    longueur_reference = longueurs_reference[nom_reference]

    # Le nombre de reads de chaque fenêtre, y compris les fenêtres sans aucun read (0).
    valeurs = []
    for debut in range(0, longueur_reference, taille_fenetre):
        valeurs.append(par_fenetre.get((nom_reference, debut), 0))

    if len(valeurs) == 0:
        continue
    maximum = max(valeurs)
    minimum = min(valeurs)
    moyenne = sum(valeurs) / len(valeurs)

    print()
    print(f'Référence "{nom_reference}" : {sum(valeurs)} reads mappés, {len(valeurs)} fenêtres')
    print("(chaque # représente environ", max(1, round(maximum / 40)), "reads)")
    for numero in range(len(valeurs)):
        debut = numero * taille_fenetre + 1
        fin = min(debut + taille_fenetre - 1, longueur_reference)
        barre = "#" * round(40 * valeurs[numero] / maximum) if maximum > 0 else ""
        print(f"  {debut:>9} - {fin:>9} : {valeurs[numero]:>6} {barre}")

    print(f"  Moyenne : {moyenne:.0f} reads par fenêtre")
    print(f"  Minimum : {minimum} reads (fenêtre qui commence à la base {valeurs.index(minimum) * taille_fenetre + 1})")
    print(f"  Maximum : {maximum} reads (fenêtre qui commence à la base {valeurs.index(maximum) * taille_fenetre + 1})")
    if moyenne > 0:
        ecart = 100 * max(maximum - moyenne, moyenne - minimum) / moyenne
        print(f"  Écart maximal à la moyenne : {ecart:.1f} %")

# ---------------------------------------------------------------------
print()
print("-" * 72)
print("4. AVEC QUELLE QUALITE LES READS SONT-ILS MAPPES ?")
print("-" * 72)
print("La qualité de mapping (MAPQ) mesure la confiance dans la place trouvée : 60 = très")
print("sûr, 30 = environ 1 chance sur 1000 de se tromper, 0 = place très ambiguë.")
nb_avec_qualite = nb_mappes - nb_mapq_inconnue
print("Nombre de reads mappés par tranche de qualité :")
for tranche in sorted(par_tranche):
    print(f"    qualité de {tranche:>2} à {tranche + 9:>2} : {par_tranche[tranche]:>7} reads")
if nb_avec_qualite > 0:
    print(f"Qualité moyenne des reads mappés : {somme_mapq / nb_avec_qualite:.1f}")
    print(f"Avec le seuil de qualité {seuil} :")
    print(f"    qualité >= {seuil} : {nb_qualite_haute} reads ({100 * nb_qualite_haute / nb_avec_qualite:.1f} %)")
    print(f"    qualité <  {seuil} : {nb_qualite_basse} reads ({100 * nb_qualite_basse / nb_avec_qualite:.1f} %)")
if nb_mapq_inconnue > 0:
    print("Reads mappés dont la qualité n'est pas disponible (255) :", nb_mapq_inconnue)

# ---------------------------------------------------------------------
print()
print("-" * 72)
print("5. RESUME : LES READS MAL MAPPES")
print("-" * 72)
print(f"  Reads non mappés                              : {nb_non_mappes}")
print(f"  Reads partiellement mappés                    : {nb_partiels}")
print(f"  Paires : un read entier + un read non mappé   : {paires['entier + non mappé']}")
print(f"  Paires : un read entier + un read partiel     : {paires['entier + partiel']}")
print(f"  Reads mappés de qualité < {seuil:<3}                 : {nb_qualite_basse}")
print()
print("FIN DE L'ANALYSE")
