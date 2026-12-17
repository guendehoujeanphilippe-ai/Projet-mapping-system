# Analyse d'un fichier de mapping SAM

Projet de l'unité d'enseignement HAI724I (Master 1 Bio-informatique, Université de Montpellier), réalisé par Jean-Philippe GUENDEHOU et Grace BAZABIDILA.

## Ce que fait le script

`mapping_jean_et_grace.py` lit un fichier de mapping au format SAM et répond à quatre questions :

1. Combien de reads sont mappés ?
2. Comment les reads et les paires de reads sont-ils mappés ? (FLAG, CIGAR, brin, reads entiers ou partiels, insertions, délétions)
3. Où sont-ils mappés ? (distribution le long du chromosome, par fenêtres)
4. Avec quelle qualité ? (qualité de mapping par tranche de 10, avec un seuil qu'on peut changer)

Le fichier est lu une seule fois. Le résultat est écrit en phrases, pour qu'on puisse le lire sans connaître le format SAM.

## Installation

Le script n'utilise que ce qui est fourni avec Python (`argparse`, `os`, `sys`). Il n'y a rien à installer, il faut seulement Python 3.6 ou plus récent.

1. Vérifier que Python est installé :
   ```bash
   python3 --version
   ```
   Sous Windows, la commande est `python --version`.

2. Récupérer le dépôt :
   ```bash
   git clone https://github.com/guendehoujeanphilippe-ai/Projet-mapping-system.git
   cd Projet-mapping-system
   ```
   Sans git, on peut aussi cliquer sur le bouton vert **Code** de la page GitHub, puis sur **Download ZIP**.

3. Mettre le fichier de données. Le fichier `mapping.sam` n'est pas dans le dépôt, il pèse environ 100 Mo. Il faut le copier dans le même dossier que le script, ou donner son chemin au moment de lancer le script.

## Utilisation

```bash
python3 mapping_jean_et_grace.py mapping.sam
```

Le nom du fichier SAM est obligatoire. Les options sont facultatives :

| Option | Rôle | Valeur par défaut |
|---|---|---|
| `-q`, `--seuil-qualite` | seuil de qualité de mapping | 30 |
| `-e`, `--entiers-seulement` | dans le tableau des FLAG, ne compter que les reads entièrement mappés | désactivée |
| `-w`, `--taille-fenetre` | taille des fenêtres de la distribution, en bases | 10000 |
| `-h`, `--help` | affiche l'aide | |

Quelques exemples :

```bash
python3 mapping_jean_et_grace.py mapping.sam -q 40
python3 mapping_jean_et_grace.py mapping.sam -e
python3 mapping_jean_et_grace.py mapping.sam -w 50000
python3 mapping_jean_et_grace.py mapping.sam -q 20 -e -w 5000 > bilan.txt
```

La dernière commande écrit le résultat dans le fichier `bilan.txt` au lieu de l'afficher à l'écran.

Sous Linux ou WSL, on peut aussi rendre le script exécutable et le lancer directement :

```bash
chmod +x mapping_jean_et_grace.py
./mapping_jean_et_grace.py mapping.sam
```

## Ce que le script affiche

Le résultat est découpé en cinq parties :

1. le nombre de reads mappés et non mappés ;
2. comment les reads sont mappés : chaque valeur de FLAG avec sa signification, le brin, les reads entiers et partiels (avec les insertions, les délétions et les bords non alignés), puis les paires classées selon l'état de leurs deux reads ;
3. la distribution des reads le long de la référence, fenêtre par fenêtre, avec une barre de `#`, la moyenne, le minimum et le maximum ;
4. le nombre de reads par tranche de qualité, la qualité moyenne, et la part des reads au-dessus et en dessous du seuil ;
5. un résumé des reads mal mappés.

Voici un extrait de ce qu'on obtient avec notre fichier :

```
1. COMBIEN DE READS SONT MAPPES ?
Un read est mappé quand le logiciel a trouvé sa place sur la référence.
  Reads mappés     :   350015 (99.63 %)
  Reads non mappés :     1315 (0.37 %)
```

## Définitions utilisées

- **Read mappé** : le bit 4 n'est pas dans le FLAG (`not flag & 4`).
- **Read entier** : read mappé dont le CIGAR est un nombre suivi de `M`, par exemple `100M`.
- **Read partiel** : read mappé dont le CIGAR contient autre chose (bord non aligné `S` ou `H`, insertion `I`, délétion `D`).
- **Paire** : deux reads qui ont le même nom. Les alignements secondaires (256) et supplémentaires (2048) sont mis de côté.

## Limites

Le script lit seulement le SAM en texte. Pour un fichier BAM, il faut d'abord le convertir, par exemple avec `samtools view -h fichier.bam > fichier.sam`.

## Auteurs

Jean-Philippe GUENDEHOU et Grace BAZABIDILA
