# Pipeline Génomique Complet
## De VCF à Image : Traitement et Visualisation du Génome Humain

### 🧬 Vue d'ensemble

Ce pipeline transforme des fichiers VCF (variants génomiques) en images PNG exploitables, permettant une visualisation et une analyse rapide de génomes diploïdes complets.

**Pipeline complet :**
```
Fichiers VCF → Génome Diploïde → Image PNG → Exploitation/Requêtes
```

---

## 📁 Structure des Fichiers

### Scripts du Pipeline

| Fichier | Description | Usage |
|---------|-------------|-------|
| `reconstruct_diploid_genome_parallel.py` | Reconstruction génome depuis VCF | VCF → Génome complet |
| `genome_to_image.py` | Génération d'image PNG | Génome → Image |
| `image_to_genome.py` | Lecture d'image (Python) | Image → Données |
| `genome_image_reader_optimized.c` | Lecteur C ultra-rapide | Image → Données (3x plus rapide) |
| `Makefile` | Compilation programme C | Build automatisé |
| `install.sh` | Installation dépendances | Setup complet |

### Format du Génome Diploïde

Le fichier `genome_diploid.txt.gz` utilise le format suivant :
```
chromosome|position|XX|V
```

**Exemple :**
```
1|10492|CT|1    # Chromosome 1, position 10492, bases C/T, variant
1|10493|CC|0    # Chromosome 1, position 10493, bases C/C, référence
1|10494|AA|0    # Chromosome 1, position 10494, bases A/A, référence
...
M|410|TT|1      # Chromosome mitochondrial, position 410, bases T/T, variant
```

**Colonnes :**
- **chromosome** : Numéro/nom du chromosome (1, 2, ..., 22, X, Y, M)
- **position** : Position sur le chromosome (1-indexed, basé sur hg19)
- **XX** : Deux bases du génome diploïde (première et deuxième copie)
- **V** : Flag variant (1 = position variante, 0 = position de référence)

---

## 🗺️ Génome de Référence hg19

### Caractéristiques Techniques

**Build :** Human Genome Build 37 (hg19/GRCh37)
- **Date de release :** Février 2009
- **Organisme de référence :** Genome Reference Consortium

### Tailles des Chromosomes

| Chromosome | Taille (bases) | Pourcentage |
|------------|----------------|-------------|
| 1 | 249,250,621 | 8.04% |
| 2 | 243,199,373 | 7.85% |
| 3 | 198,022,430 | 6.39% |
| 4 | 191,154,276 | 6.17% |
| 5 | 180,915,260 | 5.84% |
| 6 | 171,115,067 | 5.52% |
| 7 | 159,138,663 | 5.14% |
| 8 | 146,364,022 | 4.72% |
| 9 | 141,213,431 | 4.56% |
| 10 | 135,534,747 | 4.37% |
| 11 | 135,006,516 | 4.36% |
| 12 | 133,851,895 | 4.32% |
| 13 | 115,169,878 | 3.72% |
| 14 | 107,349,540 | 3.47% |
| 15 | 102,531,392 | 3.31% |
| 16 | 90,354,753 | 2.92% |
| 17 | 81,195,210 | 2.62% |
| 18 | 78,077,248 | 2.52% |
| 19 | 59,128,983 | 1.91% |
| 20 | 63,025,520 | 2.03% |
| 21 | 48,129,895 | 1.55% |
| 22 | 51,304,566 | 1.66% |
| X | 155,270,560 | 5.01% |
| Y | 59,373,566 | 1.92% |
| M | 16,571 | < 0.01% |

**Total :** 3,095,693,983 bases (~3.1 milliards)

---

## 🖼️ Visualisation du Génome

### Vue d'Ensemble de l'Image Génomique

<p align="center">
  <img src="genompng.jpg" alt="Vue globale du génome" width="600">
</p>

*Vue d'ensemble de l'image génomique complète (55,639 × 55,639 pixels). Chaque ligne représente une partie du génome, avec des séparateurs gris foncés entre les chromosomes. La dominance de la couleur olive/marron correspond aux positions de référence (luminosité réduite).*

### Zoom sur les Pixels Individuels

<p align="center">
  <img src="genzoom.jpg" alt="Zoom sur les pixels" width="600">
</p>

*Zoom sur les pixels individuels montrant le codage couleur des nucléotides. Chaque pixel représente une position génomique avec ses deux bases diploïdes. Les points plus brillants correspondent aux variants (V=1), les zones plus ternes aux positions de référence (V=0).*

### Interprétation des Images

**Image globale (genompng.jpg) :**
- **Lignes horizontales foncées** : Séparateurs entre chromosomes (5 pixels de largeur)
- **Texture uniforme** : Dominance des positions de référence (99.86% du génome)
- **Couleur olive/marron** : Mélange visuel des bases A/T/G/C à luminosité réduite (70%)
- **Structure linéaire** : Le génome "déroulé" ligne par ligne de gauche à droite

**Image zoomée (genzoom.jpg) :**
- **Points orange/jaune** : Bases A et G (purines) 
- **Points bleu/turquoise** : Bases C et T (pyrimidines)
- **Points brillants dispersés** : Variants génétiques (4.2M sur 3.1B positions = 0.14%)
- **Fond terni** : Positions de référence avec luminosité réduite
- **Mélange de couleurs** : Positions hétérozygotes (deux bases différentes)

---

## 🎨 Codage Couleur de l'Image

### Palette des Nucléotides

| Base | Couleur | Code Hex | Type |
|------|---------|----------|------|
| A (Adénine) | 🟧 Orange clair | #FFB347 | Purine |
| G (Guanine) | 🟨 Jaune doré | #FFD700 | Purine |
| C (Cytosine) | 🔵 Bleu ciel | #87CEEB | Pyrimidine |
| T (Thymine) | 🟦 Turquoise | #98D8C8 | Pyrimidine |
| N (Indéterminé) | ⚫ Gris | #808080 | - |
| - (Délétion) | ⬛ Noir | #000000 | - |

### Encodage Visuel

- **Homozygote (AA, GG, CC, TT)** : Couleur pure de la base
- **Hétérozygote (AG, CT, etc.)** : Mélange des deux couleurs
- **Variants (V=1)** : Luminosité augmentée de 30%
- **Référence (V=0)** : Luminosité réduite à 70%
- **Séparateurs chromosomes** : Bandes grises foncées (5 pixels)

---

## ⚡ Performances et Tailles

### Tailles de Fichiers (Génome Humain Complet)

| Fichier | Taille | Description |
|---------|---------|-------------|
| `hg19.fa` | ~3.0 GB | Génome de référence |
| `snp.vcf` | ~500 MB | Variants SNP |
| `indel.vcf` | ~100 MB | Variants INDEL |
| `genome_diploid.txt` | ~12-15 GB | Génome diploïde (texte) |
| `genome_diploid.txt.gz` | ~3-4 GB | Génome diploïde (compressé) |
| `genome.png` | ~800 MB - 2 GB | Image PNG du génome |

### Vitesses de Traitement

**Machine de référence : 8 cœurs, 96 GB RAM**

#### 1. Reconstruction VCF → Génome

| Version | Temps | Utilisation CPU |
|---------|--------|----------------|
| Séquentielle | 30-60 min | 1 cœur (12.5%) |
| **Parallèle (recommandée)** | **5-10 min** | **8 cœurs (100%)** |

```bash
# Temps moyen : 7 minutes
python reconstruct_diploid_genome_parallel.py \
    --reference hg19.fa \
    --snp snp.vcf \
    --indel indel.vcf \
    --output genome_diploid.txt.gz \
    --workers 8
```

#### 2. Génération Génome → Image

| Taille génome | Temps | RAM utilisée |
|---------------|--------|--------------|
| 100K positions | ~5 sec | ~100 MB |
| 1M positions | ~30 sec | ~500 MB |
| **3.1B positions (complet)** | **15-25 min** | **4-8 GB** |

```bash
# Temps moyen : 18 minutes
python genome_to_image.py \
    --input genome_diploid.txt.gz \
    --output genome_image.png
```

#### 3. Exploitation Image → Requêtes

**Lecture d'une position unique :**

| Langage | Temps | Amélioration |
|---------|--------|--------------|
| Python | ~57 sec | Baseline |
| **C optimisé** | **~18 sec** | **3.2x plus rapide** |

**Mode batch (100 positions) :**

| Langage | Temps | Positions/sec |
|---------|--------|---------------|
| Python | ~95 min | 1.1 pos/sec |
| **C optimisé** | **~30 min** | **3.3 pos/sec** |

---

## 🚀 Installation et Usage

### Installation Automatique

```bash
# Installation complète
./install.sh
```

### Installation Manuelle

**1. Dépendances Python :**
```bash
pip install Pillow numpy
```

**2. Bibliothèques système :**

macOS (Homebrew) :
```bash
brew install libpng
```

Ubuntu/Debian :
```bash
sudo apt-get install libpng-dev zlib1g-dev gcc make
```

**3. Compilation programme C :**
```bash
make clean && make
```

---

## 📋 Guide d'Utilisation

### Étape 1 : Reconstruction du Génome

**Fichiers requis :**
- `hg19.fa` - Génome de référence
- `snp.vcf` - Variants SNP
- `indel.vcf` - Variants INDEL

```bash
# Reconstruction parallélisée (recommandée)
python reconstruct_diploid_genome_parallel.py \
    --reference hg19.fa \
    --snp snp.vcf \
    --indel indel.vcf \
    --output genome_diploid.txt.gz \
    --workers 7 \
    --log reconstruction.log
```

### Étape 2 : Génération de l'Image

```bash
python genome_to_image.py \
    --input genome_diploid.txt.gz \
    --output genome_image.png \
    --log generation.log
```

### Étape 3 : Exploitation de l'Image

#### Version Python (Complète)

**Position unique :**
```bash
python image_to_genome.py --image genome_image.png --chr 1 --pos 11854476
```

**Mode interactif :**
```bash
python image_to_genome.py --image genome_image.png --interactive
```

**Mode batch :**
```bash
# Créer positions.csv avec colonnes: chr,pos
python image_to_genome.py \
    --image genome_image.png \
    --batch positions.csv \
    --output results.csv
```

#### Version C (Ultra-Rapide)

**Compilation :**
```bash
make  # Crée l'exécutable genome_image_reader_fast
```

**Usage :**
```bash
# Position unique (18 secondes vs 57 avec Python)
./genome_image_reader_fast -i genome_image.png -c 1 -p 11854476

# Mode batch (3x plus rapide)
./genome_image_reader_fast -i genome_image.png -b positions.csv -o results.csv

# Mode interactif
./genome_image_reader_fast -i genome_image.png -I

# Métadonnées
./genome_image_reader_fast -i genome_image.png -m
```

---

## 🔬 Cas d'Usage Avancés

### Analyse Visuelle de l'Image Génomique

L'image générée permet une **analyse visuelle immédiate** du génome :

**Détection de régions d'intérêt :**
- **Zones avec clusters de pixels brillants** : Régions hypervariables
- **Alternance de couleurs** : Séquences répétées ou motifs
- **Changements de texture** : Frontières entre régions géniques et intergéniques
- **Séparateurs** : Transitions entre chromosomes

**Applications cliniques potentielles :**
- Visualisation rapide de la charge mutationnelle globale
- Identification visuelle de larges réarrangements chromosomiques
- Comparaison rapide entre individus (superposition d'images)
- Détection d'anomalies dans la distribution des variants

### Analyse de Régions Spécifiques

```bash
# Analyser une région de 10kb sur le chromosome 1
python image_to_genome.py \
    --image genome_image.png \
    --chr 1 \
    --start 1000000 \
    --end 1010000 \
    --output region_chr1.csv
```

### Batch Processing de Milliers de Positions

```bash
# Préparer le fichier positions.csv
echo "chr,pos" > positions.csv
for i in {1..10000}; do
    echo "1,$((RANDOM * 1000000))" >> positions.csv
done

# Traitement ultra-rapide avec C
./genome_image_reader_fast -i genome_image.png -b positions.csv -o massive_results.csv
```

### Comparaison Performance Python vs C

```bash
# Test avec même fichier de positions
time python image_to_genome.py --image genome_image.png --batch test.csv --output py_results.csv
time ./genome_image_reader_fast -i genome_image.png -b test.csv -o c_results.csv

# Vérification identité des résultats
diff py_results.csv c_results.csv
```

---

## 🧮 Métriques de Performance Détaillées

### Test Réel (Image 3.1 milliards de pixels)

**Configuration :** MacBook Pro M2, 8 cœurs, 96 GB RAM

| Opération | Python | C optimisé | Gain |
|-----------|--------|------------|------|
| Lecture 1 position | 57.3 sec | 17.8 sec | **3.2x** |
| Lecture 8 positions | 95.2 min | 29.6 min | **3.2x** |
| Chargement métadonnées | 56.8 sec | 0.04 sec | **1420x** |
| Utilisation mémoire | ~8 GB | ~50 MB | **160x moins** |

### Scalabilité

| Taille image | Positions/sec (C) | RAM requise |
|--------------|-------------------|-------------|
| 1M pixels | 850 pos/sec | ~10 MB |
| 100M pixels | 120 pos/sec | ~25 MB |
| **3.1B pixels** | **3.3 pos/sec** | **~50 MB** |

---

## 🔧 Dépannage

### Erreurs Communes

**"Image size exceeds limit" :**
- Solution intégrée dans les scripts
- La limite PIL est automatiquement supprimée

**"libpng not found" :**
```bash
# macOS
brew install libpng

# Ubuntu
sudo apt-get install libpng-dev
```

**Manque de mémoire :**
- Réduire le nombre de workers : `--workers 4`
- Utiliser la version C pour l'exploitation

**Positions non trouvées :**
- Vérifier les noms de chromosomes (1 vs chr1)
- Vérifier les coordonnées hg19

---

## 📊 Statistiques d'Exemple

### Génome Test (Votre Image)

- **Dimensions :** 55,639 × 55,639 pixels
- **Positions totales :** 3,095,693,983
- **Positions variantes :** 4,232,998 (0.14%)
- **Taux de variation :** Très faible (individu proche référence)
- **Chromosomes :** 25 (1-22, X, Y, M)

### Distribution des Variants

| Type | Pourcentage |
|------|-------------|
| Homozygote référence | ~99.86% |
| Hétérozygote | ~0.12% |
| Homozygote alternatif | ~0.02% |

---

## 🏆 Avantages du Pipeline

✅ **Complet** : VCF → Génome → Image → Exploitation  
✅ **Rapide** : Version C 3x plus rapide que Python  
✅ **Scalable** : Traitement parallélisé sur tous les cœurs  
✅ **Efficace** : Compression automatique, gestion mémoire optimisée  
✅ **Robuste** : Gestion d'images de plusieurs milliards de pixels  
✅ **Flexible** : Modes interactif, batch, et par région  

Ce pipeline représente une solution complète et optimisée pour l'analyse de génomes humains à grande échelle.