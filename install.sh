#!/bin/bash
# Script d'installation des dépendances pour le pipeline génomique
# Compatible macOS et Linux

set -e

echo "=========================================="
echo "PIPELINE GÉNOMIQUE - INSTALLATION"
echo "=========================================="

# Détection de l'OS
OS="$(uname -s)"
case "${OS}" in
    Linux*)     MACHINE=Linux;;
    Darwin*)    MACHINE=Mac;;
    *)          MACHINE="UNKNOWN:${OS}"
esac

echo "Système détecté: $MACHINE"

# Installation des dépendances Python
echo ""
echo "Installation des dépendances Python..."
if command -v pip3 &> /dev/null; then
    PIP_CMD="pip3"
elif command -v pip &> /dev/null; then
    PIP_CMD="pip"
else
    echo "Erreur: pip n'est pas installé"
    exit 1
fi

echo "Installation de Pillow et numpy..."
$PIP_CMD install --user Pillow numpy

# Installation des bibliothèques système
echo ""
echo "Installation des bibliothèques système..."

if [[ "$MACHINE" == "Mac" ]]; then
    echo "Installation sur macOS..."
    
    # Vérifier si Homebrew est installé
    if ! command -v brew &> /dev/null; then
        echo "Homebrew n'est pas installé. Installation..."
        /bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
    fi
    
    echo "Installation de libpng via Homebrew..."
    brew install libpng
    
elif [[ "$MACHINE" == "Linux" ]]; then
    echo "Installation sur Linux..."
    
    # Détecter la distribution
    if command -v apt-get &> /dev/null; then
        echo "Distribution basée sur Debian/Ubuntu détectée"
        sudo apt-get update
        sudo apt-get install -y libpng-dev zlib1g-dev gcc make
    elif command -v yum &> /dev/null; then
        echo "Distribution basée sur Red Hat détectée"
        sudo yum install -y libpng-devel zlib-devel gcc make
    elif command -v dnf &> /dev/null; then
        echo "Distribution avec dnf détectée"
        sudo dnf install -y libpng-devel zlib-devel gcc make
    else
        echo "Distribution Linux non reconnue. Installez manuellement:"
        echo "- libpng-dev (ou libpng-devel)"
        echo "- zlib-dev (ou zlib-devel)"
        echo "- gcc"
        echo "- make"
    fi
else
    echo "Système non supporté: $MACHINE"
    exit 1
fi

# Compilation du programme C
echo ""
echo "Compilation du programme C..."
if make clean && make; then
    echo "✓ Programme C compilé avec succès"
else
    echo "✗ Erreur lors de la compilation"
    exit 1
fi

# Test rapide
echo ""
echo "Test des installations..."

# Test Python
echo "Test des imports Python..."
python3 -c "import PIL; import numpy; print('✓ Python: Pillow et numpy OK')" || {
    echo "✗ Erreur: Problème avec les modules Python"
    exit 1
}

# Test programme C
if [[ -x "./genome_image_reader_fast" ]]; then
    echo "✓ Programme C compilé et exécutable"
else
    echo "✗ Programme C non trouvé ou non exécutable"
    exit 1
fi

echo ""
echo "=========================================="
echo "INSTALLATION TERMINÉE AVEC SUCCÈS !"
echo "=========================================="
echo ""
echo "Scripts disponibles :"
echo "  1. reconstruct_diploid_genome_parallel.py - Reconstruction VCF -> génome"
echo "  2. genome_to_image.py                     - Génome -> image PNG"
echo "  3. image_to_genome.py                     - Lecture image (Python)"
echo "  4. genome_image_reader_fast               - Lecture image (C, rapide)"
echo ""
echo "Consultez README.md pour les instructions d'utilisation."