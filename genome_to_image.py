#!/usr/bin/env python3
"""
Script de génération d'image à partir du fichier génome diploïde
Convertit le fichier genome_diploid.txt.gz en image PNG avec codage couleur
Conforme aux spécifications détaillées dans specimage.md
"""

import argparse
import sys
import logging
import gzip
import json
import math
from datetime import datetime
from pathlib import Path
from typing import Dict, Tuple, List, Optional
from dataclasses import dataclass, asdict

try:
    from PIL import Image, ImageDraw, ImageFont, PngImagePlugin
    import numpy as np
    # Augmenter la limite de taille d'image pour les génomes très larges
    Image.MAX_IMAGE_PIXELS = None  # Supprimer la limite de sécurité
except ImportError:
    print("Error: Pillow and numpy are required. Install with: pip install Pillow numpy")
    sys.exit(1)


@dataclass
class GenomeMetadata:
    """Métadonnées du génome pour stockage dans l'image"""
    genome_version: str
    total_chromosomes: int
    pixels_per_separator: int
    chromosome_lengths: Dict[str, int]
    chromosome_start_pixels: Dict[str, int]
    sampling_rate: int
    color_scheme: Dict[str, str]
    variant_brightness_factor: float
    total_positions: int
    variant_positions: int
    image_width: int
    image_height: int
    creation_date: str


class GenomeImageGenerator:
    """Générateur d'image du génome diploïde"""
    
    def __init__(self, genome_file: str, output_image: str, log_file: str = None):
        """
        Initialise le générateur d'image
        
        Args:
            genome_file: Chemin vers le fichier genome_diploid.txt.gz
            output_image: Chemin vers l'image PNG de sortie
            log_file: Fichier de log optionnel
        """
        self.genome_file = genome_file
        self.output_image = output_image
        
        # Configuration du logging
        self.setup_logging(log_file)
        
        # Palette de couleurs pour les nucléotides
        self.color_map = {
            'A': (255, 179, 71),   # #FFB347 (orange clair) - Purine
            'G': (255, 215, 0),    # #FFD700 (jaune doré) - Purine
            'C': (135, 206, 235),  # #87CEEB (bleu ciel) - Pyrimidine
            'T': (152, 216, 200),  # #98D8C8 (turquoise) - Pyrimidine
            'N': (128, 128, 128),  # #808080 (gris) - Indéterminé
            '-': (0, 0, 0)         # #000000 (noir) - Délétion
        }
        
        # Paramètres visuels
        self.variant_brightness = 1.3
        self.reference_brightness = 0.7
        self.separator_color = (44, 44, 44)  # #2C2C2C (gris foncé)
        self.separator_width = 5
        
        # Statistiques
        self.stats = {
            'total_positions': 0,
            'variant_positions': 0,
            'reference_positions': 0,
            'chromosomes': {},
            'homozygous': 0,
            'heterozygous': 0
        }
        
    def setup_logging(self, log_file: Optional[str]):
        """Configure le système de logging"""
        handlers = [logging.StreamHandler(sys.stdout)]
        if log_file:
            handlers.append(logging.FileHandler(log_file))
            
        logging.basicConfig(
            level=logging.INFO,
            format='%(asctime)s - %(levelname)s - %(message)s',
            handlers=handlers
        )
        self.logger = logging.getLogger(__name__)
        
    def analyze_genome_file(self) -> Tuple[Dict[str, int], int]:
        """
        Analyse le fichier génome pour calculer les dimensions
        
        Returns:
            Tuple (chromosome_lengths, total_positions)
        """
        self.logger.info("Analyzing genome file for dimensions...")
        
        chromosome_lengths = {}
        total_positions = 0
        current_chrom = None
        
        # Ouvrir le fichier (gzippé ou non)
        if self.genome_file.endswith('.gz'):
            open_func = gzip.open
            mode = 'rt'
        else:
            open_func = open
            mode = 'r'
            
        with open_func(self.genome_file, mode) as f:
            for line_num, line in enumerate(f, 1):
                if line_num % 10000000 == 0:
                    self.logger.info(f"Analyzed {line_num:,} lines...")
                    
                parts = line.strip().split('|')
                if len(parts) != 4:
                    continue
                    
                chrom = parts[0]
                
                if chrom != current_chrom:
                    if current_chrom is not None:
                        self.logger.info(f"Chromosome {current_chrom}: {chromosome_lengths[current_chrom]:,} positions")
                    current_chrom = chrom
                    chromosome_lengths[chrom] = 0
                    
                chromosome_lengths[chrom] += 1
                total_positions += 1
                
        if current_chrom:
            self.logger.info(f"Chromosome {current_chrom}: {chromosome_lengths[current_chrom]:,} positions")
            
        self.logger.info(f"Total positions: {total_positions:,}")
        self.logger.info(f"Total chromosomes: {len(chromosome_lengths)}")
        
        return chromosome_lengths, total_positions
    
    def calculate_image_dimensions(self, total_positions: int, num_chromosomes: int) -> Tuple[int, int]:
        """
        Calcule les dimensions optimales de l'image
        
        Args:
            total_positions: Nombre total de positions
            num_chromosomes: Nombre de chromosomes
            
        Returns:
            Tuple (width, height)
        """
        # Ajouter l'espace pour les séparateurs
        separator_pixels = (num_chromosomes - 1) * self.separator_width
        total_pixels = total_positions + separator_pixels
        
        # Calcul des dimensions carrées approximatives
        optimal_width = math.sqrt(total_pixels)
        width = math.ceil(optimal_width)
        height = math.ceil(total_pixels / width)
        
        self.logger.info(f"Image dimensions: {width} x {height} ({total_pixels:,} total pixels)")
        
        return width, height
    
    def determine_color(self, base1: str, base2: str, is_variant: bool) -> Tuple[int, int, int]:
        """
        Détermine la couleur d'un pixel selon les bases et le statut variant
        
        Args:
            base1: Première base
            base2: Deuxième base
            is_variant: True si position variante
            
        Returns:
            Tuple RGB
        """
        color1 = self.color_map.get(base1, self.color_map['N'])
        color2 = self.color_map.get(base2, self.color_map['N'])
        
        # Déterminer la couleur finale
        if base1 == base2:  # Homozygote
            final_color = color1
            self.stats['homozygous'] += 1
        else:  # Hétérozygote - mélange des couleurs
            final_color = tuple((c1 + c2) // 2 for c1, c2 in zip(color1, color2))
            self.stats['heterozygous'] += 1
        
        # Ajuster la luminosité selon le statut variant
        if is_variant:
            # Augmenter la luminosité pour les variants
            final_color = tuple(min(255, int(c * self.variant_brightness)) for c in final_color)
        else:
            # Réduire la luminosité pour les positions de référence
            final_color = tuple(int(c * self.reference_brightness) for c in final_color)
            
        return final_color
    
    def generate_image(self):
        """Génère l'image du génome"""
        self.logger.info("Starting genome image generation...")
        
        # 1. Analyser le fichier pour connaître les dimensions
        chromosome_lengths, total_positions = self.analyze_genome_file()
        width, height = self.calculate_image_dimensions(total_positions, len(chromosome_lengths))
        
        # 2. Créer l'image
        self.logger.info("Creating image array...")
        image_array = np.zeros((height, width, 3), dtype=np.uint8)
        
        # 3. Traiter le fichier génome
        self.logger.info("Processing genome file...")
        
        current_pixel = 0
        current_chrom = None
        chromosome_start_pixels = {}
        
        # Ouvrir le fichier
        if self.genome_file.endswith('.gz'):
            open_func = gzip.open
            mode = 'rt'
        else:
            open_func = open
            mode = 'r'
            
        with open_func(self.genome_file, mode) as f:
            for line_num, line in enumerate(f, 1):
                if line_num % 10000000 == 0:
                    self.logger.info(f"Processed {line_num:,} lines...")
                    
                parts = line.strip().split('|')
                if len(parts) != 4:
                    continue
                    
                chrom, pos, bases, variant = parts
                is_variant = variant == '1'
                
                # Gestion des changements de chromosome
                if chrom != current_chrom:
                    if current_chrom is not None:
                        # Ajouter un séparateur
                        for i in range(self.separator_width):
                            if current_pixel < height * width:
                                y = current_pixel // width
                                x = current_pixel % width
                                if y < height:
                                    image_array[y, x] = self.separator_color
                                current_pixel += 1
                    
                    chromosome_start_pixels[chrom] = current_pixel
                    current_chrom = chrom
                    self.stats['chromosomes'][chrom] = {'positions': 0, 'variants': 0}
                    self.logger.info(f"Processing chromosome {chrom}...")
                
                # Traiter la position
                if len(bases) == 2:
                    base1, base2 = bases[0], bases[1]
                    color = self.determine_color(base1, base2, is_variant)
                    
                    # Placer le pixel dans l'image
                    if current_pixel < height * width:
                        y = current_pixel // width
                        x = current_pixel % width
                        if y < height:
                            image_array[y, x] = color
                        current_pixel += 1
                    
                    # Statistiques
                    self.stats['total_positions'] += 1
                    self.stats['chromosomes'][chrom]['positions'] += 1
                    
                    if is_variant:
                        self.stats['variant_positions'] += 1
                        self.stats['chromosomes'][chrom]['variants'] += 1
                    else:
                        self.stats['reference_positions'] += 1
        
        # 4. Convertir en image PIL
        self.logger.info("Converting to PIL Image...")
        image = Image.fromarray(image_array, 'RGB')
        
        # 5. Créer les métadonnées
        metadata = GenomeMetadata(
            genome_version="hg19",
            total_chromosomes=len(chromosome_lengths),
            pixels_per_separator=self.separator_width,
            chromosome_lengths=chromosome_lengths,
            chromosome_start_pixels=chromosome_start_pixels,
            sampling_rate=1,
            color_scheme={base: f"#{color[0]:02x}{color[1]:02x}{color[2]:02x}" 
                         for base, color in self.color_map.items()},
            variant_brightness_factor=self.variant_brightness,
            total_positions=self.stats['total_positions'],
            variant_positions=self.stats['variant_positions'],
            image_width=width,
            image_height=height,
            creation_date=datetime.now().isoformat()
        )
        
        # 6. Ajouter les métadonnées à l'image PNG
        pnginfo = PngImagePlugin.PngInfo()
        pnginfo.add_text("genome_metadata", json.dumps(asdict(metadata), indent=2))
        
        # Ajouter les statistiques détaillées
        pnginfo.add_text("genome_stats", json.dumps(self.stats, indent=2))
        
        # 7. Sauvegarder l'image
        self.logger.info(f"Saving image to {self.output_image}...")
        image.save(self.output_image, "PNG", pnginfo=pnginfo, optimize=True)
        
        # 8. Afficher les statistiques
        self.print_statistics()
        
    def print_statistics(self):
        """Affiche les statistiques de génération"""
        self.logger.info("=" * 60)
        self.logger.info("IMAGE GENERATION COMPLETED - STATISTICS")
        self.logger.info("=" * 60)
        self.logger.info(f"Total positions: {self.stats['total_positions']:,}")
        self.logger.info(f"Variant positions: {self.stats['variant_positions']:,}")
        self.logger.info(f"Reference positions: {self.stats['reference_positions']:,}")
        self.logger.info(f"Homozygous positions: {self.stats['homozygous']:,}")
        self.logger.info(f"Heterozygous positions: {self.stats['heterozygous']:,}")
        self.logger.info(f"Chromosomes processed: {len(self.stats['chromosomes'])}")
        
        # Statistiques par chromosome
        self.logger.info("\nPer-chromosome statistics:")
        for chrom, stats in self.stats['chromosomes'].items():
            variant_rate = (stats['variants'] / stats['positions'] * 100) if stats['positions'] > 0 else 0
            self.logger.info(f"  {chrom}: {stats['positions']:,} positions, "
                           f"{stats['variants']:,} variants ({variant_rate:.2f}%)")
        
        self.logger.info("=" * 60)
        self.logger.info(f"Image saved to: {self.output_image}")


def main():
    """Fonction principale"""
    parser = argparse.ArgumentParser(
        description="Génère une image PNG à partir du fichier génome diploïde",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Exemple d'utilisation:
    python genome_to_image.py \\
        --input genome_diploid.txt.gz \\
        --output genome_image.png \\
        --log generation.log
        
Le script génère une image PNG avec :
- Codage couleur des nucléotides (A=orange, G=jaune, C=bleu, T=turquoise)
- Luminosité augmentée pour les variants
- Séparateurs entre chromosomes
- Métadonnées intégrées dans l'image
        """
    )
    
    parser.add_argument(
        '--input', '-i',
        required=True,
        help='Fichier génome diploïde (genome_diploid.txt.gz)'
    )
    
    parser.add_argument(
        '--output', '-o',
        required=True,
        help='Fichier image PNG de sortie'
    )
    
    parser.add_argument(
        '--log', '-l',
        help='Fichier de log (optionnel)'
    )
    
    args = parser.parse_args()
    
    # Vérifier que le fichier d'entrée existe
    if not Path(args.input).exists():
        print(f"Error: Input file not found: {args.input}")
        sys.exit(1)
    
    # Créer et exécuter le générateur
    generator = GenomeImageGenerator(
        genome_file=args.input,
        output_image=args.output,
        log_file=args.log
    )
    
    try:
        generator.generate_image()
        print(f"\nSuccess! Image generated: {args.output}")
    except Exception as e:
        print(f"\nError during image generation: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()