#!/usr/bin/env python3
"""
Script de lecture inverse d'image génomique
Lit une image PNG générée par genome_to_image.py et extrait les informations génomiques
Conforme aux spécifications détaillées dans specimage.md
"""

import argparse
import sys
import logging
import json
import csv
from typing import Dict, Tuple, List, Optional, Union
from pathlib import Path
from dataclasses import dataclass

try:
    from PIL import Image
    import numpy as np
    # Augmenter la limite de taille d'image pour les génomes très larges
    Image.MAX_IMAGE_PIXELS = None  # Supprimer la limite de sécurité
except ImportError:
    print("Error: Pillow and numpy are required. Install with: pip install Pillow numpy")
    sys.exit(1)


@dataclass
class GenomeMetadata:
    """Métadonnées du génome extraites de l'image"""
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


class GenomeImageReader:
    """Lecteur d'image génomique"""
    
    def __init__(self, image_file: str, log_file: str = None):
        """
        Initialise le lecteur d'image
        
        Args:
            image_file: Chemin vers l'image PNG
            log_file: Fichier de log optionnel
        """
        self.image_file = image_file
        
        # Configuration du logging
        self.setup_logging(log_file)
        
        # Cache pour l'image et métadonnées
        self.image = None
        self.image_array = None
        self.metadata = None
        
        # Palette inverse des couleurs (RGB -> base)
        self.base_colors = {
            (255, 179, 71): 'A',   # #FFB347 (orange clair)
            (255, 215, 0): 'G',    # #FFD700 (jaune doré)
            (135, 206, 235): 'C',  # #87CEEB (bleu ciel)
            (152, 216, 200): 'T',  # #98D8C8 (turquoise)
            (128, 128, 128): 'N',  # #808080 (gris)
            (0, 0, 0): '-'         # #000000 (noir)
        }
        
        # Couleurs de base pour décomposition
        self.color_to_base = {
            'A': (255, 179, 71),
            'G': (255, 215, 0),
            'C': (135, 206, 235),
            'T': (152, 216, 200),
            'N': (128, 128, 128),
            '-': (0, 0, 0)
        }
        
        # Combinaisons possibles pour hétérozygotes
        self.possible_combinations = [
            ('A', 'C'), ('A', 'G'), ('A', 'T'),
            ('C', 'G'), ('C', 'T'), ('G', 'T'),
            ('A', 'N'), ('C', 'N'), ('G', 'N'), ('T', 'N'),
            ('A', '-'), ('C', '-'), ('G', '-'), ('T', '-')
        ]
        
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
        
    def load_image(self):
        """Charge l'image et les métadonnées"""
        if self.image is not None:
            return  # Déjà chargée
            
        self.logger.info(f"Loading image: {self.image_file}")
        
        try:
            # Ouvrir l'image sans la charger entièrement en mémoire
            self.image = Image.open(self.image_file)
            
            # Log des dimensions pour information
            width, height = self.image.size
            total_pixels = width * height
            self.logger.info(f"Image dimensions: {width} x {height} ({total_pixels:,} pixels)")
            
            # Ne pas charger le tableau numpy immédiatement pour économiser la mémoire
            # self.image_array sera chargé seulement si nécessaire
            self.image_array = None
            
            # Extraire les métadonnées
            if hasattr(self.image, 'text') and 'genome_metadata' in self.image.text:
                metadata_json = self.image.text['genome_metadata']
                metadata_dict = json.loads(metadata_json)
                self.metadata = GenomeMetadata(**metadata_dict)
                self.logger.info("Metadata loaded successfully")
            else:
                raise ValueError("No genome metadata found in image")
                
        except Exception as e:
            self.logger.error(f"Error loading image: {e}")
            raise
            
    def euclidean_distance(self, color1: Tuple[int, int, int], color2: Tuple[int, int, int]) -> float:
        """Calcule la distance euclidienne entre deux couleurs RGB"""
        return sum((c1 - c2) ** 2 for c1, c2 in zip(color1, color2)) ** 0.5
    
    def find_closest_color(self, target_color: Tuple[int, int, int]) -> str:
        """Trouve la base correspondant à la couleur la plus proche"""
        min_distance = float('inf')
        closest_base = 'N'
        
        for color, base in self.base_colors.items():
            distance = self.euclidean_distance(target_color, color)
            if distance < min_distance:
                min_distance = distance
                closest_base = base
                
        return closest_base
    
    def decompose_mixed_color(self, mixed_color: Tuple[int, int, int]) -> Tuple[str, str]:
        """
        Décompose une couleur mélangée en deux bases possibles
        
        Args:
            mixed_color: Couleur RGB à décomposer
            
        Returns:
            Tuple des deux bases les plus probables
        """
        best_bases = ('N', 'N')
        min_distance = float('inf')
        
        for base1, base2 in self.possible_combinations:
            color1 = self.color_to_base[base1]
            color2 = self.color_to_base[base2]
            
            # Calculer la couleur théorique du mélange
            theoretical_color = tuple((c1 + c2) // 2 for c1, c2 in zip(color1, color2))
            
            # Calculer la distance avec la couleur observée
            distance = self.euclidean_distance(mixed_color, theoretical_color)
            
            if distance < min_distance:
                min_distance = distance
                best_bases = (base1, base2)
                
        return best_bases
    
    def normalize_brightness(self, color: Tuple[int, int, int], factor: float) -> Tuple[int, int, int]:
        """
        Normalise la luminosité d'une couleur
        
        Args:
            color: Couleur RGB
            factor: Facteur de normalisation
            
        Returns:
            Couleur normalisée
        """
        return tuple(min(255, max(0, int(c / factor))) for c in color)
    
    def decode_pixel(self, x: int, y: int) -> Tuple[str, str, bool]:
        """
        Décode un pixel en bases et statut variant
        
        Args:
            x, y: Coordonnées du pixel
            
        Returns:
            Tuple (base1, base2, is_variant)
        """
        if self.image is None:
            self.load_image()
            
        # Vérifier les limites
        if y >= self.image.height or x >= self.image.width:
            raise ValueError(f"Pixel coordinates ({x}, {y}) out of bounds")
        
        # Lire seulement le pixel nécessaire pour économiser la mémoire
        try:
            # Créer une petite région autour du pixel (1x1)
            crop_box = (x, y, x + 1, y + 1)
            pixel_crop = self.image.crop(crop_box)
            pixel_rgb = pixel_crop.getpixel((0, 0))
            
            # Assurer que c'est un tuple RGB
            if isinstance(pixel_rgb, int):  # Image en niveaux de gris
                pixel_rgb = (pixel_rgb, pixel_rgb, pixel_rgb)
            elif len(pixel_rgb) == 4:  # RGBA
                pixel_rgb = pixel_rgb[:3]  # Ignorer le canal alpha
                
        except Exception as e:
            self.logger.error(f"Error reading pixel at ({x}, {y}): {e}")
            raise
        
        # Calculer la luminosité moyenne
        brightness = sum(pixel_rgb) / 3
        
        # Détecter si c'est un variant (luminosité élevée)
        reference_brightness = sum(self.color_to_base['A']) / 3 * 0.7  # Brightness de référence
        variant_threshold = reference_brightness * 1.2
        
        is_variant = brightness > variant_threshold
        
        # Normaliser la couleur pour retrouver les bases originales
        if is_variant:
            normalized_color = self.normalize_brightness(pixel_rgb, self.metadata.variant_brightness_factor)
        else:
            normalized_color = self.normalize_brightness(pixel_rgb, 0.7)
        
        # Vérifier si c'est une couleur pure (homozygote)
        closest_base = self.find_closest_color(normalized_color)
        if self.euclidean_distance(normalized_color, self.color_to_base[closest_base]) < 20:
            # Couleur proche d'une base pure
            return closest_base, closest_base, is_variant
        else:
            # Couleur mélangée (hétérozygote)
            base1, base2 = self.decompose_mixed_color(normalized_color)
            return base1, base2, is_variant
    
    def position_to_pixel(self, chromosome: str, position: int) -> Tuple[int, int]:
        """
        Convertit une position génomique en coordonnées pixel
        
        Args:
            chromosome: Nom du chromosome
            position: Position sur le chromosome (1-based)
            
        Returns:
            Tuple (x, y) des coordonnées pixel
        """
        if self.metadata is None:
            self.load_image()
            
        # Validation
        if chromosome not in self.metadata.chromosome_lengths:
            raise ValueError(f"Chromosome {chromosome} not found")
            
        if position > self.metadata.chromosome_lengths[chromosome] or position < 1:
            raise ValueError(f"Position {position} out of range for chromosome {chromosome}")
        
        # Calcul de l'offset
        chrom_start = self.metadata.chromosome_start_pixels[chromosome]
        pos_offset = position - 1  # Conversion 1-based vers 0-based
        
        # Position linéaire dans l'image
        linear_position = chrom_start + pos_offset
        
        # Conversion en coordonnées 2D
        x = linear_position % self.metadata.image_width
        y = linear_position // self.metadata.image_width
        
        return x, y
    
    def read_position(self, chromosome: str, position: int) -> Tuple[str, str, bool]:
        """
        Lit une position génomique spécifique
        
        Args:
            chromosome: Nom du chromosome
            position: Position sur le chromosome
            
        Returns:
            Tuple (base1, base2, is_variant)
        """
        try:
            x, y = self.position_to_pixel(chromosome, position)
            return self.decode_pixel(x, y)
        except Exception as e:
            self.logger.error(f"Error reading {chromosome}:{position}: {e}")
            raise
    
    def read_region(self, chromosome: str, start_pos: int, end_pos: int) -> List[Tuple[int, str, str, bool]]:
        """
        Lit une région génomique
        
        Args:
            chromosome: Nom du chromosome
            start_pos: Position de début
            end_pos: Position de fin
            
        Returns:
            Liste de tuples (position, base1, base2, is_variant)
        """
        results = []
        for pos in range(start_pos, end_pos + 1):
            try:
                base1, base2, is_variant = self.read_position(chromosome, pos)
                results.append((pos, base1, base2, is_variant))
            except Exception as e:
                self.logger.warning(f"Skipping position {pos}: {e}")
                
        return results
    
    def interactive_mode(self):
        """Mode interactif pour interroger l'image"""
        self.logger.info("Starting interactive mode. Type 'quit' to exit.")
        
        while True:
            try:
                chromosome = input("\nEnter chromosome (or 'quit'): ").strip()
                if chromosome.lower() == 'quit':
                    break
                    
                position = input("Enter position: ").strip()
                position = int(position)
                
                base1, base2, is_variant = self.read_position(chromosome, position)
                
                print(f"\nResult: Chromosome {chromosome}, Position {position}")
                print(f"Base 1: {base1}")
                print(f"Base 2: {base2}")
                print(f"Variant: {'Yes' if is_variant else 'No'}")
                print(f"Genotype: {base1}{base2}")
                
            except KeyboardInterrupt:
                break
            except Exception as e:
                print(f"Error: {e}")
                
        print("Goodbye!")
    
    def batch_mode(self, input_file: str, output_file: str, output_format: str = 'csv'):
        """
        Mode batch pour traiter un fichier de positions
        
        Args:
            input_file: Fichier CSV d'entrée avec colonnes chr,pos
            output_file: Fichier de sortie
            output_format: Format de sortie ('csv', 'json', 'vcf')
        """
        self.logger.info(f"Processing batch file: {input_file}")
        
        results = []
        
        with open(input_file, 'r') as f:
            reader = csv.DictReader(f)
            for row in reader:
                try:
                    chrom = row['chr']
                    pos = int(row['pos'])
                    
                    base1, base2, is_variant = self.read_position(chrom, pos)
                    
                    results.append({
                        'chr': chrom,
                        'pos': pos,
                        'base1': base1,
                        'base2': base2,
                        'variant': int(is_variant),
                        'genotype': f"{base1}{base2}"
                    })
                    
                except Exception as e:
                    self.logger.error(f"Error processing {row}: {e}")
                    
        # Écrire les résultats
        if output_format == 'csv':
            with open(output_file, 'w', newline='') as f:
                writer = csv.DictWriter(f, fieldnames=['chr', 'pos', 'base1', 'base2', 'variant', 'genotype'])
                writer.writeheader()
                writer.writerows(results)
        elif output_format == 'json':
            with open(output_file, 'w') as f:
                json.dump(results, f, indent=2)
        else:
            raise ValueError(f"Unsupported output format: {output_format}")
            
        self.logger.info(f"Results written to: {output_file}")
    
    def print_metadata(self):
        """Affiche les métadonnées de l'image"""
        if self.metadata is None:
            self.load_image()
            
        print("=" * 60)
        print("GENOME IMAGE METADATA")
        print("=" * 60)
        print(f"Genome version: {self.metadata.genome_version}")
        print(f"Total chromosomes: {self.metadata.total_chromosomes}")
        print(f"Total positions: {self.metadata.total_positions:,}")
        print(f"Variant positions: {self.metadata.variant_positions:,}")
        print(f"Image dimensions: {self.metadata.image_width} x {self.metadata.image_height}")
        print(f"Creation date: {self.metadata.creation_date}")
        print(f"Sampling rate: {self.metadata.sampling_rate}")
        
        print("\nChromosome lengths:")
        for chrom, length in self.metadata.chromosome_lengths.items():
            print(f"  {chrom}: {length:,} positions")
            
        print("=" * 60)


def main():
    """Fonction principale"""
    parser = argparse.ArgumentParser(
        description="Lit une image génomique PNG et extrait les informations",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Modes d'utilisation:

1. Mode interactif:
    python image_to_genome.py --image genome_image.png --interactive

2. Mode batch:
    python image_to_genome.py --image genome_image.png --batch input.csv --output results.csv

3. Lecture d'une position:
    python image_to_genome.py --image genome_image.png --chr 1 --pos 13868

4. Lecture d'une région:
    python image_to_genome.py --image genome_image.png --chr 1 --start 1000 --end 2000 --output region.csv

Format du fichier batch (CSV):
    chr,pos
    1,13868
    2,45678
    X,12345
        """
    )
    
    parser.add_argument(
        '--image', '-i',
        required=True,
        help='Fichier image PNG génomique'
    )
    
    parser.add_argument(
        '--interactive',
        action='store_true',
        help='Mode interactif'
    )
    
    parser.add_argument(
        '--batch', '-b',
        help='Fichier CSV d\'entrée pour mode batch'
    )
    
    parser.add_argument(
        '--chr', '-c',
        help='Chromosome pour lecture simple'
    )
    
    parser.add_argument(
        '--pos', '-p',
        type=int,
        help='Position pour lecture simple'
    )
    
    parser.add_argument(
        '--start',
        type=int,
        help='Position de début pour lecture de région'
    )
    
    parser.add_argument(
        '--end',
        type=int,
        help='Position de fin pour lecture de région'
    )
    
    parser.add_argument(
        '--output', '-o',
        help='Fichier de sortie'
    )
    
    parser.add_argument(
        '--format', '-f',
        choices=['csv', 'json'],
        default='csv',
        help='Format de sortie (défaut: csv)'
    )
    
    parser.add_argument(
        '--metadata', '-m',
        action='store_true',
        help='Afficher les métadonnées de l\'image'
    )
    
    parser.add_argument(
        '--log', '-l',
        help='Fichier de log (optionnel)'
    )
    
    args = parser.parse_args()
    
    # Vérifier que le fichier image existe
    if not Path(args.image).exists():
        print(f"Error: Image file not found: {args.image}")
        sys.exit(1)
    
    # Créer le lecteur
    reader = GenomeImageReader(
        image_file=args.image,
        log_file=args.log
    )
    
    try:
        # Afficher les métadonnées si demandé
        if args.metadata:
            reader.print_metadata()
            return
        
        # Mode interactif
        if args.interactive:
            reader.interactive_mode()
            return
        
        # Mode batch
        if args.batch:
            if not args.output:
                print("Error: Output file required for batch mode")
                sys.exit(1)
            reader.batch_mode(args.batch, args.output, args.format)
            return
        
        # Lecture d'une position simple
        if args.chr and args.pos:
            base1, base2, is_variant = reader.read_position(args.chr, args.pos)
            print(f"Chromosome {args.chr}, Position {args.pos}:")
            print(f"  Base 1: {base1}")
            print(f"  Base 2: {base2}")
            print(f"  Variant: {'Yes' if is_variant else 'No'}")
            print(f"  Genotype: {base1}{base2}")
            return
        
        # Lecture d'une région
        if args.chr and args.start and args.end:
            if not args.output:
                print("Error: Output file required for region reading")
                sys.exit(1)
            
            results = reader.read_region(args.chr, args.start, args.end)
            
            with open(args.output, 'w', newline='') as f:
                writer = csv.writer(f)
                writer.writerow(['pos', 'base1', 'base2', 'variant', 'genotype'])
                for pos, base1, base2, is_variant in results:
                    writer.writerow([pos, base1, base2, int(is_variant), f"{base1}{base2}"])
                    
            print(f"Region {args.chr}:{args.start}-{args.end} saved to {args.output}")
            return
        
        # Si aucun mode spécifié, afficher l'aide
        parser.print_help()
        
    except Exception as e:
        print(f"\nError: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()