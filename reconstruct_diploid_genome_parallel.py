#!/usr/bin/env python3
"""
Script de reconstruction du génome diploïde à partir de fichiers VCF et d'un génome de référence
Version parallélisée pour traitement multi-coeurs
Conforme aux spécifications détaillées dans spec.md
"""

import argparse
import sys
import logging
from collections import defaultdict
from typing import Dict, Tuple, List, Optional
import gzip
import re
from dataclasses import dataclass
from pathlib import Path
import multiprocessing as mp
from functools import partial
import tempfile
import os


@dataclass
class Variant:
    """Structure pour stocker les informations d'un variant"""
    chrom: str
    pos: int
    ref: str
    alt: str
    genotype: str
    variant_type: str  # 'SNP' or 'INDEL'
    source: str  # 'snp.vcf' or 'indel.vcf'


class DiploidGenomeReconstructor:
    def __init__(self, reference_file: str, snp_vcf: str, indel_vcf: str, 
                 output_file: str, log_file: str = None, num_workers: int = None):
        """
        Initialise le reconstructeur de génome diploïde
        
        Args:
            reference_file: Chemin vers le fichier FASTA de référence (hg19.fa)
            snp_vcf: Chemin vers le fichier VCF des SNPs
            indel_vcf: Chemin vers le fichier VCF des INDELs
            output_file: Chemin vers le fichier de sortie
            log_file: Chemin vers le fichier de log (optionnel)
            num_workers: Nombre de processus parallèles (par défaut: nombre de CPU)
        """
        self.reference_file = reference_file
        self.snp_vcf = snp_vcf
        self.indel_vcf = indel_vcf
        self.output_file = output_file
        self.num_workers = num_workers or mp.cpu_count()
        
        # Configuration du logging
        self.setup_logging(log_file)
        
        # Structure pour stocker les variants par chromosome et position
        self.variants: Dict[str, Dict[int, Variant]] = defaultdict(dict)
        
        # Statistiques globales (thread-safe avec Manager)
        manager = mp.Manager()
        self.stats = manager.dict({
            'total_positions': 0,
            'snps_processed': 0,
            'indels_processed': 0,
            'conflicts': 0,
            'missing_genotypes': 0,
            'variant_positions': 0,
            'reference_positions': 0
        })
        
        # Répertoire temporaire pour les fichiers intermédiaires
        self.temp_dir = tempfile.mkdtemp(prefix="diploid_")
        self.logger.info(f"Using temporary directory: {self.temp_dir}")
        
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
        
    def normalize_chromosome(self, chrom: str) -> str:
        """
        Normalise les noms de chromosomes
        chr1 -> 1, chrX -> X, chrM -> M, etc.
        """
        if chrom.startswith('chr'):
            chrom = chrom[3:]
        
        # Ignorer les chromosomes alternatifs
        if '_' in chrom or chrom.endswith('random'):
            return None
            
        return chrom
    
    def parse_vcf(self, vcf_file: str, variant_type: str) -> None:
        """
        Parse un fichier VCF et stocke les variants
        
        Args:
            vcf_file: Chemin vers le fichier VCF
            variant_type: Type de variant ('SNP' ou 'INDEL')
        """
        self.logger.info(f"Parsing {variant_type} file: {vcf_file}")
        
        # Déterminer si le fichier est compressé
        if vcf_file.endswith('.gz'):
            open_func = gzip.open
            mode = 'rt'
        else:
            open_func = open
            mode = 'r'
            
        try:
            with open_func(vcf_file, mode) as f:
                for line in f:
                    # Ignorer les lignes d'en-tête
                    if line.startswith('#'):
                        continue
                        
                    fields = line.strip().split('\t')
                    if len(fields) < 10:  # VCF doit avoir au moins 10 colonnes
                        continue
                        
                    chrom = self.normalize_chromosome(fields[0])
                    if not chrom:
                        continue
                        
                    pos = int(fields[1])
                    ref = fields[3]
                    alt = fields[4]
                    
                    # Extraire le génotype du champ FORMAT
                    format_fields = fields[8].split(':')
                    sample_fields = fields[9].split(':')
                    
                    if 'GT' not in format_fields:
                        self.logger.warning(f"No GT field found at {chrom}:{pos}")
                        continue
                        
                    gt_index = format_fields.index('GT')
                    genotype = sample_fields[gt_index] if gt_index < len(sample_fields) else './.'
                    
                    # Créer l'objet Variant
                    variant = Variant(
                        chrom=chrom,
                        pos=pos,
                        ref=ref,
                        alt=alt,
                        genotype=genotype,
                        variant_type=variant_type,
                        source=vcf_file
                    )
                    
                    # Gérer les conflits
                    if pos in self.variants[chrom]:
                        existing = self.variants[chrom][pos]
                        self.logger.warning(
                            f"Conflict at {chrom}:{pos} - "
                            f"Existing: {existing.variant_type} from {existing.source}, "
                            f"New: {variant_type} from {vcf_file}"
                        )
                        self.stats['conflicts'] += 1
                        
                        # Priorité aux SNPs sur les INDELs
                        if variant_type == 'SNP' and existing.variant_type == 'INDEL':
                            self.variants[chrom][pos] = variant
                    else:
                        self.variants[chrom][pos] = variant
                        
                    # Mise à jour des statistiques
                    if variant_type == 'SNP':
                        self.stats['snps_processed'] += 1
                    else:
                        self.stats['indels_processed'] += 1
                        
        except Exception as e:
            self.logger.error(f"Error parsing {vcf_file}: {e}")
            raise
            
    def read_fasta_chromosome(self, chrom: str) -> str:
        """
        Lit une séquence de chromosome depuis le fichier FASTA de référence
        
        Args:
            chrom: Nom du chromosome (normalisé)
            
        Returns:
            Séquence du chromosome
        """
        # Déterminer si le fichier est compressé
        if self.reference_file.endswith('.gz'):
            open_func = gzip.open
            mode = 'rt'
        else:
            open_func = open
            mode = 'r'
            
        sequence = []
        found_chrom = False
        chrom_pattern = f">{chrom}\\s|>chr{chrom}\\s"
        
        try:
            with open_func(self.reference_file, mode) as f:
                for line in f:
                    if line.startswith('>'):
                        if found_chrom:
                            break  # Fin du chromosome actuel
                        if re.match(chrom_pattern, line):
                            found_chrom = True
                            continue
                    elif found_chrom:
                        sequence.append(line.strip().upper())
                        
        except Exception as e:
            self.logger.error(f"Error reading reference file: {e}")
            raise
            
        if not sequence:
            self.logger.warning(f"Chromosome {chrom} not found in reference")
            return ""
            
        return ''.join(sequence)
    
    def get_diploid_bases(self, variant: Optional[Variant], ref_base: str) -> Tuple[str, str, int]:
        """
        Détermine les bases diploïdes pour une position donnée
        
        Args:
            variant: Objet Variant ou None si position non-variante
            ref_base: Base de référence à cette position
            
        Returns:
            Tuple (base1, base2, V) où V=1 si variant, 0 sinon
        """
        if not variant:
            # Position non-variante
            return ref_base, ref_base, 0
            
        genotype = variant.genotype
        
        # Gérer les génotypes manquants
        if genotype in ['./.', '.|.', '.']:
            return ref_base, ref_base, 0
            
        # Parser le génotype
        if '|' in genotype:
            alleles = genotype.split('|')
        elif '/' in genotype:
            alleles = genotype.split('/')
        else:
            return ref_base, ref_base, 0
            
        try:
            allele1_idx = int(alleles[0]) if alleles[0] != '.' else 0
            allele2_idx = int(alleles[1]) if alleles[1] != '.' else 0
        except (ValueError, IndexError):
            return ref_base, ref_base, 0
            
        # Déterminer les bases selon le type de variant
        if variant.variant_type == 'SNP':
            alt_alleles = variant.alt.split(',')
            
            # Déterminer base1
            if allele1_idx == 0:
                base1 = variant.ref
            elif allele1_idx <= len(alt_alleles):
                base1 = alt_alleles[allele1_idx - 1]
            else:
                base1 = variant.ref
                
            # Déterminer base2
            if allele2_idx == 0:
                base2 = variant.ref
            elif allele2_idx <= len(alt_alleles):
                base2 = alt_alleles[allele2_idx - 1]
            else:
                base2 = variant.ref
                
            # V=1 sauf si homozygote référence
            v = 0 if (allele1_idx == 0 and allele2_idx == 0) else 1
            
            return base1, base2, v
            
        elif variant.variant_type == 'INDEL':
            # Pour les INDELs, utiliser une représentation simplifiée
            if allele1_idx == 0 and allele2_idx == 0:
                return variant.ref[0], variant.ref[0], 0
            else:
                # Utiliser le premier caractère de REF et ALT pour la position d'ancrage
                alt_alleles = variant.alt.split(',')
                
                if allele1_idx == 0:
                    base1 = variant.ref[0] if variant.ref else '-'
                else:
                    alt = alt_alleles[allele1_idx - 1] if allele1_idx <= len(alt_alleles) else variant.ref
                    base1 = alt[0] if alt else '-'
                    
                if allele2_idx == 0:
                    base2 = variant.ref[0] if variant.ref else '-'
                else:
                    alt = alt_alleles[allele2_idx - 1] if allele2_idx <= len(alt_alleles) else variant.ref
                    base2 = alt[0] if alt else '-'
                    
                return base1, base2, 1
                
        return ref_base, ref_base, 0
    
    @staticmethod
    def process_chromosome_worker(args):
        """
        Fonction worker pour traiter un chromosome en parallèle
        
        Args:
            args: tuple (chrom, reference_file, variants_dict, temp_dir)
        
        Returns:
            tuple (chrom, temp_file_path, stats)
        """
        chrom, reference_file, variants_dict, temp_dir = args
        
        # Créer un logger local pour ce worker
        logger = logging.getLogger(f"worker_{chrom}")
        logger.info(f"Processing chromosome {chrom}")
        
        # Statistiques locales
        local_stats = {
            'variant': 0,
            'reference': 0,
            'missing_genotypes': 0,
            'total': 0
        }
        
        # Lire la séquence du chromosome
        reconstructor = DiploidGenomeReconstructor.__new__(DiploidGenomeReconstructor)
        reconstructor.reference_file = reference_file
        reconstructor.logger = logger
        sequence = reconstructor.read_fasta_chromosome(chrom)
        
        if not sequence:
            return chrom, None, local_stats
            
        # Fichier temporaire pour ce chromosome
        temp_file = os.path.join(temp_dir, f"chr_{chrom}.txt")
        
        # Traiter les positions et écrire dans le fichier temporaire
        with open(temp_file, 'w') as output:
            chrom_variants = variants_dict.get(chrom, {})
            
            for pos in range(1, len(sequence) + 1):
                ref_base = sequence[pos - 1]
                variant = chrom_variants.get(pos)
                base1, base2, v = reconstructor.get_diploid_bases(variant, ref_base)
                
                output.write(f"{chrom}|{pos}|{base1}{base2}|{v}\n")
                
                local_stats['total'] += 1
                if v == 1:
                    local_stats['variant'] += 1
                else:
                    local_stats['reference'] += 1
                    
        logger.info(
            f"Chromosome {chrom} completed: {len(sequence)} bases, "
            f"{local_stats['variant']} variant positions, "
            f"{local_stats['reference']} reference positions"
        )
        
        return chrom, temp_file, local_stats
    
    def merge_temp_files(self, temp_files: List[Tuple[str, str]], chromosomes_order: List[str]):
        """
        Fusionne les fichiers temporaires dans le fichier de sortie final
        
        Args:
            temp_files: Liste de tuples (chromosome, chemin_fichier_temp)
            chromosomes_order: Ordre des chromosomes pour la sortie
        """
        self.logger.info("Merging temporary files into final output")
        
        # Créer un dictionnaire pour accéder rapidement aux fichiers
        file_dict = {chrom: path for chrom, path in temp_files if path}
        
        # Déterminer si on doit compresser la sortie
        if self.output_file.endswith('.gz'):
            import gzip
            open_func = partial(gzip.open, mode='wt', compresslevel=6)
            self.logger.info("Output will be compressed (gzip)")
        else:
            open_func = partial(open, mode='w')
            
        # Fusionner dans l'ordre des chromosomes
        with open_func(self.output_file) as output:
            for chrom in chromosomes_order:
                if chrom in file_dict:
                    temp_file = file_dict[chrom]
                    self.logger.info(f"Merging chromosome {chrom}")
                    with open(temp_file, 'r') as f:
                        for line in f:
                            output.write(line)
                    # Supprimer le fichier temporaire après fusion
                    os.remove(temp_file)
                    
    def get_chromosomes_from_reference(self) -> List[str]:
        """
        Extrait la liste des chromosomes du fichier de référence
        
        Returns:
            Liste des noms de chromosomes normalisés
        """
        chromosomes = []
        
        if self.reference_file.endswith('.gz'):
            open_func = gzip.open
            mode = 'rt'
        else:
            open_func = open
            mode = 'r'
            
        with open_func(self.reference_file, mode) as f:
            for line in f:
                if line.startswith('>'):
                    # Extraire le nom du chromosome
                    chrom = line[1:].split()[0]
                    normalized = self.normalize_chromosome(chrom)
                    if normalized:
                        chromosomes.append(normalized)
                        
        return chromosomes
    
    def run(self):
        """Exécute le processus complet de reconstruction du génome diploïde en parallèle"""
        self.logger.info(f"Starting diploid genome reconstruction with {self.num_workers} workers")
        
        # 1. Parser les fichiers VCF
        self.parse_vcf(self.snp_vcf, 'SNP')
        self.parse_vcf(self.indel_vcf, 'INDEL')
        
        self.logger.info(
            f"Loaded {self.stats['snps_processed']} SNPs and "
            f"{self.stats['indels_processed']} INDELs"
        )
        
        # 2. Obtenir la liste des chromosomes
        chromosomes = self.get_chromosomes_from_reference()
        self.logger.info(f"Found {len(chromosomes)} chromosomes in reference")
        
        # 3. Convertir les variants en dictionnaire standard pour le passage aux workers
        variants_dict = dict(self.variants)
        for chrom in variants_dict:
            variants_dict[chrom] = dict(variants_dict[chrom])
        
        # 4. Préparer les arguments pour les workers
        worker_args = [
            (chrom, self.reference_file, variants_dict, self.temp_dir)
            for chrom in chromosomes
        ]
        
        # 5. Traiter les chromosomes en parallèle
        self.logger.info(f"Processing {len(chromosomes)} chromosomes in parallel...")
        
        with mp.Pool(processes=self.num_workers) as pool:
            results = pool.map(self.process_chromosome_worker, worker_args)
            
        # 6. Collecter les résultats et mettre à jour les statistiques
        temp_files = []
        for chrom, temp_file, local_stats in results:
            if temp_file:
                temp_files.append((chrom, temp_file))
                self.stats['total_positions'] += local_stats['total']
                self.stats['variant_positions'] += local_stats['variant']
                self.stats['reference_positions'] += local_stats['reference']
                self.stats['missing_genotypes'] += local_stats.get('missing_genotypes', 0)
                
        # 7. Fusionner les fichiers temporaires
        self.merge_temp_files(temp_files, chromosomes)
        
        # 8. Nettoyer le répertoire temporaire
        try:
            os.rmdir(self.temp_dir)
            self.logger.info(f"Cleaned up temporary directory: {self.temp_dir}")
        except:
            self.logger.warning(f"Could not remove temporary directory: {self.temp_dir}")
            
        # 9. Afficher les statistiques finales
        self.print_statistics()
        
    def print_statistics(self):
        """Affiche les statistiques finales"""
        self.logger.info("=" * 60)
        self.logger.info("RECONSTRUCTION COMPLETED - FINAL STATISTICS")
        self.logger.info("=" * 60)
        self.logger.info(f"Total positions processed: {self.stats['total_positions']:,}")
        self.logger.info(f"Variant positions: {self.stats['variant_positions']:,}")
        self.logger.info(f"Reference positions: {self.stats['reference_positions']:,}")
        self.logger.info(f"SNPs processed: {self.stats['snps_processed']:,}")
        self.logger.info(f"INDELs processed: {self.stats['indels_processed']:,}")
        self.logger.info(f"Conflicts resolved: {self.stats['conflicts']:,}")
        self.logger.info(f"Missing genotypes: {self.stats['missing_genotypes']:,}")
        self.logger.info(f"Number of workers used: {self.num_workers}")
        self.logger.info("=" * 60)
        self.logger.info(f"Output written to: {self.output_file}")


def main():
    """Fonction principale"""
    parser = argparse.ArgumentParser(
        description="Reconstruit un génome diploïde à partir de fichiers VCF et d'un génome de référence (version parallèle)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Exemple d'utilisation:
    python reconstruct_diploid_genome_parallel.py \\
        --reference hg19.fa \\
        --snp snp.vcf \\
        --indel indel.vcf \\
        --output genome_diploid.txt.gz \\
        --workers 8 \\
        --log reconstruction.log
        
Format de sortie:
    chromosome|position|XX|V
    où XX sont les deux bases du génome diploïde
    et V=1 si la position est variante, 0 sinon
    
Note: La version parallèle traite chaque chromosome dans un processus séparé
      pour accélérer significativement le traitement.
        """
    )
    
    parser.add_argument(
        '--reference', '-r',
        required=True,
        help='Fichier FASTA de référence (ex: hg19.fa)'
    )
    
    parser.add_argument(
        '--snp', '-s',
        required=True,
        help='Fichier VCF contenant les SNPs'
    )
    
    parser.add_argument(
        '--indel', '-i',
        required=True,
        help='Fichier VCF contenant les INDELs'
    )
    
    parser.add_argument(
        '--output', '-o',
        required=True,
        help='Fichier de sortie pour le génome diploïde (ajouter .gz pour compression)'
    )
    
    parser.add_argument(
        '--workers', '-w',
        type=int,
        default=None,
        help=f'Nombre de processus parallèles (défaut: nombre de CPU = {mp.cpu_count()})'
    )
    
    parser.add_argument(
        '--log', '-l',
        help='Fichier de log (optionnel)'
    )
    
    args = parser.parse_args()
    
    # Vérifier que les fichiers d'entrée existent
    for file_path, file_type in [
        (args.reference, 'Reference'),
        (args.snp, 'SNP VCF'),
        (args.indel, 'INDEL VCF')
    ]:
        if not Path(file_path).exists():
            print(f"Error: {file_type} file not found: {file_path}")
            sys.exit(1)
            
    # Créer et exécuter le reconstructeur
    reconstructor = DiploidGenomeReconstructor(
        reference_file=args.reference,
        snp_vcf=args.snp,
        indel_vcf=args.indel,
        output_file=args.output,
        log_file=args.log,
        num_workers=args.workers
    )
    
    try:
        reconstructor.run()
        print(f"\nSuccess! Output written to: {args.output}")
    except Exception as e:
        print(f"\nError during reconstruction: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()