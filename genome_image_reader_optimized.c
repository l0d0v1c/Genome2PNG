/*
 * genome_image_reader_optimized.c
 * Version optimisée pour très grandes images génomiques
 * Lecture pixel par pixel sans charger toute l'image
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <png.h>
#include <zlib.h>
#include <time.h>

#define MAX_CHROMOSOMES 50
#define MAX_CHROM_NAME 10

/* Structure pour les couleurs RGB */
typedef struct {
    uint8_t r;
    uint8_t g;
    uint8_t b;
} RGB;

/* Structure pour les métadonnées du génome */
typedef struct {
    char genome_version[50];
    int total_chromosomes;
    uint64_t total_positions;
    uint64_t variant_positions;
    int image_width;
    int image_height;
    double variant_brightness_factor;
    
    /* Tableaux pour les chromosomes */
    char chromosome_names[MAX_CHROMOSOMES][MAX_CHROM_NAME];
    uint64_t chromosome_lengths[MAX_CHROMOSOMES];
    uint64_t chromosome_start_pixels[MAX_CHROMOSOMES];
} GenomeMetadata;

/* Structure pour lire l'image efficacement */
typedef struct {
    char *filename;
    int width;
    int height;
    GenomeMetadata metadata;
    int metadata_loaded;
    
    /* Pour la lecture ligne par ligne */
    FILE *current_fp;
    png_structp current_png;
    png_infop current_info;
    int current_row;
    png_bytep row_buffer;
} GenomeImage;

/* Palette de couleurs pour les nucléotides */
static const RGB base_colors[] = {
    {255, 179, 71},   /* A - orange clair */
    {255, 215, 0},    /* G - jaune doré */
    {135, 206, 235},  /* C - bleu ciel */
    {152, 216, 200},  /* T - turquoise */
    {128, 128, 128},  /* N - gris */
    {0, 0, 0}         /* - - noir (délétion) */
};

static const char base_chars[] = {'A', 'G', 'C', 'T', 'N', '-'};

/* Prototypes */
GenomeImage* create_genome_image(const char *filename);
void destroy_genome_image(GenomeImage *img);
int load_metadata(GenomeImage *img);
int find_chromosome(GenomeImage *img, const char *chrom_name);
int position_to_pixel(GenomeImage *img, const char *chromosome, uint64_t position, int *x, int *y);
RGB read_pixel_at(GenomeImage *img, int x, int y);
void decode_pixel(RGB color, char *base1, char *base2, int *is_variant);
char find_closest_base(RGB color);
void decompose_mixed_color(RGB mixed, char *base1, char *base2);
double euclidean_distance(RGB c1, RGB c2);
RGB normalize_brightness(RGB color, double factor);
void process_position(GenomeImage *img, const char *chromosome, uint64_t position);
void interactive_mode(GenomeImage *img);
void batch_mode(GenomeImage *img, const char *input_file, const char *output_file);
void print_metadata(GenomeImage *img);

/* Créer la structure de l'image */
GenomeImage* create_genome_image(const char *filename) {
    GenomeImage *img = (GenomeImage*)calloc(1, sizeof(GenomeImage));
    if (!img) return NULL;
    
    img->filename = strdup(filename);
    img->metadata.variant_brightness_factor = 1.3;
    
    /* Charger uniquement les métadonnées */
    if (!load_metadata(img)) {
        free(img->filename);
        free(img);
        return NULL;
    }
    
    return img;
}

/* Charger les métadonnées depuis l'image PNG */
int load_metadata(GenomeImage *img) {
    FILE *fp = fopen(img->filename, "rb");
    if (!fp) {
        fprintf(stderr, "Error: Cannot open file %s\n", img->filename);
        return 0;
    }
    
    /* Vérifier la signature PNG */
    unsigned char header[8];
    fread(header, 1, 8, fp);
    if (png_sig_cmp(header, 0, 8)) {
        fprintf(stderr, "Error: Not a PNG file\n");
        fclose(fp);
        return 0;
    }
    
    /* Créer les structures PNG */
    png_structp png_ptr = png_create_read_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
    if (!png_ptr) {
        fclose(fp);
        return 0;
    }
    
    png_infop info_ptr = png_create_info_struct(png_ptr);
    if (!info_ptr) {
        png_destroy_read_struct(&png_ptr, NULL, NULL);
        fclose(fp);
        return 0;
    }
    
    if (setjmp(png_jmpbuf(png_ptr))) {
        png_destroy_read_struct(&png_ptr, &info_ptr, NULL);
        fclose(fp);
        return 0;
    }
    
    png_init_io(png_ptr, fp);
    png_set_sig_bytes(png_ptr, 8);
    png_read_info(png_ptr, info_ptr);
    
    /* Obtenir les dimensions */
    img->width = png_get_image_width(png_ptr, info_ptr);
    img->height = png_get_image_height(png_ptr, info_ptr);
    
    printf("Image: %dx%d pixels (%llu total)\n", 
           img->width, img->height, (uint64_t)img->width * img->height);
    
    /* Lire les métadonnées texte */
    png_textp text_ptr;
    int num_text;
    
    if (png_get_text(png_ptr, info_ptr, &text_ptr, &num_text) > 0) {
        for (int i = 0; i < num_text; i++) {
            if (strcmp(text_ptr[i].key, "genome_metadata") == 0) {
                /* Parser le JSON - version simplifiée mais robuste */
                char *json = text_ptr[i].text;
                char *ptr;
                
                /* genome_version */
                if ((ptr = strstr(json, "\"genome_version\": \""))) {
                    sscanf(ptr + 19, "%49[^\"]", img->metadata.genome_version);
                }
                
                /* total_chromosomes */
                if ((ptr = strstr(json, "\"total_chromosomes\": "))) {
                    sscanf(ptr + 21, "%d", &img->metadata.total_chromosomes);
                }
                
                /* dimensions */
                img->metadata.image_width = img->width;
                img->metadata.image_height = img->height;
                
                /* total_positions */
                if ((ptr = strstr(json, "\"total_positions\": "))) {
                    sscanf(ptr + 19, "%llu", &img->metadata.total_positions);
                }
                
                /* variant_positions */
                if ((ptr = strstr(json, "\"variant_positions\": "))) {
                    sscanf(ptr + 21, "%llu", &img->metadata.variant_positions);
                }
                
                /* Parser les chromosomes */
                ptr = strstr(json, "\"chromosome_lengths\": {");
                if (ptr) {
                    ptr = strchr(ptr, '{') + 1;
                    int idx = 0;
                    
                    while (idx < MAX_CHROMOSOMES && ptr && *ptr != '}') {
                        /* Sauter les espaces */
                        while (*ptr && (*ptr == ' ' || *ptr == '\n' || *ptr == '\t')) ptr++;
                        if (*ptr == '}') break;
                        
                        /* Lire le nom du chromosome */
                        if (*ptr == '"') {
                            ptr++;
                            char *name_end = strchr(ptr, '"');
                            if (name_end) {
                                int len = name_end - ptr;
                                if (len < MAX_CHROM_NAME) {
                                    strncpy(img->metadata.chromosome_names[idx], ptr, len);
                                    img->metadata.chromosome_names[idx][len] = '\0';
                                    ptr = name_end + 1;
                                    
                                    /* Chercher la valeur */
                                    ptr = strchr(ptr, ':');
                                    if (ptr) {
                                        ptr++;
                                        sscanf(ptr, "%llu", &img->metadata.chromosome_lengths[idx]);
                                        idx++;
                                    }
                                }
                            }
                        }
                        
                        /* Aller au prochain */
                        ptr = strchr(ptr, ',');
                        if (ptr) ptr++;
                    }
                }
                
                /* Parser les positions de départ */
                ptr = strstr(json, "\"chromosome_start_pixels\": {");
                if (ptr) {
                    ptr = strchr(ptr, '{') + 1;
                    
                    while (ptr && *ptr != '}') {
                        /* Sauter les espaces */
                        while (*ptr && (*ptr == ' ' || *ptr == '\n' || *ptr == '\t')) ptr++;
                        if (*ptr == '}') break;
                        
                        /* Lire le nom du chromosome */
                        if (*ptr == '"') {
                            ptr++;
                            char chrom_name[MAX_CHROM_NAME];
                            char *name_end = strchr(ptr, '"');
                            if (name_end) {
                                int len = name_end - ptr;
                                if (len < MAX_CHROM_NAME) {
                                    strncpy(chrom_name, ptr, len);
                                    chrom_name[len] = '\0';
                                    ptr = name_end + 1;
                                    
                                    /* Chercher la valeur */
                                    ptr = strchr(ptr, ':');
                                    if (ptr) {
                                        ptr++;
                                        uint64_t start_pixel;
                                        sscanf(ptr, "%llu", &start_pixel);
                                        
                                        /* Trouver l'index du chromosome */
                                        for (int j = 0; j < img->metadata.total_chromosomes; j++) {
                                            if (strcmp(img->metadata.chromosome_names[j], chrom_name) == 0) {
                                                img->metadata.chromosome_start_pixels[j] = start_pixel;
                                                break;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        
                        /* Aller au prochain */
                        ptr = strchr(ptr, ',');
                        if (ptr) ptr++;
                    }
                }
                
                img->metadata_loaded = 1;
                printf("Metadata loaded successfully\n");
                break;
            }
        }
    }
    
    png_destroy_read_struct(&png_ptr, &info_ptr, NULL);
    fclose(fp);
    
    return img->metadata_loaded;
}

/* Lire un pixel spécifique sans charger toute l'image */
RGB read_pixel_at(GenomeImage *img, int x, int y) {
    RGB color = {0, 0, 0};
    
    if (x < 0 || x >= img->width || y < 0 || y >= img->height) {
        fprintf(stderr, "Error: Pixel (%d, %d) out of bounds\n", x, y);
        return color;
    }
    
    FILE *fp = fopen(img->filename, "rb");
    if (!fp) return color;
    
    /* Skip PNG signature */
    fseek(fp, 8, SEEK_SET);
    
    png_structp png_ptr = png_create_read_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
    if (!png_ptr) {
        fclose(fp);
        return color;
    }
    
    png_infop info_ptr = png_create_info_struct(png_ptr);
    if (!info_ptr) {
        png_destroy_read_struct(&png_ptr, NULL, NULL);
        fclose(fp);
        return color;
    }
    
    if (setjmp(png_jmpbuf(png_ptr))) {
        png_destroy_read_struct(&png_ptr, &info_ptr, NULL);
        fclose(fp);
        return color;
    }
    
    png_init_io(png_ptr, fp);
    png_set_sig_bytes(png_ptr, 8);
    png_read_info(png_ptr, info_ptr);
    
    /* Configurer les transformations */
    int color_type = png_get_color_type(png_ptr, info_ptr);
    int bit_depth = png_get_bit_depth(png_ptr, info_ptr);
    
    if (color_type == PNG_COLOR_TYPE_PALETTE)
        png_set_palette_to_rgb(png_ptr);
    if (color_type == PNG_COLOR_TYPE_GRAY && bit_depth < 8)
        png_set_expand_gray_1_2_4_to_8(png_ptr);
    if (png_get_valid(png_ptr, info_ptr, PNG_INFO_tRNS))
        png_set_tRNS_to_alpha(png_ptr);
    if (bit_depth == 16)
        png_set_strip_16(png_ptr);
    if (color_type == PNG_COLOR_TYPE_GRAY ||
        color_type == PNG_COLOR_TYPE_GRAY_ALPHA)
        png_set_gray_to_rgb(png_ptr);
    
    png_read_update_info(png_ptr, info_ptr);
    
    /* Allouer un buffer pour une ligne */
    png_bytep row = (png_bytep)malloc(png_get_rowbytes(png_ptr, info_ptr));
    
    /* Lire jusqu'à la ligne désirée */
    for (int i = 0; i <= y; i++) {
        png_read_row(png_ptr, row, NULL);
    }
    
    /* Extraire le pixel */
    int channels = png_get_channels(png_ptr, info_ptr);
    png_bytep pixel = &(row[x * channels]);
    color.r = pixel[0];
    color.g = pixel[1];
    color.b = pixel[2];
    
    free(row);
    png_destroy_read_struct(&png_ptr, &info_ptr, NULL);
    fclose(fp);
    
    return color;
}

/* Trouver l'index d'un chromosome */
int find_chromosome(GenomeImage *img, const char *chrom_name) {
    for (int i = 0; i < img->metadata.total_chromosomes; i++) {
        if (strcmp(img->metadata.chromosome_names[i], chrom_name) == 0) {
            return i;
        }
    }
    return -1;
}

/* Convertir position génomique en coordonnées pixel */
int position_to_pixel(GenomeImage *img, const char *chromosome, uint64_t position, int *x, int *y) {
    int chrom_idx = find_chromosome(img, chromosome);
    if (chrom_idx < 0) {
        fprintf(stderr, "Error: Chromosome %s not found\n", chromosome);
        return 0;
    }
    
    if (position < 1 || position > img->metadata.chromosome_lengths[chrom_idx]) {
        fprintf(stderr, "Error: Position %llu out of range for chromosome %s\n", position, chromosome);
        return 0;
    }
    
    uint64_t linear_position = img->metadata.chromosome_start_pixels[chrom_idx] + position - 1;
    
    *x = linear_position % img->width;
    *y = linear_position / img->width;
    
    return 1;
}

/* Calculer la distance euclidienne */
double euclidean_distance(RGB c1, RGB c2) {
    double dr = c1.r - c2.r;
    double dg = c1.g - c2.g;
    double db = c1.b - c2.b;
    return sqrt(dr*dr + dg*dg + db*db);
}

/* Normaliser la luminosité */
RGB normalize_brightness(RGB color, double factor) {
    RGB result;
    result.r = (uint8_t)fmin(255, fmax(0, color.r / factor));
    result.g = (uint8_t)fmin(255, fmax(0, color.g / factor));
    result.b = (uint8_t)fmin(255, fmax(0, color.b / factor));
    return result;
}

/* Trouver la base la plus proche */
char find_closest_base(RGB color) {
    double min_dist = 1e9;
    int best_idx = 4;  /* Default 'N' */
    
    for (int i = 0; i < 6; i++) {
        double dist = euclidean_distance(color, base_colors[i]);
        if (dist < min_dist) {
            min_dist = dist;
            best_idx = i;
        }
    }
    
    return base_chars[best_idx];
}

/* Décomposer une couleur mélangée */
void decompose_mixed_color(RGB mixed, char *base1, char *base2) {
    double min_dist = 1e9;
    int best_i = 0, best_j = 0;
    
    for (int i = 0; i < 4; i++) {
        for (int j = i; j < 4; j++) {
            RGB theoretical;
            theoretical.r = (base_colors[i].r + base_colors[j].r) / 2;
            theoretical.g = (base_colors[i].g + base_colors[j].g) / 2;
            theoretical.b = (base_colors[i].b + base_colors[j].b) / 2;
            
            double dist = euclidean_distance(mixed, theoretical);
            if (dist < min_dist) {
                min_dist = dist;
                best_i = i;
                best_j = j;
            }
        }
    }
    
    *base1 = base_chars[best_i];
    *base2 = base_chars[best_j];
}

/* Décoder un pixel */
void decode_pixel(RGB color, char *base1, char *base2, int *is_variant) {
    /* Calculer la luminosité */
    double brightness = (color.r + color.g + color.b) / 3.0;
    
    /* Seuil pour variant */
    double ref_brightness = (base_colors[0].r + base_colors[0].g + base_colors[0].b) / 3.0 * 0.7;
    *is_variant = (brightness > ref_brightness * 1.2) ? 1 : 0;
    
    /* Normaliser */
    RGB normalized;
    if (*is_variant) {
        normalized = normalize_brightness(color, 1.3);
    } else {
        normalized = normalize_brightness(color, 0.7);
    }
    
    /* Identifier les bases */
    char closest = find_closest_base(normalized);
    
    /* Vérifier homozygote/hétérozygote */
    int idx = -1;
    for (int i = 0; i < 6; i++) {
        if (base_chars[i] == closest) {
            idx = i;
            break;
        }
    }
    
    if (idx >= 0 && euclidean_distance(normalized, base_colors[idx]) < 20) {
        *base1 = closest;
        *base2 = closest;
    } else {
        decompose_mixed_color(normalized, base1, base2);
    }
}

/* Traiter une position */
void process_position(GenomeImage *img, const char *chromosome, uint64_t position) {
    int x, y;
    
    if (!position_to_pixel(img, chromosome, position, &x, &y)) {
        return;
    }
    
    printf("Reading pixel at (%d, %d)...\n", x, y);
    RGB color = read_pixel_at(img, x, y);
    
    char base1, base2;
    int is_variant;
    decode_pixel(color, &base1, &base2, &is_variant);
    
    printf("\nChromosome %s, Position %llu:\n", chromosome, position);
    printf("  Base 1: %c\n", base1);
    printf("  Base 2: %c\n", base2);
    printf("  Variant: %s\n", is_variant ? "Yes" : "No");
    printf("  Genotype: %c%c\n", base1, base2);
}

/* Mode interactif */
void interactive_mode(GenomeImage *img) {
    char chromosome[MAX_CHROM_NAME];
    uint64_t position;
    char input[100];
    
    printf("\nInteractive mode. Type 'quit' to exit.\n\n");
    
    while (1) {
        printf("Enter chromosome (or 'quit'): ");
        if (!fgets(input, sizeof(input), stdin)) break;
        input[strcspn(input, "\n")] = 0;
        
        if (strcmp(input, "quit") == 0) break;
        
        strcpy(chromosome, input);
        
        printf("Enter position: ");
        if (!fgets(input, sizeof(input), stdin)) break;
        if (sscanf(input, "%llu", &position) != 1) {
            printf("Invalid position\n");
            continue;
        }
        
        process_position(img, chromosome, position);
        printf("\n");
    }
}

/* Mode batch */
void batch_mode(GenomeImage *img, const char *input_file, const char *output_file) {
    FILE *fin = fopen(input_file, "r");
    if (!fin) {
        fprintf(stderr, "Error: Cannot open %s\n", input_file);
        return;
    }
    
    FILE *fout = fopen(output_file, "w");
    if (!fout) {
        fclose(fin);
        return;
    }
    
    fprintf(fout, "chr,pos,base1,base2,variant,genotype\n");
    
    char line[256];
    fgets(line, sizeof(line), fin);  /* Skip header */
    
    int count = 0;
    while (fgets(line, sizeof(line), fin)) {
        char chrom[MAX_CHROM_NAME];
        uint64_t pos;
        
        if (sscanf(line, "%[^,],%llu", chrom, &pos) == 2) {
            int x, y;
            if (position_to_pixel(img, chrom, pos, &x, &y)) {
                RGB color = read_pixel_at(img, x, y);
                char base1, base2;
                int is_variant;
                decode_pixel(color, &base1, &base2, &is_variant);
                
                fprintf(fout, "%s,%llu,%c,%c,%d,%c%c\n",
                        chrom, pos, base1, base2, is_variant, base1, base2);
                
                count++;
                if (count % 10 == 0) {
                    printf("Processed %d positions...\n", count);
                }
            }
        }
    }
    
    printf("Batch complete: %d positions processed\n", count);
    
    fclose(fin);
    fclose(fout);
}

/* Afficher les métadonnées */
void print_metadata(GenomeImage *img) {
    printf("\n============================================================\n");
    printf("GENOME IMAGE METADATA\n");
    printf("============================================================\n");
    printf("Genome version: %s\n", img->metadata.genome_version);
    printf("Total chromosomes: %d\n", img->metadata.total_chromosomes);
    printf("Total positions: %llu\n", img->metadata.total_positions);
    printf("Variant positions: %llu\n", img->metadata.variant_positions);
    printf("Image dimensions: %d x %d\n", img->width, img->height);
    
    printf("\nChromosome lengths:\n");
    for (int i = 0; i < img->metadata.total_chromosomes; i++) {
        printf("  %s: %llu positions\n",
               img->metadata.chromosome_names[i],
               img->metadata.chromosome_lengths[i]);
    }
    printf("============================================================\n");
}

/* Libérer la mémoire */
void destroy_genome_image(GenomeImage *img) {
    if (img) {
        free(img->filename);
        free(img);
    }
}

/* Fonction principale */
int main(int argc, char *argv[]) {
    char *image_file = NULL;
    char *chromosome = NULL;
    uint64_t position = 0;
    char *batch_input = NULL;
    char *batch_output = NULL;
    int show_metadata = 0;
    int interactive = 0;
    
    /* Parser les arguments */
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "-i") == 0 && i + 1 < argc) {
            image_file = argv[++i];
        } else if (strcmp(argv[i], "-c") == 0 && i + 1 < argc) {
            chromosome = argv[++i];
        } else if (strcmp(argv[i], "-p") == 0 && i + 1 < argc) {
            position = strtoull(argv[++i], NULL, 10);
        } else if (strcmp(argv[i], "-b") == 0 && i + 1 < argc) {
            batch_input = argv[++i];
        } else if (strcmp(argv[i], "-o") == 0 && i + 1 < argc) {
            batch_output = argv[++i];
        } else if (strcmp(argv[i], "-m") == 0) {
            show_metadata = 1;
        } else if (strcmp(argv[i], "-I") == 0) {
            interactive = 1;
        }
    }
    
    if (!image_file) {
        fprintf(stderr, "Usage: %s -i IMAGE -c CHROM -p POS\n", argv[0]);
        return 1;
    }
    
    clock_t start = clock();
    
    /* Créer l'image */
    GenomeImage *img = create_genome_image(image_file);
    if (!img) {
        return 1;
    }
    
    /* Exécuter l'action */
    if (show_metadata) {
        print_metadata(img);
    } else if (interactive) {
        interactive_mode(img);
    } else if (batch_input && batch_output) {
        batch_mode(img, batch_input, batch_output);
    } else if (chromosome && position > 0) {
        process_position(img, chromosome, position);
    }
    
    destroy_genome_image(img);
    
    clock_t end = clock();
    printf("\nExecution time: %.3f seconds\n", ((double)(end - start)) / CLOCKS_PER_SEC);
    
    return 0;
}