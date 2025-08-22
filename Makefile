# Makefile pour genome_image_reader
# Compilation optimisée pour lecture rapide d'images génomiques

CC = gcc
CFLAGS = -O3 -Wall -Wextra -march=native -mtune=native -ffast-math
LDFLAGS = -lpng -lz -lm

# Détection du système d'exploitation
UNAME_S := $(shell uname -s)

# Configuration spécifique à macOS
ifeq ($(UNAME_S),Darwin)
    # Si Homebrew est installé
    ifneq ($(wildcard /opt/homebrew/lib/libpng.dylib),)
        # Apple Silicon (M1/M2)
        CFLAGS += -I/opt/homebrew/include
        LDFLAGS += -L/opt/homebrew/lib
    else ifneq ($(wildcard /usr/local/lib/libpng.dylib),)
        # Intel Mac
        CFLAGS += -I/usr/local/include
        LDFLAGS += -L/usr/local/lib
    endif
endif

# Configuration pour Linux
ifeq ($(UNAME_S),Linux)
    CFLAGS += -I/usr/include
    LDFLAGS += -L/usr/lib
endif

# Programme principal
TARGET = genome_image_reader

# Fichiers source et objet
SOURCES = genome_image_reader.c
OBJECTS = $(SOURCES:.c=.o)

# Règle par défaut
all: $(TARGET)

# Compilation du programme
$(TARGET): $(OBJECTS)
	$(CC) $(OBJECTS) -o $(TARGET) $(LDFLAGS)
	@echo "Build complete: $(TARGET)"
	@echo "Image reader optimized for performance!"

# Compilation des fichiers objets
%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# Version debug avec symboles
debug: CFLAGS = -g -O0 -Wall -Wextra -DDEBUG
debug: clean $(TARGET)
	@echo "Debug build complete"

# Version avec profiling
profile: CFLAGS += -pg
profile: LDFLAGS += -pg
profile: clean $(TARGET)
	@echo "Profile build complete"

# Installation des dépendances sur macOS
install-deps-mac:
	@echo "Installing libpng using Homebrew..."
	brew install libpng

# Installation des dépendances sur Ubuntu/Debian
install-deps-ubuntu:
	@echo "Installing libpng development files..."
	sudo apt-get update
	sudo apt-get install -y libpng-dev zlib1g-dev

# Test rapide
test: $(TARGET)
	@echo "Testing with sample position..."
	./$(TARGET) -i genome_luc.png -c 1 -p 11854476

# Benchmark
benchmark: $(TARGET)
	@echo "Running performance benchmark..."
	@echo "Reading 100 random positions..."
	time ./$(TARGET) -i genome_luc.png -b test_positions.csv -o benchmark_results.csv

# Créer un fichier de positions de test
test-positions:
	@echo "chr,pos" > test_positions.csv
	@echo "1,11854476" >> test_positions.csv
	@echo "1,1000000" >> test_positions.csv
	@echo "2,5000000" >> test_positions.csv
	@echo "X,12345" >> test_positions.csv
	@echo "M,8000" >> test_positions.csv
	@echo "Test positions file created: test_positions.csv"

# Nettoyage
clean:
	rm -f $(OBJECTS) $(TARGET)
	rm -f gmon.out
	rm -f test_positions.csv benchmark_results.csv
	@echo "Clean complete"

# Aide
help:
	@echo "Makefile for genome_image_reader"
	@echo ""
	@echo "Usage:"
	@echo "  make              - Build the program with optimizations"
	@echo "  make debug        - Build with debug symbols"
	@echo "  make profile      - Build with profiling support"
	@echo "  make test         - Run a quick test"
	@echo "  make benchmark    - Run performance benchmark"
	@echo "  make clean        - Remove build files"
	@echo ""
	@echo "Installation:"
	@echo "  make install-deps-mac     - Install dependencies on macOS"
	@echo "  make install-deps-ubuntu  - Install dependencies on Ubuntu/Debian"
	@echo ""
	@echo "Requirements:"
	@echo "  - libpng development files"
	@echo "  - zlib development files"
	@echo "  - C compiler with C99 support"

.PHONY: all clean debug profile test benchmark test-positions install-deps-mac install-deps-ubuntu help