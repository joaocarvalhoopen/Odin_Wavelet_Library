# Odin Wavelet Library Makefile
# A fast wavelet transform library for Odin

ODIN := odin

# Build directories
BUILD_DIR := build

# Optimization flags
OPT_FLAGS := -o:speed -disable-assert -no-bounds-check
DEBUG_FLAGS := -debug

# Output binaries
TEST_BIN := $(BUILD_DIR)/test_wavelets
BENCH_BIN := $(BUILD_DIR)/benchmark_wavelets
COMP_BIN := $(BUILD_DIR)/comparison_test

.PHONY: all clean test benchmark comparison debug help run-test run-bench run-comp run check

# Default target
all: test benchmark

# Create build directory
$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

# Build test suite (optimized)
test: $(BUILD_DIR)
	@echo "Building test suite..."
	$(ODIN) build test_wavelets.odin -file -out:$(TEST_BIN) $(OPT_FLAGS)
	@echo "Done! Run with: $(TEST_BIN)"

# Build benchmark suite (optimized)
benchmark: $(BUILD_DIR)
	@echo "Building benchmark suite..."
	$(ODIN) build benchmark_wavelets.odin -file -out:$(BENCH_BIN) $(OPT_FLAGS)
	@echo "Done! Run with: $(BENCH_BIN)"

# Build comparison test (vs PyWavelets)
comparison: $(BUILD_DIR)
	@echo "Building comparison test..."
	$(ODIN) build comparison_test.odin -file -out:$(COMP_BIN) $(OPT_FLAGS)
	@echo "Done! Run with: $(COMP_BIN)"

# Build with debug symbols
debug: $(BUILD_DIR)
	@echo "Building with debug symbols..."
	$(ODIN) build test_wavelets.odin -file -out:$(TEST_BIN)_debug $(DEBUG_FLAGS)
	$(ODIN) build benchmark_wavelets.odin -file -out:$(BENCH_BIN)_debug $(DEBUG_FLAGS)
	@echo "Done!"

# Run tests
run-test: test
	@echo "Running tests..."
	@$(TEST_BIN)

# Run benchmarks
run-bench: benchmark
	@echo "Running benchmarks..."
	@$(BENCH_BIN)

# Run comparison (Odin vs PyWavelets)
run-comp: comparison
	@echo "Running comparison test..."
	@$(COMP_BIN)
	@echo ""
	@echo "Running PyWavelets benchmark..."
	@python3 pywt_benchmark.py

# Run all
run: run-test run-bench

# Check syntax only
check:
	@echo "Checking syntax..."
	$(ODIN) check test_wavelets.odin -file
	$(ODIN) check benchmark_wavelets.odin -file
	$(ODIN) check comparison_test.odin -file
	@echo "Syntax OK!"

# Clean build artifacts
clean:
	@echo "Cleaning build artifacts..."
	rm -rf $(BUILD_DIR)
	@echo "Clean!"

# Help
help:
	@echo "Odin Wavelet Library - Build Targets"
	@echo ""
	@echo "  make all        - Build test and benchmark (default)"
	@echo "  make test       - Build test suite (optimized)"
	@echo "  make benchmark  - Build benchmark suite (optimized)"
	@echo "  make comparison - Build comparison test (vs PyWavelets)"
	@echo "  make debug      - Build with debug symbols"
	@echo "  make run-test   - Build and run tests"
	@echo "  make run-bench  - Build and run benchmarks"
	@echo "  make run-comp   - Run comparison test (Odin vs PyWavelets)"
	@echo "  make run        - Build and run all"
	@echo "  make check      - Check syntax only"
	@echo "  make clean      - Remove build artifacts"
	@echo "  make help       - Show this help"
