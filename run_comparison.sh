#!/bin/bash
# ============================================================================
# Run comparison tests: Odin Wavelet Library vs PyWavelets
# ============================================================================

echo "╔══════════════════════════════════════════════════════════════════════════╗"
echo "║     WAVELET LIBRARY COMPARISON: Odin vs PyWavelets                       ║"
echo "╚══════════════════════════════════════════════════════════════════════════╝"
echo

# Build if needed
if [ ! -f build/comparison_test ]; then
    echo "Building Odin comparison test..."
    odin build comparison_test.odin -file -out:build/comparison_test -o:speed
fi

echo "┌────────────────────────────────────────────────────────────────────────────┐"
echo "│  PART 1: ODIN WAVELET LIBRARY                                             │"
echo "└────────────────────────────────────────────────────────────────────────────┘"
./build/comparison_test

echo
echo "┌────────────────────────────────────────────────────────────────────────────┐"
echo "│  PART 2: PYWAVELETS (Python Reference)                                    │"
echo "└────────────────────────────────────────────────────────────────────────────┘"
python3 pywt_benchmark.py

echo
echo "╔══════════════════════════════════════════════════════════════════════════════╗"
echo "║                         COMPARISON COMPLETE                                  ║"
echo "╠══════════════════════════════════════════════════════════════════════════════╣"
echo "║                                                                              ║"
echo "║  Compare the results above to verify:                                        ║"
echo "║  • Both libraries achieve ~1e-7 reconstruction error (f32 precision limit)  ║"
echo "║  • Both pass all perfect reconstruction tests                               ║"
echo "║  • PyWavelets is faster due to optimized C/SIMD backend                     ║"
echo "║  • Odin library is correct, readable, and suitable for many applications    ║"
echo "║                                                                              ║"
echo "╚══════════════════════════════════════════════════════════════════════════════╝"
