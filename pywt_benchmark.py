#!/usr/bin/env python3
"""
PyWavelets Benchmark and Validation
Compare performance with Odin Wavelet Library
"""
import numpy as np
import pywt
import time

def benchmark_dwt():
    print("\n╔══════════════════════════════════════════════════════════════════════╗")
    print("║  PYWAVELETS PERFORMANCE BENCHMARK                                    ║")
    print("╚══════════════════════════════════════════════════════════════════════╝")
    print()
    
    iterations = 1000
    sizes = [1024, 4096, 16384, 65536]
    wavelets = ['haar', 'db4', 'sym4']
    
    print("  ┌──────────┬──────────┬──────────────┬──────────────────┐")
    print("  │ Wavelet  │ Size     │ Time (μs)    │ Throughput       │")
    print("  ├──────────┼──────────┼──────────────┼──────────────────┤")
    
    for wav_name in wavelets:
        for n in sizes:
            # Generate signal
            signal = np.sin(np.arange(n) * 0.1).astype(np.float32)
            
            # Warmup
            for _ in range(10):
                pywt.dwt(signal, wav_name, mode='periodization')
            
            # Benchmark
            start = time.perf_counter()
            for _ in range(iterations):
                pywt.dwt(signal, wav_name, mode='periodization')
            elapsed = time.perf_counter() - start
            
            us_per_call = (elapsed * 1e6) / iterations
            samples_per_sec = n / (us_per_call / 1e6)
            
            print(f"  │ {wav_name:8s} │ {n:6d}   │ {us_per_call:10.2f}   │ {samples_per_sec/1e6:8.1f} MS/s    │")
    
    print("  └──────────┴──────────┴──────────────┴──────────────────┘")

def test_reconstruction():
    print("\n╔══════════════════════════════════════════════════════════════════════╗")
    print("║  PYWAVELETS RECONSTRUCTION ACCURACY                                  ║")
    print("╚══════════════════════════════════════════════════════════════════════╝")
    print()
    
    wavelets = ['haar', 'db2', 'db4', 'db6', 'db8', 'sym4', 'sym6', 'coif2', 'coif4']
    n = 1024
    
    # Generate test signal
    t = np.linspace(0, 1, n, dtype=np.float32)
    signal = np.sin(2 * np.pi * 3 * t) + 0.3 * np.sin(2 * np.pi * 17 * t)
    
    print("  Single-level DWT/IDWT:")
    for wav_name in wavelets:
        cA, cD = pywt.dwt(signal, wav_name, mode='periodization')
        reconstructed = pywt.idwt(cA, cD, wav_name, mode='periodization')
        error = np.max(np.abs(signal - reconstructed[:n]))
        status = '✓' if error < 1e-5 else '✗'
        print(f"    {status} {wav_name:10s} max_error={error:.2e}")
    
    print()
    print("  Multi-level wavedec/waverec:")
    for level in [1, 2, 3, 4, 5]:
        coeffs = pywt.wavedec(signal, 'db4', mode='periodization', level=level)
        reconstructed = pywt.waverec(coeffs, 'db4', mode='periodization')
        error = np.max(np.abs(signal - reconstructed[:n]))
        status = '✓' if error < 1e-5 else '✗'
        print(f"    {status} db4 level={level} max_error={error:.2e}")

def benchmark_multilevel():
    print("\n  Multi-level Decomposition Performance:")
    print("  ┌──────────┬──────────┬──────────┬──────────────────┐")
    print("  │ Wavelet  │ Size     │ Levels   │ Time (μs)        │")
    print("  ├──────────┼──────────┼──────────┼──────────────────┤")
    
    iterations = 500
    n = 16384
    wavelets = ['haar', 'db4']
    levels = [3, 5, 8]
    
    signal = np.sin(np.arange(n) * 0.1).astype(np.float32)
    
    for wav_name in wavelets:
        for level in levels:
            # Warmup
            for _ in range(5):
                pywt.wavedec(signal, wav_name, mode='periodization', level=level)
            
            # Benchmark
            start = time.perf_counter()
            for _ in range(iterations):
                pywt.wavedec(signal, wav_name, mode='periodization', level=level)
            elapsed = time.perf_counter() - start
            
            us_per_call = (elapsed * 1e6) / iterations
            print(f"  │ {wav_name:8s} │ {n:6d}   │ {level:6d}   │ {us_per_call:12.2f}     │")
    
    print("  └──────────┴──────────┴──────────┴──────────────────┘")

if __name__ == '__main__':
    print("╔══════════════════════════════════════════════════════════════════════╗")
    print("║           PYWAVELETS REFERENCE BENCHMARK                             ║")
    print("╠══════════════════════════════════════════════════════════════════════╣")
    print("║  For comparison with Odin Wavelet Library                            ║")
    print("╚══════════════════════════════════════════════════════════════════════╝")
    
    test_reconstruction()
    benchmark_dwt()
    benchmark_multilevel()
    
    print()
    print("  Note: PyWavelets uses optimized C backend with SIMD")
    print()
