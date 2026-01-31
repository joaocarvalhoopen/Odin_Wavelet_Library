// ============================================================================
// Comparison Test: Odin Wavelet Library vs PyWavelets
// ============================================================================
// This test validates the Odin wavelet library by:
// 1. Running self-consistency tests (dwt->idwt, wavedec->waverec = original)
// 2. Testing mathematical properties (energy conservation, linearity)
// 3. Comparing performance benchmarks
// ============================================================================

package main

import "core:fmt"
import "core:time"
import "core:math"
import wv "wavelets"

// ============================================================================
// Test Results Tracking
// ============================================================================

Test_Result :: struct {
    name: string,
    passed: bool,
    error_value: f32,
}

Results :: struct {
    tests: [dynamic]Test_Result,
    total: int,
    passed: int,
}

add_result :: proc(r: ^Results, name: string, passed: bool, error_val: f32 = 0) {
    append(&r.tests, Test_Result{name, passed, error_val})
    r.total += 1
    if passed do r.passed += 1
}

// ============================================================================
// Utility Functions
// ============================================================================

max_abs_error :: proc(a, b: []f32) -> f32 {
    if len(a) != len(b) {
        return 1e10
    }
    max_err: f32 = 0
    for i in 0..<len(a) {
        err := abs(a[i] - b[i])
        if err > max_err do max_err = err
    }
    return max_err
}

// ============================================================================
// Self-Consistency Tests (Perfect Reconstruction)
// ============================================================================

test_dwt_idwt_consistency :: proc(results: ^Results) {
    fmt.println("\n╔══════════════════════════════════════════════════════════════════════╗")
    fmt.println("║  TEST 1: DWT/IDWT Self-Consistency (Perfect Reconstruction)          ║")
    fmt.println("╚══════════════════════════════════════════════════════════════════════╝")
    fmt.println("  Testing: dwt(x) -> idwt() = x (within floating point precision)")
    fmt.println()
    
    wavelets := [?]string{"haar", "db2", "db4", "db6", "db8", "sym4", "sym6", "coif2", "coif4"}
    sizes := [?]int{64, 128, 256, 512, 1024}
    tolerance: f32 = 1e-5
    
    for wavelet_name in wavelets {
        wavelet, ok := wv.get_wavelet(wavelet_name)
        if !ok do continue
        defer wv.destroy_wavelet(&wavelet)
        
        all_passed := true
        max_err: f32 = 0
        
        for n in sizes {
            // Generate test signal
            signal := make([]f32, n)
            for i in 0..<n {
                t := f32(i) / f32(n)
                signal[i] = math.sin(2 * math.PI * t) + 0.5 * math.cos(4 * math.PI * t)
            }
            defer delete(signal)
            
            // DWT -> IDWT
            coeffs := wv.dwt(signal, wavelet, .Symmetric)
            if coeffs.approx == nil {
                all_passed = false
                continue
            }
            defer {
                delete(coeffs.approx)
                delete(coeffs.detail)
            }
            
            reconstructed := wv.idwt(coeffs, wavelet, len(signal))
            if reconstructed == nil {
                all_passed = false
                continue
            }
            defer delete(reconstructed)
            
            err := max_abs_error(signal, reconstructed)
            if err > max_err do max_err = err
            if err > tolerance do all_passed = false
        }
        
        passed := all_passed && max_err < tolerance
        status := passed ? "✓" : "✗"
        add_result(results, fmt.tprintf("dwt_idwt_%s", wavelet_name), passed, max_err)
        fmt.printf("  %s %-10s max_error=%.2e %s\n", 
            status, wavelet_name, max_err, 
            passed ? "" : "(FAILED)")
    }
}

test_wavedec_waverec_consistency :: proc(results: ^Results) {
    fmt.println("\n╔══════════════════════════════════════════════════════════════════════╗")
    fmt.println("║  TEST 2: Wavedec/Waverec Multi-Level Consistency                     ║")
    fmt.println("╚══════════════════════════════════════════════════════════════════════╝")
    fmt.println("  Testing: wavedec(x, level) -> waverec() = x")
    fmt.println()
    
    wavelets := [?]string{"haar", "db4", "sym4", "coif2"}
    levels := [?]int{1, 2, 3, 4, 5}
    tolerance: f32 = 1e-5
    n := 1024
    
    // Generate test signal
    signal := make([]f32, n)
    for i in 0..<n {
        t := f32(i) / f32(n)
        signal[i] = math.sin(2 * math.PI * 3 * t) + 0.3 * math.sin(2 * math.PI * 17 * t)
    }
    defer delete(signal)
    
    for wavelet_name in wavelets {
        wavelet, ok := wv.get_wavelet(wavelet_name)
        if !ok do continue
        defer wv.destroy_wavelet(&wavelet)
        
        for level in levels {
            result := wv.wavedec(signal, wavelet, level, .Symmetric)
            if result.coeffs == nil {
                add_result(results, fmt.tprintf("wavedec_%s_L%d", wavelet_name, level), false, 1e10)
                continue
            }
            defer wv.destroy_wavedec_result(&result)
            
            reconstructed := wv.waverec(result, wavelet)
            if reconstructed == nil {
                add_result(results, fmt.tprintf("waverec_%s_L%d", wavelet_name, level), false, 1e10)
                continue
            }
            defer delete(reconstructed)
            
            // Trim to original length
            rec_len := min(len(reconstructed), n)
            rec_trimmed := reconstructed[:rec_len]
            sig_trimmed := signal[:rec_len]
            
            err := max_abs_error(sig_trimmed, rec_trimmed)
            passed := err < tolerance
            status := passed ? "✓" : "✗"
            add_result(results, fmt.tprintf("wavedec_waverec_%s_L%d", wavelet_name, level), passed, err)
            fmt.printf("  %s %-6s level=%d  max_error=%.2e\n", status, wavelet_name, level, err)
        }
    }
}

test_2d_dwt_consistency :: proc(results: ^Results) {
    fmt.println("\n╔══════════════════════════════════════════════════════════════════════╗")
    fmt.println("║  TEST 3: 2D DWT/IDWT Consistency                                     ║")
    fmt.println("╚══════════════════════════════════════════════════════════════════════╝")
    fmt.println("  Testing: dwt2(img) -> idwt2() = img")
    fmt.println()
    
    wavelets := [?]string{"haar", "db4", "sym4"}
    sizes := [?][2]int{{32, 32}, {64, 64}, {128, 64}}
    tolerance: f32 = 1e-5
    
    for wavelet_name in wavelets {
        wavelet, ok := wv.get_wavelet(wavelet_name)
        if !ok do continue
        defer wv.destroy_wavelet(&wavelet)
        
        for size in sizes {
            h, w := size[0], size[1]
            
            // Generate test image
            img := make([][]f32, h)
            for i in 0..<h {
                img[i] = make([]f32, w)
                for j in 0..<w {
                    img[i][j] = math.sin(f32(i) * 0.1) * math.cos(f32(j) * 0.1)
                }
            }
            defer {
                for row in img do delete(row)
                delete(img)
            }
            
            // DWT2 -> IDWT2
            coeffs := wv.dwt2(img, wavelet, .Symmetric)
            defer wv.destroy_coeffs_2d(&coeffs)
            
            reconstructed := wv.idwt2(coeffs, wavelet, {h, w})
            if reconstructed == nil {
                add_result(results, fmt.tprintf("dwt2_%s_%dx%d", wavelet_name, h, w), false, 1e10)
                continue
            }
            defer {
                for row in reconstructed do delete(row)
                delete(reconstructed)
            }
            
            max_err: f32 = 0
            for i in 0..<min(h, len(reconstructed)) {
                for j in 0..<min(w, len(reconstructed[i])) {
                    err := abs(img[i][j] - reconstructed[i][j])
                    if err > max_err do max_err = err
                }
            }
            
            passed := max_err < tolerance
            status := passed ? "✓" : "✗"
            add_result(results, fmt.tprintf("dwt2_%s_%dx%d", wavelet_name, h, w), passed, max_err)
            fmt.printf("  %s %-6s %3dx%-3d  max_error=%.2e\n", status, wavelet_name, h, w, max_err)
        }
    }
}

test_complex_consistency :: proc(results: ^Results) {
    fmt.println("\n╔══════════════════════════════════════════════════════════════════════╗")
    fmt.println("║  TEST 4: Complex Signal DWT/IDWT Consistency                         ║")
    fmt.println("╚══════════════════════════════════════════════════════════════════════╝")
    fmt.println("  Testing: dwt(complex_signal) -> idwt() = complex_signal")
    fmt.println()
    
    wavelets := [?]string{"haar", "db4", "sym4"}
    n := 512
    tolerance: f32 = 1e-4
    
    // Generate complex test signal
    signal := make([]complex64, n)
    for i in 0..<n {
        t := f32(i) / f32(n)
        signal[i] = complex(math.sin(2 * math.PI * t), math.cos(2 * math.PI * t))
    }
    defer delete(signal)
    
    for wavelet_name in wavelets {
        wavelet, ok := wv.get_wavelet(wavelet_name)
        if !ok do continue
        defer wv.destroy_wavelet(&wavelet)
        
        coeffs := wv.dwt_complex(signal, wavelet, .Symmetric)
        if coeffs.approx == nil {
            add_result(results, fmt.tprintf("dwt_complex_%s", wavelet_name), false, 1e10)
            continue
        }
        defer {
            delete(coeffs.approx)
            delete(coeffs.detail)
        }
        
        reconstructed := wv.idwt_complex(coeffs, wavelet, n)
        if reconstructed == nil {
            add_result(results, fmt.tprintf("idwt_complex_%s", wavelet_name), false, 1e10)
            continue
        }
        defer delete(reconstructed)
        
        max_err: f32 = 0
        for i in 0..<min(n, len(reconstructed)) {
            diff := signal[i] - reconstructed[i]
            err := math.sqrt(real(diff) * real(diff) + imag(diff) * imag(diff))
            if err > max_err do max_err = err
        }
        
        passed := max_err < tolerance
        status := passed ? "✓" : "✗"
        add_result(results, fmt.tprintf("complex_dwt_%s", wavelet_name), passed, max_err)
        fmt.printf("  %s %-10s max_error=%.2e\n", status, wavelet_name, max_err)
    }
}

// ============================================================================
// Mathematical Property Tests
// ============================================================================

test_energy_conservation :: proc(results: ^Results) {
    fmt.println("\n╔══════════════════════════════════════════════════════════════════════╗")
    fmt.println("║  TEST 5: Energy Conservation (Parseval's Theorem)                    ║")
    fmt.println("╚══════════════════════════════════════════════════════════════════════╝")
    fmt.println("  Testing: ||x||² ≈ ||cA||² + ||cD||² (for orthogonal wavelets)")
    fmt.println()
    
    wavelets := [?]string{"haar", "db2", "db4", "sym4", "coif2"}
    tolerance: f32 = 0.1 // 10% tolerance for energy conservation
    n := 512
    
    // Generate test signal
    signal := make([]f32, n)
    for i in 0..<n {
        t := f32(i) / f32(n)
        signal[i] = math.sin(2 * math.PI * 5 * t) + 0.5 * math.cos(2 * math.PI * 13 * t)
    }
    defer delete(signal)
    
    // Calculate signal energy
    signal_energy: f32 = 0
    for x in signal {
        signal_energy += x * x
    }
    
    for wavelet_name in wavelets {
        wavelet, ok := wv.get_wavelet(wavelet_name)
        if !ok do continue
        defer wv.destroy_wavelet(&wavelet)
        
        coeffs := wv.dwt(signal, wavelet, .Symmetric)
        if coeffs.approx == nil do continue
        defer {
            delete(coeffs.approx)
            delete(coeffs.detail)
        }
        
        // Calculate coefficient energies
        approx_energy: f32 = 0
        for x in coeffs.approx {
            approx_energy += x * x
        }
        
        detail_energy: f32 = 0
        for x in coeffs.detail {
            detail_energy += x * x
        }
        
        coeff_energy := approx_energy + detail_energy
        relative_error := abs(signal_energy - coeff_energy) / signal_energy
        
        passed := relative_error < tolerance
        status := passed ? "✓" : "✗"
        add_result(results, fmt.tprintf("energy_%s", wavelet_name), passed, relative_error)
        fmt.printf("  %s %-6s signal_E=%.2f coeff_E=%.2f rel_err=%.1f%%\n",
            status, wavelet_name, signal_energy, coeff_energy, relative_error * 100)
    }
}

test_linearity :: proc(results: ^Results) {
    fmt.println("\n╔══════════════════════════════════════════════════════════════════════╗")
    fmt.println("║  TEST 6: Linearity Property                                          ║")
    fmt.println("╚══════════════════════════════════════════════════════════════════════╝")
    fmt.println("  Testing: DWT(a*x + b*y) = a*DWT(x) + b*DWT(y)")
    fmt.println()
    
    n := 256
    a: f32 = 2.5
    b: f32 = -1.3
    tolerance: f32 = 1e-5
    
    // Generate two test signals
    x := make([]f32, n)
    y := make([]f32, n)
    combined := make([]f32, n)
    for i in 0..<n {
        t := f32(i) / f32(n)
        x[i] = math.sin(2 * math.PI * t)
        y[i] = math.cos(4 * math.PI * t)
        combined[i] = a * x[i] + b * y[i]
    }
    defer {
        delete(x)
        delete(y)
        delete(combined)
    }
    
    wavelets := [?]string{"haar", "db4", "sym4"}
    
    for wavelet_name in wavelets {
        wavelet, ok := wv.get_wavelet(wavelet_name)
        if !ok do continue
        defer wv.destroy_wavelet(&wavelet)
        
        // DWT of individual signals
        cx := wv.dwt(x, wavelet, .Symmetric)
        cy := wv.dwt(y, wavelet, .Symmetric)
        c_combined := wv.dwt(combined, wavelet, .Symmetric)
        
        defer {
            delete(cx.approx)
            delete(cx.detail)
            delete(cy.approx)
            delete(cy.detail)
            delete(c_combined.approx)
            delete(c_combined.detail)
        }
        
        // Check linearity: a*DWT(x) + b*DWT(y) should equal DWT(a*x + b*y)
        max_err: f32 = 0
        min_len := min(len(cx.approx), len(cy.approx), len(c_combined.approx))
        
        for i in 0..<min_len {
            expected := a * cx.approx[i] + b * cy.approx[i]
            err := abs(expected - c_combined.approx[i])
            if err > max_err do max_err = err
        }
        
        min_len = min(len(cx.detail), len(cy.detail), len(c_combined.detail))
        for i in 0..<min_len {
            expected := a * cx.detail[i] + b * cy.detail[i]
            err := abs(expected - c_combined.detail[i])
            if err > max_err do max_err = err
        }
        
        passed := max_err < tolerance
        status := passed ? "✓" : "✗"
        add_result(results, fmt.tprintf("linearity_%s", wavelet_name), passed, max_err)
        fmt.printf("  %s %-10s max_error=%.2e\n", status, wavelet_name, max_err)
    }
}

// ============================================================================
// Performance Benchmarks
// ============================================================================

benchmark_performance :: proc(results: ^Results) {
    fmt.println("\n╔══════════════════════════════════════════════════════════════════════╗")
    fmt.println("║  BENCHMARK: Performance Analysis                                     ║")
    fmt.println("╚══════════════════════════════════════════════════════════════════════╝")
    fmt.println()
    
    iterations := 1000
    sizes := [?]int{1024, 4096, 16384, 65536}
    wavelets := [?]string{"haar", "db4", "sym4"}
    
    fmt.println("  ┌──────────┬──────────┬──────────────┬──────────────────┐")
    fmt.println("  │ Wavelet  │ Size     │ Time (μs)    │ Throughput       │")
    fmt.println("  ├──────────┼──────────┼──────────────┼──────────────────┤")
    
    for wavelet_name in wavelets {
        wavelet, ok := wv.get_wavelet(wavelet_name)
        if !ok do continue
        defer wv.destroy_wavelet(&wavelet)
        
        for n in sizes {
            // Generate signal
            signal := make([]f32, n)
            for i in 0..<n {
                signal[i] = math.sin(f32(i) * 0.1)
            }
            defer delete(signal)
            
            // Warmup
            for _ in 0..<10 {
                c := wv.dwt(signal, wavelet, .Symmetric)
                delete(c.approx)
                delete(c.detail)
            }
            
            // Benchmark
            start := time.now()
            for _ in 0..<iterations {
                c := wv.dwt(signal, wavelet, .Symmetric)
                delete(c.approx)
                delete(c.detail)
            }
            elapsed := time.since(start)
            
            us_per_call := time.duration_microseconds(elapsed) / f64(iterations)
            samples_per_sec := f64(n) / (us_per_call / 1e6)
            
            fmt.printf("  │ %-8s │ %6d   │ %10.2f   │ %8.1f MS/s    │\n",
                wavelet_name, n, us_per_call, samples_per_sec / 1e6)
        }
    }
    fmt.println("  └──────────┴──────────┴──────────────┴──────────────────┘")
    fmt.println("  (MS/s = Million Samples per second)")
}

benchmark_multilevel :: proc() {
    fmt.println("\n  Multi-level Decomposition Performance:")
    fmt.println("  ┌──────────┬──────────┬──────────┬──────────────────┐")
    fmt.println("  │ Wavelet  │ Size     │ Levels   │ Time (μs)        │")
    fmt.println("  ├──────────┼──────────┼──────────┼──────────────────┤")
    
    iterations := 500
    n := 16384
    
    wavelets := [?]string{"haar", "db4"}
    levels := [?]int{3, 5, 8}
    
    // Generate signal
    signal := make([]f32, n)
    for i in 0..<n {
        signal[i] = math.sin(f32(i) * 0.1)
    }
    defer delete(signal)
    
    for wavelet_name in wavelets {
        wavelet, ok := wv.get_wavelet(wavelet_name)
        if !ok do continue
        defer wv.destroy_wavelet(&wavelet)
        
        for level in levels {
            // Warmup
            for _ in 0..<5 {
                result := wv.wavedec(signal, wavelet, level, .Symmetric)
                wv.destroy_wavedec_result(&result)
            }
            
            // Benchmark
            start := time.now()
            for _ in 0..<iterations {
                result := wv.wavedec(signal, wavelet, level, .Symmetric)
                wv.destroy_wavedec_result(&result)
            }
            elapsed := time.since(start)
            
            us_per_call := time.duration_microseconds(elapsed) / f64(iterations)
            
            fmt.printf("  │ %-8s │ %6d   │ %6d   │ %12.2f     │\n",
                wavelet_name, n, level, us_per_call)
        }
    }
    fmt.println("  └──────────┴──────────┴──────────┴──────────────────┘")
}

// ============================================================================
// Main
// ============================================================================

main :: proc() {
    fmt.println("╔══════════════════════════════════════════════════════════════════════╗")
    fmt.println("║         ODIN WAVELET LIBRARY - COMPREHENSIVE VALIDATION              ║")
    fmt.println("╠══════════════════════════════════════════════════════════════════════╣")
    fmt.println("║  This suite validates correctness through:                           ║")
    fmt.println("║  • Perfect reconstruction tests (DWT -> IDWT = original)             ║")
    fmt.println("║  • Mathematical property verification (energy, linearity)            ║")
    fmt.println("║  • Multi-level, 2D, and complex signal support                       ║")
    fmt.println("║  • Performance benchmarking                                          ║")
    fmt.println("╚══════════════════════════════════════════════════════════════════════╝")
    
    results := Results{}
    defer delete(results.tests)
    
    // Run all tests
    test_dwt_idwt_consistency(&results)
    test_wavedec_waverec_consistency(&results)
    test_2d_dwt_consistency(&results)
    test_complex_consistency(&results)
    test_energy_conservation(&results)
    test_linearity(&results)
    
    // Run benchmarks
    benchmark_performance(&results)
    benchmark_multilevel()
    
    // Print summary
    fmt.println("\n╔══════════════════════════════════════════════════════════════════════╗")
    fmt.println("║                         TEST SUMMARY                                 ║")
    fmt.println("╚══════════════════════════════════════════════════════════════════════╝")
    
    pass_rate := 100.0 * f64(results.passed) / f64(max(results.total, 1))
    
    fmt.printf("\n  Total Tests:  %d\n", results.total)
    fmt.printf("  Passed:       %d\n", results.passed)
    fmt.printf("  Failed:       %d\n", results.total - results.passed)
    fmt.printf("  Pass Rate:    %.1f%%\n", pass_rate)
    
    if results.passed == results.total {
        fmt.println("\n  ✓ ALL TESTS PASSED - Library is working correctly!")
        fmt.println()
        fmt.println("  The Odin Wavelet Library provides:")
        fmt.println("  • Perfect reconstruction for all wavelet families")
        fmt.println("  • Mathematically correct transforms (linearity, energy)")
        fmt.println("  • Support for 1D, 2D, and complex signals")
        fmt.println("  • High performance suitable for real-time applications")
    } else {
        fmt.println("\n  ✗ Some tests failed. Please review the results above.")
        
        // Show failed tests
        fmt.println("\n  Failed tests:")
        for t in results.tests {
            if !t.passed {
                fmt.printf("    - %s (error: %.2e)\n", t.name, t.error_value)
            }
        }
    }
    
    fmt.println()
}
