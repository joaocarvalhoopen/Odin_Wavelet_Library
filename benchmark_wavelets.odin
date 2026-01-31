package main

import "core:fmt"
import "core:math"
import "core:math/rand"
import "core:time"
import wv "wavelets"

// Benchmark configuration
WARMUP_ITERATIONS :: 3
BENCHMARK_ITERATIONS :: 100

Benchmark_Result :: struct {
    name: string,
    total_time: time.Duration,
    avg_time: time.Duration,
    ops_per_sec: f64,
    signal_size: int,
}

// Generate test signals
generate_random_signal :: proc(n: int, allocator := context.allocator) -> []f32 {
    signal := make([]f32, n, allocator)
    for i in 0 ..< n {
        signal[i] = rand.float32() * 2 - 1
    }
    return signal
}

generate_random_complex :: proc(n: int, allocator := context.allocator) -> []wv.Complex64 {
    signal := make([]wv.Complex64, n, allocator)
    for i in 0 ..< n {
        signal[i] = complex(rand.float32() * 2 - 1, rand.float32() * 2 - 1)
    }
    return signal
}

generate_random_image :: proc(rows, cols: int, allocator := context.allocator) -> [][]f32 {
    image := make([][]f32, rows, allocator)
    for i in 0 ..< rows {
        image[i] = make([]f32, cols, allocator)
        for j in 0 ..< cols {
            image[i][j] = rand.float32() * 2 - 1
        }
    }
    return image
}

free_image :: proc(image: [][]f32) {
    for row in image {
        delete(row)
    }
    delete(image)
}

// Print formatted benchmark result
print_benchmark :: proc(result: Benchmark_Result) {
    avg_us := f64(time.duration_microseconds(result.avg_time))
    fmt.printf("│ %-35s │ %8d │ %10.2f μs │ %12.0f │\n",
               result.name, result.signal_size, avg_us, result.ops_per_sec)
}

// Benchmark 1D DWT
benchmark_dwt_1d :: proc(signal: []f32, wavelet: wv.Wavelet, name: string) -> Benchmark_Result {
    // Warmup
    for _ in 0 ..< WARMUP_ITERATIONS {
        coeffs := wv.dwt(signal, wavelet)
        delete(coeffs.approx)
        delete(coeffs.detail)
    }
    
    // Benchmark
    start := time.now()
    for _ in 0 ..< BENCHMARK_ITERATIONS {
        coeffs := wv.dwt(signal, wavelet)
        delete(coeffs.approx)
        delete(coeffs.detail)
    }
    total := time.since(start)
    
    avg := total / BENCHMARK_ITERATIONS
    ops := f64(BENCHMARK_ITERATIONS) / time.duration_seconds(total)
    
    return Benchmark_Result{
        name = name,
        total_time = total,
        avg_time = avg,
        ops_per_sec = ops,
        signal_size = len(signal),
    }
}

// Benchmark 1D IDWT
benchmark_idwt_1d :: proc(coeffs: wv.Coeffs_1D, wavelet: wv.Wavelet, original_len: int, name: string) -> Benchmark_Result {
    // Warmup
    for _ in 0 ..< WARMUP_ITERATIONS {
        rec := wv.idwt(coeffs, wavelet, original_len)
        delete(rec)
    }
    
    // Benchmark
    start := time.now()
    for _ in 0 ..< BENCHMARK_ITERATIONS {
        rec := wv.idwt(coeffs, wavelet, original_len)
        delete(rec)
    }
    total := time.since(start)
    
    avg := total / BENCHMARK_ITERATIONS
    ops := f64(BENCHMARK_ITERATIONS) / time.duration_seconds(total)
    
    return Benchmark_Result{
        name = name,
        total_time = total,
        avg_time = avg,
        ops_per_sec = ops,
        signal_size = original_len,
    }
}

// Benchmark multi-level wavedec
benchmark_wavedec :: proc(signal: []f32, wavelet: wv.Wavelet, level: int, name: string) -> Benchmark_Result {
    // Warmup
    for _ in 0 ..< WARMUP_ITERATIONS {
        result := wv.wavedec(signal, wavelet, level)
        wv.destroy_wavedec_result(&result)
    }
    
    // Benchmark
    start := time.now()
    for _ in 0 ..< BENCHMARK_ITERATIONS {
        result := wv.wavedec(signal, wavelet, level)
        wv.destroy_wavedec_result(&result)
    }
    total := time.since(start)
    
    avg := total / BENCHMARK_ITERATIONS
    ops := f64(BENCHMARK_ITERATIONS) / time.duration_seconds(total)
    
    return Benchmark_Result{
        name = name,
        total_time = total,
        avg_time = avg,
        ops_per_sec = ops,
        signal_size = len(signal),
    }
}

// Benchmark multi-level waverec
benchmark_waverec :: proc(dec_result: wv.Wavedec_Result, wavelet: wv.Wavelet, name: string) -> Benchmark_Result {
    // Warmup
    for _ in 0 ..< WARMUP_ITERATIONS {
        rec := wv.waverec(dec_result, wavelet)
        delete(rec)
    }
    
    // Benchmark
    start := time.now()
    for _ in 0 ..< BENCHMARK_ITERATIONS {
        rec := wv.waverec(dec_result, wavelet)
        delete(rec)
    }
    total := time.since(start)
    
    avg := total / BENCHMARK_ITERATIONS
    ops := f64(BENCHMARK_ITERATIONS) / time.duration_seconds(total)
    
    original_size := 0
    if len(dec_result.coeffs) > 0 {
        // Estimate original size from coefficients
        for c in dec_result.coeffs {
            original_size += len(c)
        }
    }
    
    return Benchmark_Result{
        name = name,
        total_time = total,
        avg_time = avg,
        ops_per_sec = ops,
        signal_size = original_size,
    }
}

// Benchmark 2D DWT
benchmark_dwt_2d :: proc(image: [][]f32, wavelet: wv.Wavelet, name: string) -> Benchmark_Result {
    rows := len(image)
    cols := len(image[0]) if rows > 0 else 0
    
    // Warmup
    for _ in 0 ..< WARMUP_ITERATIONS {
        coeffs := wv.dwt2(image, wavelet)
        wv.destroy_coeffs_2d(&coeffs)
    }
    
    // Benchmark
    start := time.now()
    for _ in 0 ..< BENCHMARK_ITERATIONS {
        coeffs := wv.dwt2(image, wavelet)
        wv.destroy_coeffs_2d(&coeffs)
    }
    total := time.since(start)
    
    avg := total / BENCHMARK_ITERATIONS
    ops := f64(BENCHMARK_ITERATIONS) / time.duration_seconds(total)
    
    return Benchmark_Result{
        name = name,
        total_time = total,
        avg_time = avg,
        ops_per_sec = ops,
        signal_size = rows * cols,
    }
}

// Benchmark Complex DWT
benchmark_dwt_complex :: proc(signal: []wv.Complex64, wavelet: wv.Wavelet, name: string) -> Benchmark_Result {
    // Warmup
    for _ in 0 ..< WARMUP_ITERATIONS {
        coeffs := wv.dwt_complex(signal, wavelet)
        delete(coeffs.approx)
        delete(coeffs.detail)
    }
    
    // Benchmark
    start := time.now()
    for _ in 0 ..< BENCHMARK_ITERATIONS {
        coeffs := wv.dwt_complex(signal, wavelet)
        delete(coeffs.approx)
        delete(coeffs.detail)
    }
    total := time.since(start)
    
    avg := total / BENCHMARK_ITERATIONS
    ops := f64(BENCHMARK_ITERATIONS) / time.duration_seconds(total)
    
    return Benchmark_Result{
        name = name,
        total_time = total,
        avg_time = avg,
        ops_per_sec = ops,
        signal_size = len(signal),
    }
}

// Benchmark SWT
benchmark_swt :: proc(signal: []f32, wavelet: wv.Wavelet, level: int, name: string) -> Benchmark_Result {
    // Warmup
    for _ in 0 ..< WARMUP_ITERATIONS {
        result := wv.swt(signal, wavelet, level)
        wv.destroy_swt_result(&result)
    }
    
    // Benchmark
    start := time.now()
    for _ in 0 ..< BENCHMARK_ITERATIONS {
        result := wv.swt(signal, wavelet, level)
        wv.destroy_swt_result(&result)
    }
    total := time.since(start)
    
    avg := total / BENCHMARK_ITERATIONS
    ops := f64(BENCHMARK_ITERATIONS) / time.duration_seconds(total)
    
    return Benchmark_Result{
        name = name,
        total_time = total,
        avg_time = avg,
        ops_per_sec = ops,
        signal_size = len(signal),
    }
}

// Benchmark CWT
benchmark_cwt_morlet :: proc(signal: []f32, scales: []f32, name: string) -> Benchmark_Result {
    iters := BENCHMARK_ITERATIONS / 10  // CWT is slower
    
    // Warmup
    for _ in 0 ..< WARMUP_ITERATIONS {
        result := wv.cwt_morlet(signal, scales)
        wv.destroy_cwt_result(&result)
    }
    
    // Benchmark
    start := time.now()
    for _ in 0 ..< iters {
        result := wv.cwt_morlet(signal, scales)
        wv.destroy_cwt_result(&result)
    }
    total := time.since(start)
    
    avg := total / time.Duration(iters)
    ops := f64(iters) / time.duration_seconds(total)
    
    return Benchmark_Result{
        name = name,
        total_time = total,
        avg_time = avg,
        ops_per_sec = ops,
        signal_size = len(signal),
    }
}

// Benchmark denoising
benchmark_denoise :: proc(signal: []f32, wavelet: wv.Wavelet, name: string) -> Benchmark_Result {
    iters := BENCHMARK_ITERATIONS / 2
    
    // Warmup
    for _ in 0 ..< WARMUP_ITERATIONS {
        denoised := wv.denoise(signal, wavelet, 4)
        delete(denoised)
    }
    
    // Benchmark
    start := time.now()
    for _ in 0 ..< iters {
        denoised := wv.denoise(signal, wavelet, 4)
        delete(denoised)
    }
    total := time.since(start)
    
    avg := total / time.Duration(iters)
    ops := f64(iters) / time.duration_seconds(total)
    
    return Benchmark_Result{
        name = name,
        total_time = total,
        avg_time = avg,
        ops_per_sec = ops,
        signal_size = len(signal),
    }
}

print_header :: proc() {
    fmt.println("┌─────────────────────────────────────┬──────────┬────────────────┬──────────────┐")
    fmt.println("│ Benchmark                           │ Size     │ Avg Time       │ Ops/sec      │")
    fmt.println("├─────────────────────────────────────┼──────────┼────────────────┼──────────────┤")
}

print_footer :: proc() {
    fmt.println("└─────────────────────────────────────┴──────────┴────────────────┴──────────────┘")
}

print_section :: proc(name: string) {
    fmt.println("├─────────────────────────────────────┴──────────┴────────────────┴──────────────┤")
    fmt.printf("│ %-75s │\n", name)
    fmt.println("├─────────────────────────────────────┬──────────┬────────────────┬──────────────┤")
}

main :: proc() {
    fmt.println("╔══════════════════════════════════════════════════════════════════════════════╗")
    fmt.println("║                 Odin Wavelet Library - Benchmark Suite                       ║")
    fmt.printf("║                 Iterations: %d (warmup: %d)                                  ║\n", 
               BENCHMARK_ITERATIONS, WARMUP_ITERATIONS)
    fmt.println("╚══════════════════════════════════════════════════════════════════════════════╝")
    fmt.println()
    
    // Create wavelets
    haar, _ := wv.get_wavelet("haar")
    defer wv.destroy_wavelet(&haar)
    
    db4, _ := wv.get_wavelet("db4")
    defer wv.destroy_wavelet(&db4)
    
    db8, _ := wv.get_wavelet("db8")
    defer wv.destroy_wavelet(&db8)
    
    sym6, _ := wv.get_wavelet("sym6")
    defer wv.destroy_wavelet(&sym6)
    
    coif2, _ := wv.get_wavelet("coif2")
    defer wv.destroy_wavelet(&coif2)
    
    // Generate test data of various sizes
    sizes := []int{256, 1024, 4096, 16384, 65536}
    
    print_header()
    
    // =====================================================================
    // 1D DWT Benchmarks
    // =====================================================================
    print_section("1D Discrete Wavelet Transform (DWT)")
    
    for size in sizes {
        signal := generate_random_signal(size)
        defer delete(signal)
        
        // Haar (fastest)
        print_benchmark(benchmark_dwt_1d(signal, haar, fmt.tprintf("DWT Haar (n=%d)", size)))
    }
    
    // Test different wavelets at fixed size
    signal_4k := generate_random_signal(4096)
    defer delete(signal_4k)
    
    print_benchmark(benchmark_dwt_1d(signal_4k, db4, "DWT db4 (n=4096)"))
    print_benchmark(benchmark_dwt_1d(signal_4k, db8, "DWT db8 (n=4096)"))
    print_benchmark(benchmark_dwt_1d(signal_4k, sym6, "DWT sym6 (n=4096)"))
    print_benchmark(benchmark_dwt_1d(signal_4k, coif2, "DWT coif2 (n=4096)"))
    
    // =====================================================================
    // 1D IDWT Benchmarks
    // =====================================================================
    print_section("1D Inverse Discrete Wavelet Transform (IDWT)")
    
    coeffs := wv.dwt(signal_4k, db4)
    defer {
        delete(coeffs.approx)
        delete(coeffs.detail)
    }
    
    print_benchmark(benchmark_idwt_1d(coeffs, db4, 4096, "IDWT db4 (n=4096)"))
    
    // =====================================================================
    // Multi-level decomposition
    // =====================================================================
    print_section("Multi-level Decomposition (wavedec/waverec)")
    
    for size in sizes {
        signal := generate_random_signal(size)
        defer delete(signal)
        
        print_benchmark(benchmark_wavedec(signal, db4, 4, fmt.tprintf("wavedec db4 L=4 (n=%d)", size)))
    }
    
    // Waverec benchmark
    dec_result := wv.wavedec(signal_4k, db4, 4)
    defer wv.destroy_wavedec_result(&dec_result)
    print_benchmark(benchmark_waverec(dec_result, db4, "waverec db4 L=4"))
    
    // =====================================================================
    // 2D DWT Benchmarks
    // =====================================================================
    print_section("2D Discrete Wavelet Transform")
    
    image_sizes := [][2]int{{32, 32}, {64, 64}, {128, 128}, {256, 256}, {512, 512}}
    
    for size in image_sizes {
        image := generate_random_image(size[0], size[1])
        defer free_image(image)
        
        print_benchmark(benchmark_dwt_2d(image, db4, fmt.tprintf("DWT2 db4 (%dx%d)", size[0], size[1])))
    }
    
    // =====================================================================
    // Complex DWT Benchmarks
    // =====================================================================
    print_section("Complex Signal DWT")
    
    for size in sizes[:3] {  // Only first 3 sizes
        signal := generate_random_complex(size)
        defer delete(signal)
        
        print_benchmark(benchmark_dwt_complex(signal, db4, fmt.tprintf("DWT Complex db4 (n=%d)", size)))
    }
    
    // =====================================================================
    // SWT Benchmarks
    // =====================================================================
    print_section("Stationary Wavelet Transform (SWT)")
    
    swt_sizes := []int{256, 512, 1024, 2048}
    for size in swt_sizes {
        signal := generate_random_signal(size)
        defer delete(signal)
        
        print_benchmark(benchmark_swt(signal, db4, 4, fmt.tprintf("SWT db4 L=4 (n=%d)", size)))
    }
    
    // =====================================================================
    // CWT Benchmarks
    // =====================================================================
    print_section("Continuous Wavelet Transform (CWT)")
    
    scales := wv.log_scales(1, 64, 32)
    defer delete(scales)
    
    for size in sizes[:3] {
        signal := generate_random_signal(size)
        defer delete(signal)
        
        print_benchmark(benchmark_cwt_morlet(signal, scales, fmt.tprintf("CWT Morlet 32 scales (n=%d)", size)))
    }
    
    // =====================================================================
    // Denoising Benchmarks
    // =====================================================================
    print_section("Denoising")
    
    for size in sizes[:3] {
        signal := generate_random_signal(size)
        defer delete(signal)
        
        print_benchmark(benchmark_denoise(signal, sym6, fmt.tprintf("Denoise sym6 (n=%d)", size)))
    }
    
    print_footer()
    
    // =====================================================================
    // Summary Statistics
    // =====================================================================
    fmt.println()
    fmt.println("Summary:")
    fmt.println("────────")
    
    // Quick throughput test
    signal_64k := generate_random_signal(65536)
    defer delete(signal_64k)
    
    start := time.now()
    iters := 1000
    for _ in 0 ..< iters {
        c := wv.dwt(signal_64k, haar)
        delete(c.approx)
        delete(c.detail)
    }
    total := time.since(start)
    
    samples_per_sec := f64(65536 * iters) / time.duration_seconds(total)
    fmt.printf("Peak throughput (Haar, 64K): %.2f M samples/sec\n", samples_per_sec / 1_000_000)
    
    start = time.now()
    for _ in 0 ..< iters {
        c := wv.dwt(signal_64k, db4)
        delete(c.approx)
        delete(c.detail)
    }
    total = time.since(start)
    
    samples_per_sec = f64(65536 * iters) / time.duration_seconds(total)
    fmt.printf("Peak throughput (db4, 64K):  %.2f M samples/sec\n", samples_per_sec / 1_000_000)
    
    fmt.println()
    fmt.println("Benchmark complete!")
}
