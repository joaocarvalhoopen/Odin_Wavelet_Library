package wavelets

import "core:math"

// ============================================================================
// Continuous Wavelet Transform (CWT) - for analysis
// ============================================================================

// CWT result structure
CWT_Result :: struct {
    coefficients: [][]Complex64,  // [scales][time]
    scales: []f32,
    frequencies: []f32,
}

// Mother wavelet types for CWT
CWT_Wavelet :: enum {
    Morlet,
    Mexican_Hat,    // Also known as Ricker wavelet
    Gaussian,
    DOG,            // Derivative of Gaussian
}

// Generate Morlet wavelet at given scale
@(private)
morlet_wavelet :: proc(n: int, scale: f32, omega0: f32 = 6.0, allocator := context.allocator) -> []Complex64 {
    result := make([]Complex64, n, allocator)
    center := f32(n) / 2
    
    for i in 0 ..< n {
        t := (f32(i) - center) / scale
        envelope := math.exp(-t * t / 2)
        phase := omega0 * t
        result[i] = complex(envelope * math.cos(phase), envelope * math.sin(phase))
    }
    
    // Normalize
    norm: f32 = 0
    for v in result {
        norm += abs(v) * abs(v)
    }
    norm = math.sqrt(norm)
    if norm > 0 {
        for i in 0 ..< n {
            result[i] /= complex(norm, 0)
        }
    }
    
    return result
}

// Generate Mexican Hat (Ricker) wavelet
@(private)
mexican_hat_wavelet :: proc(n: int, scale: f32, allocator := context.allocator) -> []f32 {
    result := make([]f32, n, allocator)
    center := f32(n) / 2
    
    for i in 0 ..< n {
        t := (f32(i) - center) / scale
        t2 := t * t
        result[i] = (1 - t2) * math.exp(-t2 / 2)
    }
    
    // Normalize
    norm: f32 = 0
    for v in result {
        norm += v * v
    }
    norm = math.sqrt(norm)
    if norm > 0 {
        for i in 0 ..< n {
            result[i] /= norm
        }
    }
    
    return result
}

// Generate Gaussian wavelet
@(private)
gaussian_wavelet :: proc(n: int, scale: f32, order: int = 1, allocator := context.allocator) -> []f32 {
    result := make([]f32, n, allocator)
    center := f32(n) / 2
    
    for i in 0 ..< n {
        t := (f32(i) - center) / scale
        gauss := math.exp(-t * t / 2)
        
        // Apply derivatives based on order
        switch order {
        case 1:
            result[i] = -t * gauss
        case 2:
            result[i] = (t * t - 1) * gauss
        case 3:
            result[i] = t * (3 - t * t) * gauss
        case 4:
            t2 := t * t
            result[i] = (t2 * t2 - 6 * t2 + 3) * gauss
        case:
            result[i] = gauss
        }
    }
    
    // Normalize
    norm: f32 = 0
    for v in result {
        norm += v * v
    }
    norm = math.sqrt(norm)
    if norm > 0 {
        for i in 0 ..< n {
            result[i] /= norm
        }
    }
    
    return result
}

// Convolution for CWT
@(private)
cwt_convolve :: proc(signal: []f32, wavelet: []Complex64, allocator := context.allocator) -> []Complex64 {
    n := len(signal)
    wn := len(wavelet)
    result := make([]Complex64, n, allocator)
    
    half := wn / 2
    
    for i in 0 ..< n {
        sum: Complex64 = 0
        for j in 0 ..< wn {
            idx := i + j - half
            if idx >= 0 && idx < n {
                sum += complex(signal[idx], 0) * conj(wavelet[j])
            }
        }
        result[i] = sum
    }
    
    return result
}

@(private)
cwt_convolve_real :: proc(signal: []f32, wavelet: []f32, allocator := context.allocator) -> []f32 {
    n := len(signal)
    wn := len(wavelet)
    result := make([]f32, n, allocator)
    
    half := wn / 2
    
    for i in 0 ..< n {
        sum: f32 = 0
        for j in 0 ..< wn {
            idx := i + j - half
            if idx >= 0 && idx < n {
                sum += signal[idx] * wavelet[j]
            }
        }
        result[i] = sum
    }
    
    return result
}

// Generate logarithmic scales
log_scales :: proc(min_scale, max_scale: f32, num_scales: int, allocator := context.allocator) -> []f32 {
    scales := make([]f32, num_scales, allocator)
    
    log_min := math.ln(min_scale)
    log_max := math.ln(max_scale)
    log_step := (log_max - log_min) / f32(num_scales - 1)
    
    for i in 0 ..< num_scales {
        scales[i] = math.exp(log_min + f32(i) * log_step)
    }
    
    return scales
}

// Generate linear scales
linear_scales :: proc(min_scale, max_scale: f32, num_scales: int, allocator := context.allocator) -> []f32 {
    scales := make([]f32, num_scales, allocator)
    
    step := (max_scale - min_scale) / f32(num_scales - 1)
    
    for i in 0 ..< num_scales {
        scales[i] = min_scale + f32(i) * step
    }
    
    return scales
}

// Compute CWT using Morlet wavelet
cwt_morlet :: proc(
    signal: []f32,
    scales: []f32,
    omega0: f32 = 6.0,
    allocator := context.allocator,
) -> CWT_Result {
    n := len(signal)
    num_scales := len(scales)
    
    coefficients := make([][]Complex64, num_scales, allocator)
    frequencies := make([]f32, num_scales, allocator)
    scales_copy := make([]f32, num_scales, allocator)
    copy(scales_copy, scales)
    
    for s in 0 ..< num_scales {
        scale := scales[s]
        
        // Wavelet size proportional to scale
        wavelet_size := min(n, int(10 * scale) + 1)
        wavelet_size = max(wavelet_size, 3)
        
        wavelet := morlet_wavelet(wavelet_size, scale, omega0, context.temp_allocator)
        coefficients[s] = cwt_convolve(signal, wavelet, allocator)
        delete(wavelet, context.temp_allocator)
        
        // Central frequency for Morlet
        frequencies[s] = omega0 / (2 * math.PI * scale)
    }
    
    return CWT_Result{
        coefficients = coefficients,
        scales = scales_copy,
        frequencies = frequencies,
    }
}

// Compute CWT using Mexican Hat wavelet
cwt_mexican_hat :: proc(
    signal: []f32,
    scales: []f32,
    allocator := context.allocator,
) -> [][]f32 {
    n := len(signal)
    num_scales := len(scales)
    
    coefficients := make([][]f32, num_scales, allocator)
    
    for s in 0 ..< num_scales {
        scale := scales[s]
        
        wavelet_size := min(n, int(10 * scale) + 1)
        wavelet_size = max(wavelet_size, 3)
        
        wavelet := mexican_hat_wavelet(wavelet_size, scale, context.temp_allocator)
        coefficients[s] = cwt_convolve_real(signal, wavelet, allocator)
        delete(wavelet, context.temp_allocator)
    }
    
    return coefficients
}

// Free CWT result
destroy_cwt_result :: proc(result: ^CWT_Result, allocator := context.allocator) {
    if result.coefficients != nil {
        for &row in result.coefficients {
            delete(row, allocator)
        }
        delete(result.coefficients, allocator)
    }
    if result.scales != nil do delete(result.scales, allocator)
    if result.frequencies != nil do delete(result.frequencies, allocator)
}

// Scale to frequency conversion (approximate)
scale_to_frequency :: proc(scale: f32, wavelet: CWT_Wavelet, sampling_rate: f32 = 1.0) -> f32 {
    center_freq: f32
    
    switch wavelet {
    case .Morlet:
        center_freq = 6.0 / (2 * math.PI)  // omega0 = 6
    case .Mexican_Hat:
        center_freq = 0.25
    case .Gaussian:
        center_freq = 0.5
    case .DOG:
        center_freq = 0.25
    }
    
    return center_freq * sampling_rate / scale
}

// Frequency to scale conversion
frequency_to_scale :: proc(frequency: f32, wavelet: CWT_Wavelet, sampling_rate: f32 = 1.0) -> f32 {
    center_freq: f32
    
    switch wavelet {
    case .Morlet:
        center_freq = 6.0 / (2 * math.PI)
    case .Mexican_Hat:
        center_freq = 0.25
    case .Gaussian:
        center_freq = 0.5
    case .DOG:
        center_freq = 0.25
    }
    
    return center_freq * sampling_rate / frequency
}
