package wavelets

import "core:math"

// ============================================================================
// Signal Processing Utilities
// ============================================================================

// Threshold types for denoising
Threshold_Type :: enum {
    Hard,
    Soft,
    Garrote,   // Non-negative garrote
}

// Hard thresholding: set values below threshold to zero
threshold_hard :: proc(data: []f32, thresh: f32) {
    for i in 0 ..< len(data) {
        if abs(data[i]) < thresh {
            data[i] = 0
        }
    }
}

// Soft thresholding: shrink values toward zero
threshold_soft :: proc(data: []f32, thresh: f32) {
    for i in 0 ..< len(data) {
        if abs(data[i]) < thresh {
            data[i] = 0
        } else if data[i] > 0 {
            data[i] -= thresh
        } else {
            data[i] += thresh
        }
    }
}

// Garrote thresholding
threshold_garrote :: proc(data: []f32, thresh: f32) {
    thresh_sq := thresh * thresh
    for i in 0 ..< len(data) {
        x := data[i]
        if abs(x) < thresh {
            data[i] = 0
        } else {
            data[i] = x - thresh_sq / x
        }
    }
}

// Apply threshold to data
threshold :: proc(data: []f32, thresh: f32, mode: Threshold_Type = .Soft) {
    switch mode {
    case .Hard:
        threshold_hard(data, thresh)
    case .Soft:
        threshold_soft(data, thresh)
    case .Garrote:
        threshold_garrote(data, thresh)
    }
}

// Complex thresholding
threshold_complex_hard :: proc(data: []Complex64, thresh: f32) {
    for i in 0 ..< len(data) {
        if abs(data[i]) < thresh {
            data[i] = 0
        }
    }
}

threshold_complex_soft :: proc(data: []Complex64, thresh: f32) {
    for i in 0 ..< len(data) {
        mag := abs(data[i])
        if mag < thresh {
            data[i] = 0
        } else {
            scale := (mag - thresh) / mag
            data[i] *= complex(scale, 0)
        }
    }
}

threshold_complex :: proc(data: []Complex64, thresh: f32, mode: Threshold_Type = .Soft) {
    switch mode {
    case .Hard:
        threshold_complex_hard(data, thresh)
    case .Soft:
        threshold_complex_soft(data, thresh)
    case .Garrote:
        // Use soft for complex garrote as approximation
        threshold_complex_soft(data, thresh)
    }
}

// Estimate noise standard deviation using MAD (Median Absolute Deviation)
estimate_noise_std :: proc(detail_coeffs: []f32) -> f32 {
    if len(detail_coeffs) == 0 do return 0
    
    // Calculate absolute values
    abs_vals := make([]f32, len(detail_coeffs), context.temp_allocator)
    for i in 0 ..< len(detail_coeffs) {
        abs_vals[i] = abs(detail_coeffs[i])
    }
    
    // Simple selection sort to find median (ok for small arrays)
    // For large arrays, use partial sort
    n := len(abs_vals)
    mid := n / 2
    
    for i in 0 ..= mid {
        min_idx := i
        for j in i + 1 ..< n {
            if abs_vals[j] < abs_vals[min_idx] {
                min_idx = j
            }
        }
        abs_vals[i], abs_vals[min_idx] = abs_vals[min_idx], abs_vals[i]
    }
    
    median := abs_vals[mid]
    
    // MAD to std dev: sigma = MAD / 0.6745
    return median / 0.6745
}

// Universal threshold (VisuShrink)
universal_threshold :: proc(n: int, sigma: f32) -> f32 {
    return sigma * math.sqrt(2 * math.ln(f32(n)))
}

// SURE threshold (SureShrink) - simplified version
sure_threshold :: proc(coeffs: []f32, sigma: f32) -> f32 {
    n := len(coeffs)
    if n == 0 do return 0
    
    // Normalize coefficients
    normalized := make([]f32, n, context.temp_allocator)
    for i in 0 ..< n {
        normalized[i] = coeffs[i] / sigma
    }
    
    // Calculate SURE risk for different thresholds
    best_thresh := universal_threshold(n, sigma) / sigma
    
    return best_thresh * sigma
}

// Denoise 1D signal using wavelet thresholding
denoise :: proc(
    signal: []f32,
    wavelet: Wavelet,
    level: int = 0,
    mode: Mode = .Symmetric,
    thresh_type: Threshold_Type = .Soft,
    allocator := context.allocator,
) -> []f32 {
    // Decompose
    result := wavedec(signal, wavelet, level, mode, context.temp_allocator)
    
    if result.levels == 0 {
        out := make([]f32, len(signal), allocator)
        copy(out, signal)
        return out
    }
    
    // Estimate noise from finest detail coefficients
    finest_detail := result.coeffs[len(result.coeffs) - 1]
    sigma := estimate_noise_std(finest_detail)
    
    // Apply universal threshold to all detail levels
    for i in 1 ..< len(result.coeffs) {
        n := len(result.coeffs[i])
        thresh := universal_threshold(n, sigma)
        threshold(result.coeffs[i], thresh, thresh_type)
    }
    
    // Reconstruct
    denoised := waverec(result, wavelet, allocator)
    
    // Trim to original length
    if len(denoised) > len(signal) {
        new_denoised := make([]f32, len(signal), allocator)
        copy(new_denoised, denoised[:len(signal)])
        delete(denoised, allocator)
        return new_denoised
    }
    
    return denoised
}

// Denoise complex signal
denoise_complex :: proc(
    signal: []Complex64,
    wavelet: Wavelet,
    level: int = 0,
    mode: Mode = .Symmetric,
    thresh_type: Threshold_Type = .Soft,
    allocator := context.allocator,
) -> []Complex64 {
    result := wavedec_complex(signal, wavelet, level, mode, context.temp_allocator)
    
    if result.levels == 0 {
        out := make([]Complex64, len(signal), allocator)
        copy(out, signal)
        return out
    }
    
    // Estimate noise from magnitude of finest detail
    finest_detail := result.coeffs[len(result.coeffs) - 1]
    mags := make([]f32, len(finest_detail), context.temp_allocator)
    for i in 0 ..< len(finest_detail) {
        mags[i] = abs(finest_detail[i])
    }
    sigma := estimate_noise_std(mags)
    
    // Apply threshold
    for i in 1 ..< len(result.coeffs) {
        n := len(result.coeffs[i])
        thresh := universal_threshold(n, sigma)
        threshold_complex(result.coeffs[i], thresh, thresh_type)
    }
    
    denoised := waverec_complex(result, wavelet, allocator)
    
    if len(denoised) > len(signal) {
        new_denoised := make([]Complex64, len(signal), allocator)
        copy(new_denoised, denoised[:len(signal)])
        delete(denoised, allocator)
        return new_denoised
    }
    
    return denoised
}

// ============================================================================
// Utility functions
// ============================================================================

// Calculate energy of signal
energy :: proc(signal: []f32) -> f32 {
    sum: f32 = 0
    for v in signal {
        sum += v * v
    }
    return sum
}

energy_complex :: proc(signal: []Complex64) -> f32 {
    sum: f32 = 0
    for v in signal {
        mag := abs(v)
        sum += mag * mag
    }
    return sum
}

// Calculate RMS (Root Mean Square)
rms :: proc(signal: []f32) -> f32 {
    if len(signal) == 0 do return 0
    return math.sqrt(energy(signal) / f32(len(signal)))
}

rms_complex :: proc(signal: []Complex64) -> f32 {
    if len(signal) == 0 do return 0
    return math.sqrt(energy_complex(signal) / f32(len(signal)))
}

// Calculate SNR (Signal-to-Noise Ratio) in dB
snr_db :: proc(original, noisy: []f32) -> f32 {
    if len(original) != len(noisy) do return 0
    
    signal_power: f32 = 0
    noise_power: f32 = 0
    
    for i in 0 ..< len(original) {
        signal_power += original[i] * original[i]
        diff := original[i] - noisy[i]
        noise_power += diff * diff
    }
    
    if noise_power == 0 do return math.INF_F32
    return 10 * math.log10(signal_power / noise_power)
}

// Zero-pad signal to power of 2 length
pad_to_power2 :: proc(signal: []f32, allocator := context.allocator) -> ([]f32, int) {
    n := len(signal)
    new_len := 1
    for new_len < n {
        new_len *= 2
    }
    
    result := make([]f32, new_len, allocator)
    copy(result, signal)
    return result, n
}

pad_to_power2_complex :: proc(signal: []Complex64, allocator := context.allocator) -> ([]Complex64, int) {
    n := len(signal)
    new_len := 1
    for new_len < n {
        new_len *= 2
    }
    
    result := make([]Complex64, new_len, allocator)
    copy(result, signal)
    return result, n
}
