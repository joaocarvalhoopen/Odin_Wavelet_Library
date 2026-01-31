package wavelets

import "core:math"

// Extend signal with periodic boundary
@(private)
periodic_extend :: proc(signal: []f32, filter_len: int, allocator := context.allocator) -> []f32 {
    n := len(signal)
    pad := filter_len - 1
    extended := make([]f32, n + pad, allocator)
    
    // Copy original signal
    for i in 0 ..< n {
        extended[i] = signal[i]
    }
    
    // Periodic extension at the end
    for i in 0 ..< pad {
        extended[n + i] = signal[i % n]
    }
    
    return extended
}

@(private)
periodic_extend_complex :: proc(signal: []Complex64, filter_len: int, allocator := context.allocator) -> []Complex64 {
    n := len(signal)
    pad := filter_len - 1
    extended := make([]Complex64, n + pad, allocator)
    
    for i in 0 ..< n {
        extended[i] = signal[i]
    }
    
    for i in 0 ..< pad {
        extended[n + i] = signal[i % n]
    }
    
    return extended
}

// Symmetric extension (half-point symmetry)
@(private)
symmetric_extend :: proc(signal: []f32, filter_len: int, allocator := context.allocator) -> []f32 {
    n := len(signal)
    pad := filter_len - 1
    extended := make([]f32, n + 2 * pad, allocator)
    
    // Left padding (mirror)
    for i in 0 ..< pad {
        idx := min(pad - 1 - i, n - 1)
        extended[i] = signal[idx]
    }
    
    // Copy original
    for i in 0 ..< n {
        extended[pad + i] = signal[i]
    }
    
    // Right padding (mirror)
    for i in 0 ..< pad {
        idx := max(0, n - 1 - i)
        extended[pad + n + i] = signal[idx]
    }
    
    return extended
}

@(private)
symmetric_extend_complex :: proc(signal: []Complex64, filter_len: int, allocator := context.allocator) -> []Complex64 {
    n := len(signal)
    pad := filter_len - 1
    extended := make([]Complex64, n + 2 * pad, allocator)
    
    for i in 0 ..< pad {
        idx := min(pad - 1 - i, n - 1)
        extended[i] = signal[idx]
    }
    
    for i in 0 ..< n {
        extended[pad + i] = signal[i]
    }
    
    for i in 0 ..< pad {
        idx := max(0, n - 1 - i)
        extended[pad + n + i] = signal[idx]
    }
    
    return extended
}

// Convolve signal with filter and downsample by 2
@(private)
conv_downsample :: proc(signal: []f32, filter: []f32, allocator := context.allocator) -> []f32 {
    n := len(signal)
    flen := len(filter)
    out_len := n / 2
    result := make([]f32, out_len, allocator)
    
    for i in 0 ..< out_len {
        sum: f32 = 0
        offset := 2 * i
        for j in 0 ..< flen {
            idx := offset + j
            if idx < n {
                sum += signal[idx] * filter[flen - 1 - j]
            }
        }
        result[i] = sum
    }
    
    return result
}

@(private)
conv_downsample_complex :: proc(signal: []Complex64, filter: []f32, allocator := context.allocator) -> []Complex64 {
    n := len(signal)
    flen := len(filter)
    out_len := n / 2
    result := make([]Complex64, out_len, allocator)
    
    for i in 0 ..< out_len {
        sum: Complex64 = 0
        offset := 2 * i
        for j in 0 ..< flen {
            idx := offset + j
            if idx < n {
                sum += signal[idx] * complex(filter[flen - 1 - j], 0)
            }
        }
        result[i] = sum
    }
    
    return result
}

// Upsample by 2 and convolve
@(private)
upsample_conv :: proc(signal: []f32, filter: []f32, allocator := context.allocator) -> []f32 {
    n := len(signal)
    flen := len(filter)
    
    // Upsample
    upsampled_len := 2 * n
    upsampled := make([]f32, upsampled_len + flen - 1, context.temp_allocator)
    for i in 0 ..< n {
        upsampled[2 * i] = signal[i]
    }
    
    // Convolve
    out_len := upsampled_len + flen - 1
    result := make([]f32, out_len, allocator)
    
    for i in 0 ..< out_len {
        sum: f32 = 0
        for j in 0 ..< flen {
            idx := i - j
            if idx >= 0 && idx < upsampled_len {
                sum += upsampled[idx] * filter[j]
            }
        }
        result[i] = sum
    }
    
    return result
}

@(private)
upsample_conv_complex :: proc(signal: []Complex64, filter: []f32, allocator := context.allocator) -> []Complex64 {
    n := len(signal)
    flen := len(filter)
    
    upsampled_len := 2 * n
    upsampled := make([]Complex64, upsampled_len + flen - 1, context.temp_allocator)
    for i in 0 ..< n {
        upsampled[2 * i] = signal[i]
    }
    
    out_len := upsampled_len + flen - 1
    result := make([]Complex64, out_len, allocator)
    
    for i in 0 ..< out_len {
        sum: Complex64 = 0
        for j in 0 ..< flen {
            idx := i - j
            if idx >= 0 && idx < upsampled_len {
                sum += upsampled[idx] * complex(filter[j], 0)
            }
        }
        result[i] = sum
    }
    
    return result
}

// ============================================================================
// 1D Discrete Wavelet Transform (DWT)
// ============================================================================

// Single-level 1D DWT for f32
dwt :: proc(signal: []f32, wavelet: Wavelet, mode: Mode = .Periodic, allocator := context.allocator) -> Coeffs_1D {
    n := len(signal)
    flen := wavelet.filter_length
    
    // Extend signal
    extended: []f32
    #partial switch mode {
    case .Symmetric:
        extended = symmetric_extend(signal, flen, context.temp_allocator)
    case:
        extended = periodic_extend(signal, flen, context.temp_allocator)
    }
    
    // Adjust length to be even
    ext_len := len(extended)
    if ext_len % 2 != 0 {
        new_ext := make([]f32, ext_len + 1, context.temp_allocator)
        copy(new_ext, extended)
        new_ext[ext_len] = extended[ext_len - 1]
        extended = new_ext
    }
    
    approx := conv_downsample(extended, wavelet.dec_lo, allocator)
    detail := conv_downsample(extended, wavelet.dec_hi, allocator)
    
    return Coeffs_1D{approx = approx, detail = detail}
}

// Single-level 1D DWT for complex64
dwt_complex :: proc(signal: []Complex64, wavelet: Wavelet, mode: Mode = .Periodic, allocator := context.allocator) -> Coeffs_1D_Complex {
    n := len(signal)
    flen := wavelet.filter_length
    
    extended: []Complex64
    #partial switch mode {
    case .Symmetric:
        extended = symmetric_extend_complex(signal, flen, context.temp_allocator)
    case:
        extended = periodic_extend_complex(signal, flen, context.temp_allocator)
    }
    
    ext_len := len(extended)
    if ext_len % 2 != 0 {
        new_ext := make([]Complex64, ext_len + 1, context.temp_allocator)
        copy(new_ext, extended)
        new_ext[ext_len] = extended[ext_len - 1]
        extended = new_ext
    }
    
    approx := conv_downsample_complex(extended, wavelet.dec_lo, allocator)
    detail := conv_downsample_complex(extended, wavelet.dec_hi, allocator)
    
    return Coeffs_1D_Complex{approx = approx, detail = detail}
}

// Single-level 1D Inverse DWT for f32
idwt :: proc(coeffs: Coeffs_1D, wavelet: Wavelet, length: int = 0, allocator := context.allocator) -> []f32 {
    ca := coeffs.approx
    cd := coeffs.detail
    n := len(ca)
    flen := wavelet.filter_length
    
    // Upsample and filter
    rec_a := upsample_conv(ca, wavelet.rec_lo, context.temp_allocator)
    rec_d := upsample_conv(cd, wavelet.rec_hi, context.temp_allocator)
    
    // Add reconstructions
    rec_len := min(len(rec_a), len(rec_d))
    combined := make([]f32, rec_len, context.temp_allocator)
    for i in 0 ..< rec_len {
        combined[i] = rec_a[i] + rec_d[i]
    }
    
    // Determine output length
    out_len := length if length > 0 else 2 * n
    
    // Extract central portion (remove filter delay)
    delay := flen - 1
    start := delay
    
    result := make([]f32, out_len, allocator)
    for i in 0 ..< out_len {
        idx := start + i
        if idx < rec_len {
            result[i] = combined[idx]
        }
    }
    
    return result
}

// Single-level 1D Inverse DWT for complex64
idwt_complex :: proc(coeffs: Coeffs_1D_Complex, wavelet: Wavelet, length: int = 0, allocator := context.allocator) -> []Complex64 {
    ca := coeffs.approx
    cd := coeffs.detail
    n := len(ca)
    flen := wavelet.filter_length
    
    rec_a := upsample_conv_complex(ca, wavelet.rec_lo, context.temp_allocator)
    rec_d := upsample_conv_complex(cd, wavelet.rec_hi, context.temp_allocator)
    
    rec_len := min(len(rec_a), len(rec_d))
    combined := make([]Complex64, rec_len, context.temp_allocator)
    for i in 0 ..< rec_len {
        combined[i] = rec_a[i] + rec_d[i]
    }
    
    out_len := length if length > 0 else 2 * n
    delay := flen - 1
    start := delay
    
    result := make([]Complex64, out_len, allocator)
    for i in 0 ..< out_len {
        idx := start + i
        if idx < rec_len {
            result[i] = combined[idx]
        }
    }
    
    return result
}

// ============================================================================
// Multi-level 1D DWT
// ============================================================================

// Calculate maximum decomposition level
dwt_max_level :: proc(data_len: int, filter_len: int) -> int {
    if data_len < filter_len {
        return 0
    }
    return int(math.floor(math.log2(f64(data_len) / f64(filter_len - 1))))
}

// Multi-level 1D DWT decomposition
wavedec :: proc(signal: []f32, wavelet: Wavelet, level: int = 0, mode: Mode = .Symmetric, allocator := context.allocator) -> Wavedec_Result {
    max_level := dwt_max_level(len(signal), wavelet.filter_length)
    actual_level := level if level > 0 else max_level
    actual_level = min(actual_level, max_level)
    
    if actual_level == 0 {
        coeffs := make([][]f32, 1, allocator)
        coeffs[0] = make([]f32, len(signal), allocator)
        copy(coeffs[0], signal)
        return Wavedec_Result{coeffs = coeffs, levels = 0}
    }
    
    // Store all detail coefficients + final approximation
    all_coeffs := make([dynamic][]f32, allocator)
    
    current := make([]f32, len(signal), context.temp_allocator)
    copy(current, signal)
    
    for lvl in 0 ..< actual_level {
        c := dwt(current, wavelet, mode, allocator)
        
        // Store detail coefficients
        append(&all_coeffs, c.detail)
        
        if lvl < actual_level - 1 {
            current = c.approx
        } else {
            // Last level: also store approximation
            append(&all_coeffs, c.approx)
        }
    }
    
    // Reverse to get [cA_n, cD_n, cD_n-1, ..., cD_1]
    result_coeffs := make([][]f32, len(all_coeffs), allocator)
    for i in 0 ..< len(all_coeffs) {
        result_coeffs[i] = all_coeffs[len(all_coeffs) - 1 - i]
    }
    delete(all_coeffs)
    
    return Wavedec_Result{coeffs = result_coeffs, levels = actual_level}
}

// Multi-level 1D DWT decomposition for complex signals
wavedec_complex :: proc(signal: []Complex64, wavelet: Wavelet, level: int = 0, mode: Mode = .Symmetric, allocator := context.allocator) -> Wavedec_Result_Complex {
    max_level := dwt_max_level(len(signal), wavelet.filter_length)
    actual_level := level if level > 0 else max_level
    actual_level = min(actual_level, max_level)
    
    if actual_level == 0 {
        coeffs := make([][]Complex64, 1, allocator)
        coeffs[0] = make([]Complex64, len(signal), allocator)
        copy(coeffs[0], signal)
        return Wavedec_Result_Complex{coeffs = coeffs, levels = 0}
    }
    
    all_coeffs := make([dynamic][]Complex64, allocator)
    
    current := make([]Complex64, len(signal), context.temp_allocator)
    copy(current, signal)
    
    for lvl in 0 ..< actual_level {
        c := dwt_complex(current, wavelet, mode, allocator)
        append(&all_coeffs, c.detail)
        
        if lvl < actual_level - 1 {
            current = c.approx
        } else {
            append(&all_coeffs, c.approx)
        }
    }
    
    result_coeffs := make([][]Complex64, len(all_coeffs), allocator)
    for i in 0 ..< len(all_coeffs) {
        result_coeffs[i] = all_coeffs[len(all_coeffs) - 1 - i]
    }
    delete(all_coeffs)
    
    return Wavedec_Result_Complex{coeffs = result_coeffs, levels = actual_level}
}

// Multi-level 1D Inverse DWT reconstruction
waverec :: proc(result: Wavedec_Result, wavelet: Wavelet, allocator := context.allocator) -> []f32 {
    if result.levels == 0 || len(result.coeffs) == 0 {
        if len(result.coeffs) > 0 {
            out := make([]f32, len(result.coeffs[0]), allocator)
            copy(out, result.coeffs[0])
            return out
        }
        return nil
    }
    
    // Start with approximation coefficients
    current := make([]f32, len(result.coeffs[0]), context.temp_allocator)
    copy(current, result.coeffs[0])
    
    // Reconstruct from coarsest to finest
    for i in 1 ..< len(result.coeffs) {
        detail := result.coeffs[i]
        coeffs := Coeffs_1D{approx = current, detail = detail}
        
        next_len := 2 * len(current)
        if i < len(result.coeffs) - 1 {
            next_len = len(result.coeffs[i + 1]) * 2
        }
        
        new_current := idwt(coeffs, wavelet, next_len, context.temp_allocator)
        current = new_current
    }
    
    result_arr := make([]f32, len(current), allocator)
    copy(result_arr, current)
    return result_arr
}

// Multi-level 1D Inverse DWT reconstruction for complex
waverec_complex :: proc(result: Wavedec_Result_Complex, wavelet: Wavelet, allocator := context.allocator) -> []Complex64 {
    if result.levels == 0 || len(result.coeffs) == 0 {
        if len(result.coeffs) > 0 {
            out := make([]Complex64, len(result.coeffs[0]), allocator)
            copy(out, result.coeffs[0])
            return out
        }
        return nil
    }
    
    current := make([]Complex64, len(result.coeffs[0]), context.temp_allocator)
    copy(current, result.coeffs[0])
    
    for i in 1 ..< len(result.coeffs) {
        detail := result.coeffs[i]
        coeffs := Coeffs_1D_Complex{approx = current, detail = detail}
        
        next_len := 2 * len(current)
        if i < len(result.coeffs) - 1 {
            next_len = len(result.coeffs[i + 1]) * 2
        }
        
        new_current := idwt_complex(coeffs, wavelet, next_len, context.temp_allocator)
        current = new_current
    }
    
    result_arr := make([]Complex64, len(current), allocator)
    copy(result_arr, current)
    return result_arr
}

// Free wavedec result resources
destroy_wavedec_result :: proc(result: ^Wavedec_Result, allocator := context.allocator) {
    for &c in result.coeffs {
        delete(c, allocator)
    }
    delete(result.coeffs, allocator)
}

destroy_wavedec_result_complex :: proc(result: ^Wavedec_Result_Complex, allocator := context.allocator) {
    for &c in result.coeffs {
        delete(c, allocator)
    }
    delete(result.coeffs, allocator)
}
