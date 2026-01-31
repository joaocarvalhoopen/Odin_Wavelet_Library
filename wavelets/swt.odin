package wavelets

import "core:math"

// ============================================================================
// Stationary Wavelet Transform (SWT) - Undecimated DWT
// Also known as "à trous" algorithm
// ============================================================================

// 1D SWT coefficients at each level
SWT_Level :: struct {
    approx: []f32,
    detail: []f32,
}

SWT_Level_Complex :: struct {
    approx: []Complex64,
    detail: []Complex64,
}

// Multi-level SWT result
SWT_Result :: struct {
    levels: []SWT_Level,
    num_levels: int,
}

SWT_Result_Complex :: struct {
    levels: []SWT_Level_Complex,
    num_levels: int,
}

// Upsample filter by inserting zeros (for à trous algorithm)
@(private)
upsample_filter :: proc(filter: []f32, level: int, allocator := context.allocator) -> []f32 {
    if level == 0 {
        result := make([]f32, len(filter), allocator)
        copy(result, filter)
        return result
    }
    
    step := 1 << uint(level)  // 2^level
    new_len := (len(filter) - 1) * step + 1
    result := make([]f32, new_len, allocator)
    
    for i in 0 ..< len(filter) {
        result[i * step] = filter[i]
    }
    
    return result
}

// Circular convolution (no decimation)
@(private)
circular_conv :: proc(signal: []f32, filter: []f32, allocator := context.allocator) -> []f32 {
    n := len(signal)
    flen := len(filter)
    result := make([]f32, n, allocator)
    
    for i in 0 ..< n {
        sum: f32 = 0
        for j in 0 ..< flen {
            idx := (i - j + n) % n
            sum += signal[idx] * filter[j]
        }
        result[i] = sum
    }
    
    return result
}

@(private)
circular_conv_complex :: proc(signal: []Complex64, filter: []f32, allocator := context.allocator) -> []Complex64 {
    n := len(signal)
    flen := len(filter)
    result := make([]Complex64, n, allocator)
    
    for i in 0 ..< n {
        sum: Complex64 = 0
        for j in 0 ..< flen {
            idx := (i - j + n) % n
            sum += signal[idx] * complex(filter[j], 0)
        }
        result[i] = sum
    }
    
    return result
}

// Single-level SWT
swt_level :: proc(signal: []f32, wavelet: Wavelet, level: int, allocator := context.allocator) -> SWT_Level {
    // Upsample filters for this level
    lo_up := upsample_filter(wavelet.dec_lo, level, context.temp_allocator)
    hi_up := upsample_filter(wavelet.dec_hi, level, context.temp_allocator)
    
    approx := circular_conv(signal, lo_up, allocator)
    detail := circular_conv(signal, hi_up, allocator)
    
    delete(lo_up, context.temp_allocator)
    delete(hi_up, context.temp_allocator)
    
    return SWT_Level{approx = approx, detail = detail}
}

swt_level_complex :: proc(signal: []Complex64, wavelet: Wavelet, level: int, allocator := context.allocator) -> SWT_Level_Complex {
    lo_up := upsample_filter(wavelet.dec_lo, level, context.temp_allocator)
    hi_up := upsample_filter(wavelet.dec_hi, level, context.temp_allocator)
    
    approx := circular_conv_complex(signal, lo_up, allocator)
    detail := circular_conv_complex(signal, hi_up, allocator)
    
    delete(lo_up, context.temp_allocator)
    delete(hi_up, context.temp_allocator)
    
    return SWT_Level_Complex{approx = approx, detail = detail}
}

// Multi-level SWT
swt :: proc(signal: []f32, wavelet: Wavelet, level: int = 0, allocator := context.allocator) -> SWT_Result {
    n := len(signal)
    
    // Calculate maximum level
    max_level := int(math.floor(math.log2(f64(n))))
    actual_level := level if level > 0 else max_level
    actual_level = min(actual_level, max_level)
    
    if actual_level == 0 {
        return {}
    }
    
    levels := make([]SWT_Level, actual_level, allocator)
    
    current := make([]f32, n, context.temp_allocator)
    copy(current, signal)
    
    for lvl in 0 ..< actual_level {
        levels[lvl] = swt_level(current, wavelet, lvl, allocator)
        
        if lvl < actual_level - 1 {
            current = make([]f32, n, context.temp_allocator)
            copy(current, levels[lvl].approx)
        }
    }
    
    return SWT_Result{levels = levels, num_levels = actual_level}
}

swt_complex :: proc(signal: []Complex64, wavelet: Wavelet, level: int = 0, allocator := context.allocator) -> SWT_Result_Complex {
    n := len(signal)
    
    max_level := int(math.floor(math.log2(f64(n))))
    actual_level := level if level > 0 else max_level
    actual_level = min(actual_level, max_level)
    
    if actual_level == 0 {
        return {}
    }
    
    levels := make([]SWT_Level_Complex, actual_level, allocator)
    
    current := make([]Complex64, n, context.temp_allocator)
    copy(current, signal)
    
    for lvl in 0 ..< actual_level {
        levels[lvl] = swt_level_complex(current, wavelet, lvl, allocator)
        
        if lvl < actual_level - 1 {
            current = make([]Complex64, n, context.temp_allocator)
            copy(current, levels[lvl].approx)
        }
    }
    
    return SWT_Result_Complex{levels = levels, num_levels = actual_level}
}

// Inverse SWT (averaging reconstruction)
iswt :: proc(result: SWT_Result, wavelet: Wavelet, allocator := context.allocator) -> []f32 {
    if result.num_levels == 0 || result.levels == nil {
        return nil
    }
    
    n := len(result.levels[0].approx)
    
    // Start with finest level approximation
    current := make([]f32, n, context.temp_allocator)
    copy(current, result.levels[result.num_levels - 1].approx)
    
    // Reconstruct from coarsest to finest
    for lvl := result.num_levels - 1; lvl >= 0; lvl -= 1 {
        lo_up := upsample_filter(wavelet.rec_lo, lvl, context.temp_allocator)
        hi_up := upsample_filter(wavelet.rec_hi, lvl, context.temp_allocator)
        
        // Convolve with reconstruction filters
        rec_lo := circular_conv(result.levels[lvl].approx, lo_up, context.temp_allocator)
        rec_hi := circular_conv(result.levels[lvl].detail, hi_up, context.temp_allocator)
        
        // Sum the reconstructions
        new_current := make([]f32, n, context.temp_allocator)
        for i in 0 ..< n {
            new_current[i] = (rec_lo[i] + rec_hi[i]) / 2
        }
        
        delete(lo_up, context.temp_allocator)
        delete(hi_up, context.temp_allocator)
        delete(rec_lo, context.temp_allocator)
        delete(rec_hi, context.temp_allocator)
        
        current = new_current
    }
    
    out := make([]f32, n, allocator)
    copy(out, current)
    return out
}

iswt_complex :: proc(result: SWT_Result_Complex, wavelet: Wavelet, allocator := context.allocator) -> []Complex64 {
    if result.num_levels == 0 || result.levels == nil {
        return nil
    }
    
    n := len(result.levels[0].approx)
    
    current := make([]Complex64, n, context.temp_allocator)
    copy(current, result.levels[result.num_levels - 1].approx)
    
    for lvl := result.num_levels - 1; lvl >= 0; lvl -= 1 {
        lo_up := upsample_filter(wavelet.rec_lo, lvl, context.temp_allocator)
        hi_up := upsample_filter(wavelet.rec_hi, lvl, context.temp_allocator)
        
        rec_lo := circular_conv_complex(result.levels[lvl].approx, lo_up, context.temp_allocator)
        rec_hi := circular_conv_complex(result.levels[lvl].detail, hi_up, context.temp_allocator)
        
        new_current := make([]Complex64, n, context.temp_allocator)
        for i in 0 ..< n {
            new_current[i] = (rec_lo[i] + rec_hi[i]) / 2
        }
        
        delete(lo_up, context.temp_allocator)
        delete(hi_up, context.temp_allocator)
        delete(rec_lo, context.temp_allocator)
        delete(rec_hi, context.temp_allocator)
        
        current = new_current
    }
    
    out := make([]Complex64, n, allocator)
    copy(out, current)
    return out
}

// Free SWT results
destroy_swt_result :: proc(result: ^SWT_Result, allocator := context.allocator) {
    if result.levels != nil {
        for &lvl in result.levels {
            if lvl.approx != nil do delete(lvl.approx, allocator)
            if lvl.detail != nil do delete(lvl.detail, allocator)
        }
        delete(result.levels, allocator)
    }
}

destroy_swt_result_complex :: proc(result: ^SWT_Result_Complex, allocator := context.allocator) {
    if result.levels != nil {
        for &lvl in result.levels {
            if lvl.approx != nil do delete(lvl.approx, allocator)
            if lvl.detail != nil do delete(lvl.detail, allocator)
        }
        delete(result.levels, allocator)
    }
}
