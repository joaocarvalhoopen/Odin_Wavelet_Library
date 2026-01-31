package wavelets

// Complex64 type: real and imaginary parts are f32
Complex64 :: complex64

// Wavelet families supported
Wavelet_Family :: enum {
    Haar,
    Daubechies,
    Symlet,
    Coiflet,
    Biorthogonal,
    Reverse_Biorthogonal,
    Meyer,
}

// Signal extension modes for boundary handling
Mode :: enum {
    Zero,           // Zero padding
    Constant,       // Edge value padding
    Symmetric,      // Symmetric reflection (half-sample)
    Reflect,        // Reflect (whole-sample)
    Periodic,       // Periodic extension
    Smooth,         // Smooth padding
    Antisymmetric,  // Antisymmetric reflection
}

// Wavelet filter bank
Wavelet :: struct {
    name:            string,
    family:          Wavelet_Family,
    order:           int,
    dec_lo:          []f32,  // Decomposition low-pass filter
    dec_hi:          []f32,  // Decomposition high-pass filter
    rec_lo:          []f32,  // Reconstruction low-pass filter
    rec_hi:          []f32,  // Reconstruction high-pass filter
    vanishing_moments_psi: int,
    vanishing_moments_phi: int,
    orthogonal:      bool,
    biorthogonal:    bool,
    symmetry:        Symmetry,
    filter_length:   int,
}

Symmetry :: enum {
    Unknown,
    Asymmetric,
    Near_Symmetric,
    Symmetric,
    Antisymmetric,
}

// 1D decomposition coefficients
Coeffs_1D :: struct {
    approx: []f32,      // Approximation coefficients (cA)
    detail: []f32,      // Detail coefficients (cD)
}

Coeffs_1D_Complex :: struct {
    approx: []Complex64,
    detail: []Complex64,
}

// Multi-level 1D decomposition result
Wavedec_Result :: struct {
    coeffs: [][]f32,    // [cA_n, cD_n, cD_n-1, ..., cD_1]
    levels: int,
}

Wavedec_Result_Complex :: struct {
    coeffs: [][]Complex64,
    levels: int,
}

// 2D decomposition coefficients
Coeffs_2D :: struct {
    approx: [][]f32,    // LL
    horiz:  [][]f32,    // LH (horizontal detail)
    vert:   [][]f32,    // HL (vertical detail)
    diag:   [][]f32,    // HH (diagonal detail)
}

Coeffs_2D_Complex :: struct {
    approx: [][]Complex64,
    horiz:  [][]Complex64,
    vert:   [][]Complex64,
    diag:   [][]Complex64,
}

// Helper functions
@(private)
reverse_filter :: proc(filter: []f32, allocator := context.allocator) -> []f32 {
    n := len(filter)
    result := make([]f32, n, allocator)
    for i in 0 ..< n {
        result[i] = filter[n - 1 - i]
    }
    return result
}

@(private)
qmf :: proc(filter: []f32, allocator := context.allocator) -> []f32 {
    n := len(filter)
    result := make([]f32, n, allocator)
    for i in 0 ..< n {
        result[i] = filter[n - 1 - i] * (1 if (i % 2 == 0) else -1)
    }
    return result
}

@(private)
orthogonal_filter_bank :: proc(scaling: []f32, allocator := context.allocator) -> (dec_lo, dec_hi, rec_lo, rec_hi: []f32) {
    dec_lo = make([]f32, len(scaling), allocator)
    copy(dec_lo, scaling)
    dec_hi = qmf(scaling, allocator)
    rec_lo = reverse_filter(dec_lo, allocator)
    rec_hi = reverse_filter(dec_hi, allocator)
    return
}
