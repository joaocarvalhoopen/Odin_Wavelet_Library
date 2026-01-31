package wavelets

// ============================================================================
// 2D Discrete Wavelet Transform
// ============================================================================

// Allocate 2D array
@(private)
make_2d :: proc(rows, cols: int, allocator := context.allocator) -> [][]f32 {
    result := make([][]f32, rows, allocator)
    for i in 0 ..< rows {
        result[i] = make([]f32, cols, allocator)
    }
    return result
}

@(private)
make_2d_complex :: proc(rows, cols: int, allocator := context.allocator) -> [][]Complex64 {
    result := make([][]Complex64, rows, allocator)
    for i in 0 ..< rows {
        result[i] = make([]Complex64, cols, allocator)
    }
    return result
}

@(private)
free_2d :: proc(arr: [][]f32, allocator := context.allocator) {
    for row in arr {
        delete(row, allocator)
    }
    delete(arr, allocator)
}

@(private)
free_2d_complex :: proc(arr: [][]Complex64, allocator := context.allocator) {
    for row in arr {
        delete(row, allocator)
    }
    delete(arr, allocator)
}

// Get column from 2D array
@(private)
get_column :: proc(arr: [][]f32, col: int, allocator := context.allocator) -> []f32 {
    rows := len(arr)
    result := make([]f32, rows, allocator)
    for i in 0 ..< rows {
        result[i] = arr[i][col]
    }
    return result
}

@(private)
get_column_complex :: proc(arr: [][]Complex64, col: int, allocator := context.allocator) -> []Complex64 {
    rows := len(arr)
    result := make([]Complex64, rows, allocator)
    for i in 0 ..< rows {
        result[i] = arr[i][col]
    }
    return result
}

// Set column in 2D array
@(private)
set_column :: proc(arr: [][]f32, col: int, data: []f32) {
    for i in 0 ..< min(len(arr), len(data)) {
        arr[i][col] = data[i]
    }
}

@(private)
set_column_complex :: proc(arr: [][]Complex64, col: int, data: []Complex64) {
    for i in 0 ..< min(len(arr), len(data)) {
        arr[i][col] = data[i]
    }
}

// Single-level 2D DWT
dwt2 :: proc(image: [][]f32, wavelet: Wavelet, mode: Mode = .Symmetric, allocator := context.allocator) -> Coeffs_2D {
    rows := len(image)
    if rows == 0 do return {}
    cols := len(image[0])
    if cols == 0 do return {}
    
    // Transform rows first
    temp_lo := make_2d(rows, (cols + wavelet.filter_length) / 2, context.temp_allocator)
    temp_hi := make_2d(rows, (cols + wavelet.filter_length) / 2, context.temp_allocator)
    
    for i in 0 ..< rows {
        c := dwt(image[i], wavelet, mode, context.temp_allocator)
        copy(temp_lo[i], c.approx)
        copy(temp_hi[i], c.detail)
        delete(c.approx, context.temp_allocator)
        delete(c.detail, context.temp_allocator)
    }
    
    // Now transform columns
    out_rows := (rows + wavelet.filter_length) / 2
    out_cols := len(temp_lo[0])
    
    approx := make_2d(out_rows, out_cols, allocator)  // LL
    horiz := make_2d(out_rows, out_cols, allocator)   // LH
    vert := make_2d(out_rows, out_cols, allocator)    // HL
    diag := make_2d(out_rows, out_cols, allocator)    // HH
    
    for j in 0 ..< out_cols {
        // Low-pass columns (temp_lo)
        col_lo := get_column(temp_lo, j, context.temp_allocator)
        c_lo := dwt(col_lo, wavelet, mode, context.temp_allocator)
        for i in 0 ..< min(out_rows, len(c_lo.approx)) {
            approx[i][j] = c_lo.approx[i]  // LL
        }
        for i in 0 ..< min(out_rows, len(c_lo.detail)) {
            horiz[i][j] = c_lo.detail[i]   // LH
        }
        delete(col_lo, context.temp_allocator)
        delete(c_lo.approx, context.temp_allocator)
        delete(c_lo.detail, context.temp_allocator)
        
        // High-pass columns (temp_hi)
        col_hi := get_column(temp_hi, j, context.temp_allocator)
        c_hi := dwt(col_hi, wavelet, mode, context.temp_allocator)
        for i in 0 ..< min(out_rows, len(c_hi.approx)) {
            vert[i][j] = c_hi.approx[i]    // HL
        }
        for i in 0 ..< min(out_rows, len(c_hi.detail)) {
            diag[i][j] = c_hi.detail[i]    // HH
        }
        delete(col_hi, context.temp_allocator)
        delete(c_hi.approx, context.temp_allocator)
        delete(c_hi.detail, context.temp_allocator)
    }
    
    free_2d(temp_lo, context.temp_allocator)
    free_2d(temp_hi, context.temp_allocator)
    
    return Coeffs_2D{
        approx = approx,
        horiz = horiz,
        vert = vert,
        diag = diag,
    }
}

// Single-level 2D DWT for complex images
dwt2_complex :: proc(image: [][]Complex64, wavelet: Wavelet, mode: Mode = .Symmetric, allocator := context.allocator) -> Coeffs_2D_Complex {
    rows := len(image)
    if rows == 0 do return {}
    cols := len(image[0])
    if cols == 0 do return {}
    
    temp_lo := make_2d_complex(rows, (cols + wavelet.filter_length) / 2, context.temp_allocator)
    temp_hi := make_2d_complex(rows, (cols + wavelet.filter_length) / 2, context.temp_allocator)
    
    for i in 0 ..< rows {
        c := dwt_complex(image[i], wavelet, mode, context.temp_allocator)
        copy(temp_lo[i], c.approx)
        copy(temp_hi[i], c.detail)
        delete(c.approx, context.temp_allocator)
        delete(c.detail, context.temp_allocator)
    }
    
    out_rows := (rows + wavelet.filter_length) / 2
    out_cols := len(temp_lo[0])
    
    approx := make_2d_complex(out_rows, out_cols, allocator)
    horiz := make_2d_complex(out_rows, out_cols, allocator)
    vert := make_2d_complex(out_rows, out_cols, allocator)
    diag := make_2d_complex(out_rows, out_cols, allocator)
    
    for j in 0 ..< out_cols {
        col_lo := get_column_complex(temp_lo, j, context.temp_allocator)
        c_lo := dwt_complex(col_lo, wavelet, mode, context.temp_allocator)
        for i in 0 ..< min(out_rows, len(c_lo.approx)) {
            approx[i][j] = c_lo.approx[i]
        }
        for i in 0 ..< min(out_rows, len(c_lo.detail)) {
            horiz[i][j] = c_lo.detail[i]
        }
        delete(col_lo, context.temp_allocator)
        delete(c_lo.approx, context.temp_allocator)
        delete(c_lo.detail, context.temp_allocator)
        
        col_hi := get_column_complex(temp_hi, j, context.temp_allocator)
        c_hi := dwt_complex(col_hi, wavelet, mode, context.temp_allocator)
        for i in 0 ..< min(out_rows, len(c_hi.approx)) {
            vert[i][j] = c_hi.approx[i]
        }
        for i in 0 ..< min(out_rows, len(c_hi.detail)) {
            diag[i][j] = c_hi.detail[i]
        }
        delete(col_hi, context.temp_allocator)
        delete(c_hi.approx, context.temp_allocator)
        delete(c_hi.detail, context.temp_allocator)
    }
    
    free_2d_complex(temp_lo, context.temp_allocator)
    free_2d_complex(temp_hi, context.temp_allocator)
    
    return Coeffs_2D_Complex{
        approx = approx,
        horiz = horiz,
        vert = vert,
        diag = diag,
    }
}

// Single-level 2D Inverse DWT
idwt2 :: proc(coeffs: Coeffs_2D, wavelet: Wavelet, shape: [2]int = {0, 0}, allocator := context.allocator) -> [][]f32 {
    in_rows := len(coeffs.approx)
    if in_rows == 0 do return nil
    in_cols := len(coeffs.approx[0])
    if in_cols == 0 do return nil
    
    out_rows := shape[0] if shape[0] > 0 else 2 * in_rows
    out_cols := shape[1] if shape[1] > 0 else 2 * in_cols
    
    // Inverse transform columns first
    temp_lo := make_2d(out_rows, in_cols, context.temp_allocator)
    temp_hi := make_2d(out_rows, in_cols, context.temp_allocator)
    
    for j in 0 ..< in_cols {
        col_ll := get_column(coeffs.approx, j, context.temp_allocator)
        col_lh := get_column(coeffs.horiz, j, context.temp_allocator)
        c_lo := Coeffs_1D{approx = col_ll, detail = col_lh}
        rec_lo := idwt(c_lo, wavelet, out_rows, context.temp_allocator)
        set_column(temp_lo, j, rec_lo)
        delete(col_ll, context.temp_allocator)
        delete(col_lh, context.temp_allocator)
        delete(rec_lo, context.temp_allocator)
        
        col_hl := get_column(coeffs.vert, j, context.temp_allocator)
        col_hh := get_column(coeffs.diag, j, context.temp_allocator)
        c_hi := Coeffs_1D{approx = col_hl, detail = col_hh}
        rec_hi := idwt(c_hi, wavelet, out_rows, context.temp_allocator)
        set_column(temp_hi, j, rec_hi)
        delete(col_hl, context.temp_allocator)
        delete(col_hh, context.temp_allocator)
        delete(rec_hi, context.temp_allocator)
    }
    
    // Now inverse transform rows
    result := make_2d(out_rows, out_cols, allocator)
    
    for i in 0 ..< out_rows {
        c := Coeffs_1D{approx = temp_lo[i], detail = temp_hi[i]}
        rec := idwt(c, wavelet, out_cols, context.temp_allocator)
        copy(result[i], rec)
        delete(rec, context.temp_allocator)
    }
    
    free_2d(temp_lo, context.temp_allocator)
    free_2d(temp_hi, context.temp_allocator)
    
    return result
}

// Single-level 2D Inverse DWT for complex
idwt2_complex :: proc(coeffs: Coeffs_2D_Complex, wavelet: Wavelet, shape: [2]int = {0, 0}, allocator := context.allocator) -> [][]Complex64 {
    in_rows := len(coeffs.approx)
    if in_rows == 0 do return nil
    in_cols := len(coeffs.approx[0])
    if in_cols == 0 do return nil
    
    out_rows := shape[0] if shape[0] > 0 else 2 * in_rows
    out_cols := shape[1] if shape[1] > 0 else 2 * in_cols
    
    temp_lo := make_2d_complex(out_rows, in_cols, context.temp_allocator)
    temp_hi := make_2d_complex(out_rows, in_cols, context.temp_allocator)
    
    for j in 0 ..< in_cols {
        col_ll := get_column_complex(coeffs.approx, j, context.temp_allocator)
        col_lh := get_column_complex(coeffs.horiz, j, context.temp_allocator)
        c_lo := Coeffs_1D_Complex{approx = col_ll, detail = col_lh}
        rec_lo := idwt_complex(c_lo, wavelet, out_rows, context.temp_allocator)
        set_column_complex(temp_lo, j, rec_lo)
        delete(col_ll, context.temp_allocator)
        delete(col_lh, context.temp_allocator)
        delete(rec_lo, context.temp_allocator)
        
        col_hl := get_column_complex(coeffs.vert, j, context.temp_allocator)
        col_hh := get_column_complex(coeffs.diag, j, context.temp_allocator)
        c_hi := Coeffs_1D_Complex{approx = col_hl, detail = col_hh}
        rec_hi := idwt_complex(c_hi, wavelet, out_rows, context.temp_allocator)
        set_column_complex(temp_hi, j, rec_hi)
        delete(col_hl, context.temp_allocator)
        delete(col_hh, context.temp_allocator)
        delete(rec_hi, context.temp_allocator)
    }
    
    result := make_2d_complex(out_rows, out_cols, allocator)
    
    for i in 0 ..< out_rows {
        c := Coeffs_1D_Complex{approx = temp_lo[i], detail = temp_hi[i]}
        rec := idwt_complex(c, wavelet, out_cols, context.temp_allocator)
        copy(result[i], rec)
        delete(rec, context.temp_allocator)
    }
    
    free_2d_complex(temp_lo, context.temp_allocator)
    free_2d_complex(temp_hi, context.temp_allocator)
    
    return result
}

// Free 2D coefficients
destroy_coeffs_2d :: proc(coeffs: ^Coeffs_2D, allocator := context.allocator) {
    if coeffs.approx != nil do free_2d(coeffs.approx, allocator)
    if coeffs.horiz != nil do free_2d(coeffs.horiz, allocator)
    if coeffs.vert != nil do free_2d(coeffs.vert, allocator)
    if coeffs.diag != nil do free_2d(coeffs.diag, allocator)
}

destroy_coeffs_2d_complex :: proc(coeffs: ^Coeffs_2D_Complex, allocator := context.allocator) {
    if coeffs.approx != nil do free_2d_complex(coeffs.approx, allocator)
    if coeffs.horiz != nil do free_2d_complex(coeffs.horiz, allocator)
    if coeffs.vert != nil do free_2d_complex(coeffs.vert, allocator)
    if coeffs.diag != nil do free_2d_complex(coeffs.diag, allocator)
}
