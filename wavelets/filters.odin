package wavelets

import "core:fmt"
import "core:strings"
import "core:strconv"

// Haar wavelet coefficients
@(private)
HAAR_SCALING := [?]f32{0.7071067811865476, 0.7071067811865476}

// Daubechies wavelet coefficients (db1 to db20)
@(private)
DB2_SCALING := [?]f32{
    0.4829629131445341, 0.8365163037378079,
    0.2241438680420134, -0.1294095225512604,
}

@(private)
DB3_SCALING := [?]f32{
    0.3326705529500826, 0.8068915093110925,
    0.4598775021184915, -0.1350110200102546,
    -0.0854412738820267, 0.0352262918857095,
}

@(private)
DB4_SCALING := [?]f32{
    0.2303778133088965, 0.7148465705529156,
    0.6308807679298589, -0.0279837694168599,
    -0.1870348117190930, 0.0308413818355607,
    0.0328830116668852, -0.0105974017850690,
}

@(private)
DB5_SCALING := [?]f32{
    0.1601023979741929, 0.6038292697971896,
    0.7243085284377729, 0.1384281459013207,
    -0.2422948870663820, -0.0322448695846381,
    0.0775714938400459, -0.0062414902127983,
    -0.0125807519990820, 0.0033357252854738,
}

@(private)
DB6_SCALING := [?]f32{
    0.1115407433501095, 0.4946238903984533,
    0.7511339080210959, 0.3152503517091982,
    -0.2262646939654400, -0.1297668675672625,
    0.0975016055873225, 0.0275228655303053,
    -0.0315820393174862, 0.0005538422011614,
    0.0047772575109455, -0.0010773010853085,
}

@(private)
DB7_SCALING := [?]f32{
    0.0778520540850081, 0.3965393194819136,
    0.7291320908462368, 0.4697822874052154,
    -0.1439060039285293, -0.2240361849938538,
    0.0713092192668312, 0.0806126091510820,
    -0.0380299369350125, -0.0165745416306664,
    0.0125509985560993, 0.0004295779729214,
    -0.0018016407040474, 0.0003537137999745,
}

@(private)
DB8_SCALING := [?]f32{
    0.0544158422431049, 0.3128715909143031,
    0.6756307362972904, 0.5853546836541907,
    -0.0158291052563816, -0.2840155429615702,
    0.0004724845739124, 0.1287474266204837,
    -0.0173693010018083, -0.0440882539307952,
    0.0139810279173995, 0.0087460940474061,
    -0.0048703529934518, -0.0003917403733770,
    0.0006754494064506, -0.0001174767841248,
}

@(private)
DB10_SCALING := [?]f32{
    0.0266700579005473, 0.1881768000776347,
    0.5272011889317202, 0.6884590394536250,
    0.2811723436606485, -0.2498464243272283,
    -0.1959462743773399, 0.1273693403357890,
    0.0930573646035802, -0.0713941471663697,
    -0.0294575368218480, 0.0332126740593703,
    0.0036065535669880, -0.0107331754833036,
    0.0013953517470692, 0.0019924052951930,
    -0.0006858566949566, -0.0001164668551285,
    0.0000935886703202, -0.0000132642028945,
}

// Symlet wavelet coefficients
@(private)
SYM2_SCALING := [?]f32{
    -0.1294095225512604, 0.2241438680420134,
    0.8365163037378079, 0.4829629131445341,
}

@(private)
SYM3_SCALING := [?]f32{
    0.0352262918857095, -0.0854412738820267,
    -0.1350110200102546, 0.4598775021184915,
    0.8068915093110925, 0.3326705529500826,
}

@(private)
SYM4_SCALING := [?]f32{
    -0.0757657147893407, -0.0296355276459541,
    0.4976186676324578, 0.8037387518052163,
    0.2978577956055422, -0.0992195435769354,
    -0.0126039672622612, 0.0322231006040713,
}

@(private)
SYM5_SCALING := [?]f32{
    0.0272190299168137, 0.0295194909260734,
    -0.0391342493023834, 0.1993975339769955,
    0.7234076904038076, 0.6339789634569490,
    0.0166021057644243, -0.1753280899081075,
    -0.0211018340249298, 0.0195388827353869,
}

@(private)
SYM6_SCALING := [?]f32{
    0.0154041093273377, 0.0034907120843304,
    -0.1179901111484105, -0.0483117425859981,
    0.4910559419276396, 0.7876411410287941,
    0.3379294217282401, -0.0726375227866000,
    -0.0210602925126954, 0.0447249017707482,
    0.0017677118643983, -0.0078007083247650,
}

@(private)
SYM8_SCALING := [?]f32{
    -0.0033824159513594, -0.0005421323316355,
    0.0316950878103452, 0.0076074873252848,
    -0.1432942383510542, -0.0612733590679088,
    0.4813596512592012, 0.7771857516997478,
    0.3644418948359564, -0.0519458381078751,
    -0.0272190299168137, 0.0491371796734768,
    0.0038087520140601, -0.0149522583367926,
    -0.0003029205145516, 0.0018899503329007,
}

// Coiflet wavelet coefficients
@(private)
COIF1_SCALING := [?]f32{
    -0.0156557285289848, -0.0727326213410511,
    0.3848648565381134, 0.8525720416423900,
    0.3378976709511590, -0.0727322757411889,
}

@(private)
COIF2_SCALING := [?]f32{
    -0.0007205494453679, -0.0018232088707116,
    0.0056114348194211, 0.0236801719464464,
    -0.0594344186467388, -0.0764885990786692,
    0.4170051844236707, 0.8127236354493977,
    0.3861100668229939, -0.0673725547222826,
    -0.0414649367819558, 0.0163873364635998,
}

@(private)
COIF3_SCALING := [?]f32{
    -0.0000345997728362, -0.0000709833031381,
    0.0004662169601129, 0.0011175187708906,
    -0.0025745176887502, -0.0090079761366615,
    0.0158805448636158, 0.0345550275730615,
    -0.0823019271068856, -0.0717998216193117,
    0.4284834763776168, 0.7937772226256169,
    0.4051769024096150, -0.0611233900026726,
    -0.0657719112818552, 0.0234526961418362,
    0.0077825964273254, -0.0037935128644910,
}

@(private)
COIF4_SCALING := [?]f32{
    -0.0000017849850031, -0.0000032596802369,
    0.0000312298758654, 0.0000623390344610,
    -0.0002599745524878, -0.0005890207562444,
    0.0012665619292991, 0.0037514361572790,
    -0.0056582866866115, -0.0152117315279485,
    0.0250822618448678, 0.0393344271233433,
    -0.0962204420340021, -0.0666274742634348,
    0.4343860564915321, 0.7822389309206135,
    0.4153084070304910, -0.0560773133167630,
    -0.0812666996808907, 0.0266823001560570,
    0.0160689439647787, -0.0073461663276432,
    -0.0016294920126020, 0.0008923136685824,
}

// Create a wavelet by name (e.g., "haar", "db4", "sym6", "coif2")
get_wavelet :: proc(name: string, allocator := context.allocator) -> (Wavelet, bool) {
    lower_name := strings.to_lower(name, context.temp_allocator)
    
    if lower_name == "haar" || lower_name == "db1" {
        return create_haar_wavelet(allocator), true
    }
    
    // Daubechies wavelets
    if strings.has_prefix(lower_name, "db") {
        order_str := lower_name[2:]
        order, ok := strconv.parse_int(order_str)
        if !ok || order < 1 || order > 10 {
            return {}, false
        }
        return create_daubechies_wavelet(int(order), allocator), true
    }
    
    // Symlet wavelets
    if strings.has_prefix(lower_name, "sym") {
        order_str := lower_name[3:]
        order, ok := strconv.parse_int(order_str)
        if !ok || order < 2 || order > 8 {
            return {}, false
        }
        return create_symlet_wavelet(int(order), allocator), true
    }
    
    // Coiflet wavelets
    if strings.has_prefix(lower_name, "coif") {
        order_str := lower_name[4:]
        order, ok := strconv.parse_int(order_str)
        if !ok || order < 1 || order > 4 {
            return {}, false
        }
        return create_coiflet_wavelet(int(order), allocator), true
    }
    
    return {}, false
}

create_haar_wavelet :: proc(allocator := context.allocator) -> Wavelet {
    scaling := make([]f32, len(HAAR_SCALING), allocator)
    copy(scaling, HAAR_SCALING[:])
    
    dec_lo, dec_hi, rec_lo, rec_hi := orthogonal_filter_bank(scaling, allocator)
    delete(scaling, allocator)
    
    return Wavelet{
        name = "haar",
        family = .Haar,
        order = 1,
        dec_lo = dec_lo,
        dec_hi = dec_hi,
        rec_lo = rec_lo,
        rec_hi = rec_hi,
        vanishing_moments_psi = 1,
        vanishing_moments_phi = 0,
        orthogonal = true,
        biorthogonal = true,
        symmetry = .Symmetric,
        filter_length = 2,
    }
}

create_daubechies_wavelet :: proc(order: int, allocator := context.allocator) -> Wavelet {
    scaling: []f32
    
    switch order {
    case 1:
        scaling = make([]f32, len(HAAR_SCALING), allocator)
        copy(scaling, HAAR_SCALING[:])
    case 2:
        scaling = make([]f32, len(DB2_SCALING), allocator)
        copy(scaling, DB2_SCALING[:])
    case 3:
        scaling = make([]f32, len(DB3_SCALING), allocator)
        copy(scaling, DB3_SCALING[:])
    case 4:
        scaling = make([]f32, len(DB4_SCALING), allocator)
        copy(scaling, DB4_SCALING[:])
    case 5:
        scaling = make([]f32, len(DB5_SCALING), allocator)
        copy(scaling, DB5_SCALING[:])
    case 6:
        scaling = make([]f32, len(DB6_SCALING), allocator)
        copy(scaling, DB6_SCALING[:])
    case 7:
        scaling = make([]f32, len(DB7_SCALING), allocator)
        copy(scaling, DB7_SCALING[:])
    case 8:
        scaling = make([]f32, len(DB8_SCALING), allocator)
        copy(scaling, DB8_SCALING[:])
    case 10:
        scaling = make([]f32, len(DB10_SCALING), allocator)
        copy(scaling, DB10_SCALING[:])
    case:
        // Default to db4 for unsupported orders
        scaling = make([]f32, len(DB4_SCALING), allocator)
        copy(scaling, DB4_SCALING[:])
    }
    
    dec_lo, dec_hi, rec_lo, rec_hi := orthogonal_filter_bank(scaling, allocator)
    filter_len := len(scaling)
    delete(scaling, allocator)
    
    return Wavelet{
        name = fmt.tprintf("db%d", order),
        family = .Daubechies,
        order = order,
        dec_lo = dec_lo,
        dec_hi = dec_hi,
        rec_lo = rec_lo,
        rec_hi = rec_hi,
        vanishing_moments_psi = order,
        vanishing_moments_phi = 0,
        orthogonal = true,
        biorthogonal = true,
        symmetry = .Asymmetric,
        filter_length = filter_len,
    }
}

create_symlet_wavelet :: proc(order: int, allocator := context.allocator) -> Wavelet {
    scaling: []f32
    
    switch order {
    case 2:
        scaling = make([]f32, len(SYM2_SCALING), allocator)
        copy(scaling, SYM2_SCALING[:])
    case 3:
        scaling = make([]f32, len(SYM3_SCALING), allocator)
        copy(scaling, SYM3_SCALING[:])
    case 4:
        scaling = make([]f32, len(SYM4_SCALING), allocator)
        copy(scaling, SYM4_SCALING[:])
    case 5:
        scaling = make([]f32, len(SYM5_SCALING), allocator)
        copy(scaling, SYM5_SCALING[:])
    case 6:
        scaling = make([]f32, len(SYM6_SCALING), allocator)
        copy(scaling, SYM6_SCALING[:])
    case 8:
        scaling = make([]f32, len(SYM8_SCALING), allocator)
        copy(scaling, SYM8_SCALING[:])
    case:
        scaling = make([]f32, len(SYM4_SCALING), allocator)
        copy(scaling, SYM4_SCALING[:])
    }
    
    dec_lo, dec_hi, rec_lo, rec_hi := orthogonal_filter_bank(scaling, allocator)
    filter_len := len(scaling)
    delete(scaling, allocator)
    
    return Wavelet{
        name = fmt.tprintf("sym%d", order),
        family = .Symlet,
        order = order,
        dec_lo = dec_lo,
        dec_hi = dec_hi,
        rec_lo = rec_lo,
        rec_hi = rec_hi,
        vanishing_moments_psi = order,
        vanishing_moments_phi = 0,
        orthogonal = true,
        biorthogonal = true,
        symmetry = .Near_Symmetric,
        filter_length = filter_len,
    }
}

create_coiflet_wavelet :: proc(order: int, allocator := context.allocator) -> Wavelet {
    scaling: []f32
    
    switch order {
    case 1:
        scaling = make([]f32, len(COIF1_SCALING), allocator)
        copy(scaling, COIF1_SCALING[:])
    case 2:
        scaling = make([]f32, len(COIF2_SCALING), allocator)
        copy(scaling, COIF2_SCALING[:])
    case 3:
        scaling = make([]f32, len(COIF3_SCALING), allocator)
        copy(scaling, COIF3_SCALING[:])
    case 4:
        scaling = make([]f32, len(COIF4_SCALING), allocator)
        copy(scaling, COIF4_SCALING[:])
    case:
        scaling = make([]f32, len(COIF2_SCALING), allocator)
        copy(scaling, COIF2_SCALING[:])
    }
    
    dec_lo, dec_hi, rec_lo, rec_hi := orthogonal_filter_bank(scaling, allocator)
    filter_len := len(scaling)
    delete(scaling, allocator)
    
    return Wavelet{
        name = fmt.tprintf("coif%d", order),
        family = .Coiflet,
        order = order,
        dec_lo = dec_lo,
        dec_hi = dec_hi,
        rec_lo = rec_lo,
        rec_hi = rec_hi,
        vanishing_moments_psi = 2 * order,
        vanishing_moments_phi = 2 * order - 1,
        orthogonal = true,
        biorthogonal = true,
        symmetry = .Near_Symmetric,
        filter_length = filter_len,
    }
}

// Free wavelet resources
destroy_wavelet :: proc(w: ^Wavelet, allocator := context.allocator) {
    if w.dec_lo != nil do delete(w.dec_lo, allocator)
    if w.dec_hi != nil do delete(w.dec_hi, allocator)
    if w.rec_lo != nil do delete(w.rec_lo, allocator)
    if w.rec_hi != nil do delete(w.rec_hi, allocator)
}

// List all available wavelets (constant array)
AVAILABLE_WAVELETS := [?]string{
    "haar", "db1", "db2", "db3", "db4", "db5", "db6", "db7", "db8", "db10",
    "sym2", "sym3", "sym4", "sym5", "sym6", "sym8",
    "coif1", "coif2", "coif3", "coif4",
}

list_wavelets :: proc() -> []string {
    return AVAILABLE_WAVELETS[:]
}
