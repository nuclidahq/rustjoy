//! Names for numbers: nuclides, kerma reactions, group structures and
//! weight functions.

/// The element symbols, by Z (index 0 is the neutron).
const SYMBOLS: [&str; 119] = [
    "n", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",
    "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce",
    "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir",
    "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm",
    "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc",
    "Lv", "Ts", "Og",
];

/// The name of a nuclide from its ZA and isomeric state: `Sn119`, `U235`,
/// `Am242m`, `Am242m2`; an element (A = 0) is its symbol (`C`, `Fe`).
pub fn nuclide_name(za: f64, liso: i32) -> String {
    let za = za.round() as i64;
    let (z, a) = (za / 1000, za % 1000);
    let sym = SYMBOLS.get(z as usize).copied().map_or_else(|| format!("Z{}", z), |s| s.to_string());
    let mut name = if a > 0 { format!("{}{}", sym, a) } else { sym };
    if liso == 1 {
        name.push('m');
    } else if liso > 1 {
        name.push_str(&format!("m{}", liso));
    }
    name
}

/// The neutron group structures of GROUPR (`ign` 2 to 36), by name.
pub const NEUTRON_GROUPS: [(&str, i32); 35] = [
    ("csewg-240", 2),
    ("lanl-30", 3),
    ("anl-27", 4),
    ("rrd-50", 5),
    ("gam-i-68", 6),
    ("gam-ii-100", 7),
    ("laser-thermos-35", 8),
    ("epri-cpm-69", 9),
    ("lanl-187", 10),
    ("lanl-70", 11),
    ("sand-ii-620", 12),
    ("lanl-80", 13),
    ("eurlib-100", 14),
    ("sand-iia-640", 15),
    ("vitamin-e-174", 16),
    ("vitamin-j-175", 17),
    ("xmas-172", 18),
    ("ecco-33", 19),
    ("ecco-1968", 20),
    ("tripoli-315", 21),
    ("xmas-lwpc-172", 22),
    ("vitamin-j-lwpc-175", 23),
    ("shem-cea-281", 24),
    ("shem-epm-295", 25),
    ("shem-cea-epm-361", 26),
    ("shem-epm-315", 27),
    ("rahab-aecl-89", 28),
    ("ccfe-660", 29),
    ("ukaea-1025", 30),
    ("ukaea-1067", 31),
    ("ukaea-1102", 32),
    ("ukaea-142", 33),
    ("lanl-618", 34),
    ("apollo-99", 35),
    ("ecco-1962", 36),
];

/// The photon group structures of GROUPR and GAMINR (`igg` 2 to 10), by
/// name.
pub const PHOTON_GROUPS: [(&str, i32); 9] = [
    ("csewg-94", 2),
    ("lanl-12", 3),
    ("steiner-21", 4),
    ("straker-22", 5),
    ("lanl-48", 6),
    ("lanl-24", 7),
    ("vitamin-c-36", 8),
    ("vitamin-e-38", 9),
    ("vitamin-j-42", 10),
];

/// The number of a named structure in `table`, or an error that lists the
/// names.
pub fn lookup(table: &[(&str, i32)], name: &str, what: &str) -> Result<i32, String> {
    let key = name.trim().to_ascii_lowercase().replace(['_', ' '], "-");
    table.iter().find(|(n, _)| *n == key).map(|&(_, i)| i).ok_or_else(|| {
        let names: Vec<&str> = table.iter().map(|(n, _)| *n).collect();
        format!("unknown {} {:?}; the names are: {}", what, name, names.join(", "))
    })
}

/// The name of structure number `i` in `table`.
pub fn name_of(table: &'static [(&'static str, i32)], i: i32) -> Option<&'static str> {
    table.iter().find(|(_, n)| *n == i).map(|(s, _)| *s)
}

/// The kerma (heating) values that HEATR can give, by name, with their MT
/// number on the PENDF tape.
pub const KERMA: [(&str, i32); 17] = [
    ("elastic", 302),
    ("nonelastic", 303),
    ("inelastic", 304),
    ("fission", 318),
    ("disappearance", 401),
    ("capture", 402),
    ("proton", 403),
    ("deuteron", 404),
    ("triton", 405),
    ("helium3", 406),
    ("alpha", 407),
    ("photon", 442),
    ("kinematic", 443),
    ("damage", 444),
    ("elastic-damage", 445),
    ("inelastic-damage", 446),
    ("disappearance-damage", 447),
];
