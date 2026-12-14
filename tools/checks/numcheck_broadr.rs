//! Prints erfc(x) and hnabb(n,a,b), n=0..4, in hex for each (x,a,b) triple
//! on standard input, in the layout of tools/numcheck_broadr.f90.
//!
//! It also checks that the two-point `erfc_e2` (used by BROADR) gives the
//! same bits as `erfc` for each x, paired with the next triple's x and with
//! its own a and b, with exp(-x*x) given and not given. A difference is
//! reported on standard error and the program stops with exit status 1.
use rustjoy::{
    broadr::hnabb,
    fmath::exp,
    mathm::{erfc, erfc_e, erfc_e2},
};
use std::io::{Read, Write};

fn main() {
    let mut b = Vec::new();
    std::io::stdin().read_to_end(&mut b).unwrap();
    let out = std::io::stdout();
    let mut o = std::io::BufWriter::new(out.lock());
    let rows: Vec<[f64; 3]> = b
        .chunks_exact(24)
        .map(|r| {
            let g = |i: usize| f64::from_le_bytes(r[i..i + 8].try_into().unwrap());
            [g(0), g(8), g(16)]
        })
        .collect();
    let mut bad = 0u64;
    for (i, &[x, a, bb]) in rows.iter().enumerate() {
        write!(o, "{:016X}", erfc(x).to_bits()).unwrap();
        for n in 0..5 {
            write!(o, " {:016X}", hnabb(n, a, bb).to_bits()).unwrap();
        }
        writeln!(o).unwrap();
        let xn = rows.get(i + 1).map_or(x, |r| r[0]);
        for y in [xn, a, bb, -a] {
            let want = [erfc_e(x, None), erfc_e(y, None)];
            let wante = [erfc_e(x, Some(exp(-(x * x)))), erfc_e(y, Some(exp(-(y * y))))];
            let got = erfc_e2([x, y], [None, None]);
            let gote = erfc_e2([x, y], [Some(exp(-(x * x))), Some(exp(-(y * y)))]);
            for k in 0..2 {
                if got[k].to_bits() != want[k].to_bits() || gote[k].to_bits() != wante[k].to_bits() {
                    bad += 1;
                    if bad <= 10 {
                        eprintln!("erfc_e2 differs at x={:e} y={:e}", x, y);
                    }
                }
            }
        }
    }
    o.flush().unwrap();
    if bad > 0 {
        eprintln!("erfc_e2: {} differences", bad);
        std::process::exit(1);
    }
}
