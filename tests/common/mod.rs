//! Helpers shared by the integration tests.
#![allow(dead_code)]

// ---------------------------------------------------------------------------
// SHA-256 (FIPS 180-4), so that the test needs no dependencies.

pub fn sha256_hex(data: &[u8]) -> String {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
    ];
    let mut h: [u32; 8] =
        [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19];
    let mut msg = data.to_vec();
    msg.push(0x80);
    while msg.len() % 64 != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&((data.len() as u64) * 8).to_be_bytes());
    for chunk in msg.chunks(64) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([chunk[4 * i], chunk[4 * i + 1], chunk[4 * i + 2], chunk[4 * i + 3]]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16].wrapping_add(s0).wrapping_add(w[i - 7]).wrapping_add(s1);
        }
        let mut v = h;
        for i in 0..64 {
            let s1 = v[4].rotate_right(6) ^ v[4].rotate_right(11) ^ v[4].rotate_right(25);
            let ch = (v[4] & v[5]) ^ (!v[4] & v[6]);
            let t1 = v[7].wrapping_add(s1).wrapping_add(ch).wrapping_add(K[i]).wrapping_add(w[i]);
            let s0 = v[0].rotate_right(2) ^ v[0].rotate_right(13) ^ v[0].rotate_right(22);
            let maj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            let t2 = s0.wrapping_add(maj);
            v = [t1.wrapping_add(t2), v[0], v[1], v[2], v[3].wrapping_add(t1), v[4], v[5], v[6]];
        }
        for i in 0..8 {
            h[i] = h[i].wrapping_add(v[i]);
        }
    }
    h.iter().map(|x| format!("{:08x}", x)).collect()
}

// ---------------------------------------------------------------------------
// Masks: the same rules as mask_text and mask_tape in tools/compare.py.

/// Mask CPU times at line ends (`[ 0-9.-]{8}s` that reads as `f8.1`), and
/// `date: 99/99/99`, `time: 99:99:99`, `99/99/99 99:99:99` and the ACE
/// date of the ACER listing, `date  99/99/99` (9: a digit).
pub fn mask_text(b: &[u8]) -> Vec<u8> {
    let mut lines: Vec<Vec<u8>> = b.split(|&c| c == b'\n').map(|l| l.to_vec()).collect();
    for line in &mut lines {
        let n = line.len();
        if n >= 9 && line[n - 1] == b's' {
            let f = &line[n - 9..n - 1];
            if f.iter().all(|c| b" 0123456789.-".contains(c)) && is_time_field(f) {
                line.splice(n - 9.., b"#time#s".iter().copied());
            }
        }
    }
    let mut out = lines.join(&b'\n');
    replace_pattern(&mut out, b"date: 99/99/99", b"date: ##/##/##");
    replace_pattern(&mut out, b"date  99/99/99", b"date  ##/##/##");
    replace_pattern(&mut out, b"time: 99:99:99", b"time: ##:##:##");
    replace_pattern(&mut out, b"99/99/99 99:99:99", b"##/##/## ##:##:##");
    out
}

/// `^ *-?\d+\.\d$`
fn is_time_field(f: &[u8]) -> bool {
    let s = f.iter().position(|&c| c != b' ').unwrap_or(f.len());
    let mut t = &f[s..];
    if t.first() == Some(&b'-') {
        t = &t[1..];
    }
    let n = t.len();
    n >= 3
        && t[n - 2] == b'.'
        && t[n - 1].is_ascii_digit()
        && t[..n - 2].iter().all(u8::is_ascii_digit)
}

/// Replace each match of `pat` (`9` is any digit, other bytes match
/// themselves) from left to right, without overlaps, with `with`.
fn replace_pattern(b: &mut Vec<u8>, pat: &[u8], with: &[u8]) {
    let n = pat.len();
    let mut i = 0;
    while i + n <= b.len() {
        let hit = pat.iter().zip(&b[i..i + n]).all(|(&p, &c)| if p == b'9' { c.is_ascii_digit() } else { p == c });
        if hit {
            b.splice(i..i + n, with.iter().copied());
            i += with.len();
        } else {
            i += 1;
        }
    }
}

/// Mask the date in the header line of a text ACE file: the line
/// `(a10,f12.6,1x,1p,e11.4,1x,a10)` (`a13` for the MCNPX format) ends
/// with the date `mm/dd/yy`.
pub fn mask_ace_dates(b: &mut [u8]) {
    let mut start = 0;
    while start < b.len() {
        let end = b[start..].iter().position(|&c| c == b'\n').map_or(b.len(), |i| start + i);
        let n = end - start;
        if n == 45 || n == 48 {
            let l = &b[start..end];
            let digit = |i: usize| l[n - 8 + i].is_ascii_digit();
            let date = (0..8).all(|i| if i == 2 || i == 5 { l[n - 8 + i] == b'/' } else { digit(i) });
            if date && l[n - 15] == b'E' && l[n - 10..n - 8] == *b"  " {
                b[end - 8..end].copy_from_slice(b"##/##/##");
            }
        }
        start = end + 1;
    }
}

fn int_at(b: &[u8], i: usize) -> i32 {
    i32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]])
}

/// A gfortran unformatted sequential file: 4-byte record lengths before and
/// after each record.
pub fn is_unformatted(b: &[u8]) -> bool {
    if b.len() < 8 {
        return false;
    }
    let n = int_at(b, 0);
    n > 0 && (n as usize) + 8 <= b.len() && b[4 + n as usize..8 + n as usize] == b[..4]
}

/// Mask bytes 68..135 of the tape-label record and of each 136-byte
/// Hollerith card in binary MF1/MT451 records.
pub fn mask_tape(b: &[u8]) -> Vec<u8> {
    let mut b = b.to_vec();
    if !is_unformatted(&b) {
        mask_ace_dates(&mut b);
        return b;
    }
    let mut off = 0;
    let mut first = true;
    let mut in_hol = false;
    while off + 4 <= b.len() {
        let n = int_at(&b, off);
        let d0 = off + 4;
        if n < 0 {
            break;
        }
        let n = n as usize;
        if n < 20 || d0 + 20 > b.len() {
            // not an ENDF record (a binary ACE file has records of one
            // real); nothing to mask
            first = false;
            in_hol = false;
            off += 8 + n;
            continue;
        }
        let (mf, mt, nb, nw) = (int_at(&b, d0 + 4), int_at(&b, d0 + 8), int_at(&b, d0 + 12), int_at(&b, d0 + 16));
        let data = d0 + 20;
        let zero = |b: &mut Vec<u8>, from: usize| {
            let to = (from + 136).min(b.len());
            for x in &mut b[(from + 68).min(to)..to] {
                *x = 0;
            }
        };
        if first {
            if mf == 0 && mt == 0 && n == 20 + 136 {
                zero(&mut b, data);
                // nw: ERRORR writes the tape id with nw from an unset
                // local when it has no input tape (covout, nin=ngout=0);
                // every other tape id has nw=17
                if nw != 17 {
                    for x in &mut b[d0 + 16..d0 + 20] {
                        *x = 0;
                    }
                }
            }
            first = false;
        } else if mf == 1 && mt == 451 {
            let mut blocks = None;
            if !in_hol && nw > 6 && (nw - 6) % 17 == 0 && n == 20 + 8 * nw as usize {
                blocks = Some((data + 48, (nw - 6) / 17));
                in_hol = nb > 0;
            } else if in_hol && nw % 17 == 0 {
                blocks = Some((data, nw / 17));
                in_hol = nb > 0;
            }
            if let Some((at, ncard)) = blocks {
                for k in 0..ncard as usize {
                    zero(&mut b, at + 136 * k);
                }
            }
        } else {
            in_hol = false;
        }
        off += 8 + n;
    }
    b
}

/// The stored results of an example directory to check against:
/// `reference.txt`, or with `--features pure-libm` its
/// `reference-pure-libm.txt` when it has one (see tests/examples.rs).
pub fn reference_file(example: &std::path::Path) -> std::path::PathBuf {
    let pure = example.join("reference-pure-libm.txt");
    if cfg!(feature = "pure-libm") && pure.exists() {
        pure
    } else {
        example.join("reference.txt")
    }
}
