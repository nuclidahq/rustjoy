//! `acecm`: routines that the parts of ACER share (`mtname`, `newsuff`,
//! `typen` and the write helpers), and the `xss` array.

use super::Acer;
use crate::endf::Ctx;
use crate::farr::RV;
use crate::ffmt;
use crate::fmath::nint;

/// Size of `xss` in the Fortran (`nxss`).
pub const NXSS: usize = 50_000_000;

/// A new `xss` array (all zero, as after `xss=0`).
pub fn new_xss() -> RV {
    RV::new(NXSS)
}

const HNDF: [&str; 500] = [
    "total     ", "elastic   ", "nonelastic", "inelastic ", "(n,x)     ",
    "(n,1/2*1) ", "(n,1/2*2) ", "(n,1/2*3) ", "(n,1/2*4) ", "(n,x)     ",
    "(n,2nd)   ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,2n)    ", "(n,3n)    ", "fission   ", "(n,f)     ", "(n,n*f)   ",
    "(n,2nf)   ", "(n,n*)a   ", "(n,n*)3a  ", "(n,2n)a   ", "(n,3n)a   ",
    "(n,2n)iso ", "(n,abs)   ", "(n,n*)p   ", "(n,n*)2a  ", "(n,2n)2a  ",
    "(n,x)     ", "(n,n*)d   ", "(n,n*)t   ", "(n,n*)he3 ", "(n,n*)d2a ",
    "(n,n*)t2a ", "(n,4n)    ", "(n,3nf)   ", "(n,x)     ", "(n,x)     ",
    "(n,2np)   ", "(n,3np)   ", "(n,x)     ", "(n,n2p)   ", "(n,npa)   ",
    "(n,2/2*1) ", "(n,2/2*2) ", "(n,2/2*3) ", "(n,2/2*4) ", "(n,n*0)   ", // 50
    "(n,n*1)   ", "(n,n*2)   ", "(n,n*3)   ", "(n,n*4)   ", "(n,n*5)   ",
    "(n,n*6)   ", "(n,n*7)   ", "(n,n*8)   ", "(n,n*9)   ", "(n,n*10)  ",
    "(n,n*11)  ", "(n,n*12)  ", "(n,n*13)  ", "(n,n*14)  ", "(n,n*15)  ",
    "(n,n*16)  ", "(n,n*17)  ", "(n,n*18)  ", "(n,n*19)  ", "(n,n*20)  ",
    "(n,n*21)  ", "(n,n*22)  ", "(n,n*23)  ", "(n,n*24)  ", "(n,n*25)  ",
    "(n,n*26)  ", "(n,n*27)  ", "(n,n*28)  ", "(n,n*29)  ", "(n,n*30)  ",
    "(n,n*31)  ", "(n,n*32)  ", "(n,n*33)  ", "(n,n*34)  ", "(n,n*35)  ",
    "(n,n*36)  ", "(n,n*37)  ", "(n,n*38)  ", "(n,n*39)  ", "(n,n*40)  ",
    "(n,n*c)   ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,n*)gma ", "(n,x)     ", // 100
    "(n,parab) ", "(n,gma)   ", "(n,p)     ", "(n,d)     ", "(n,t)     ",
    "(n,he3)   ", "(n,a)     ", "(n,2a)    ", "(n,3a)    ", "(n,x)     ",
    "(n,2p)    ", "(n,pa)    ", "(n,t2a)   ", "(n,d2a)   ", "(n,pd)    ",
    "(n,pt)    ", "(n,da)    ", "(n,x)     ", "(n,x)     ", "(n,dest)  ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", // 150
    "(n,x)     ", "(n,5n)    ", "(n,6n)    ", "(n,2nt)   ", "(n,ta)    ",
    "(n,4np)   ", "(n,3nd)   ", "(n,nda)   ", "(n,2npa)  ", "(n,7n)    ",
    "(n,8n)    ", "(n,5np)   ", "(n,6np)   ", "(n,7np)   ", "(n,4na)   ",
    "(n,5na)   ", "(n,6na)   ", "(n,7na)   ", "(n,4nd)   ", "(n,5nd)   ",
    "(n,6nd)   ", "(n,3nt)   ", "(n,4nt)   ", "(n,5nt)   ", "(n,6nt)   ",
    "(n,2nhe3) ", "(n,3nhe3) ", "(n,4nhe3) ", "(n,3n2p)  ", "(n,3n2a)  ",
    "(n,3npa)  ", "(n,dt)    ", "(n,npd)   ", "(n,npt)   ", "(n,ndt)   ",
    "(n,nphe3) ", "(n,ndhe3) ", "(n,nthe3) ", "(n,nta)   ", "(n,2n2p)  ",
    "(n,phe3)  ", "(n,dhe3)  ", "(n,he3a)  ", "(n,4n2p)  ", "(n,4n2a)  ",
    "(n,4npa)  ", "(n,3p)    ", "(n,n3p)   ", "(n,3n2pa) ", "(n,5n2p)  ", // 200
    "(n,p*0)   ",
    "(n,p*1)   ", "(n,p*2)   ", "(n,p*3)   ", "(n,p*4)   ", "(n,p*5)   ",
    "(n,p*6)   ", "(n,p*7)   ", "(n,p*8)   ", "(n,p*9)   ", "(n,p*10)  ",
    "(n,p*11)  ", "(n,p*12)  ", "(n,p*13)  ", "(n,p*14)  ", "(n,p*15)  ",
    "(n,p*16)  ", "(n,p*17)  ", "(n,p*18)  ", "(n,p*19)  ", "(n,p*20)  ",
    "(n,p*21)  ", "(n,p*22)  ", "(n,p*23)  ", "(n,p*24)  ", "(n,p*25)  ",
    "(n,p*26)  ", "(n,p*27)  ", "(n,p*28)  ", "(n,p*29)  ", "(n,p*30)  ",
    "(n,p*31)  ", "(n,p*32)  ", "(n,p*33)  ", "(n,p*34)  ", "(n,p*35)  ",
    "(n,p*36)  ", "(n,p*37)  ", "(n,p*38)  ", "(n,p*39)  ", "(n,p*40)  ",
    "(n,p*41)  ", "(n,p*42)  ", "(n,p*43)  ", "(n,p*44)  ", "(n,p*45)  ",
    "(n,p*46)  ", "(n,p*47)  ", "(n,p*48)  ", "(n,p*c)   ", // 250
    "(n,d*0)   ",
    "(n,d*1)   ", "(n,d*2)   ", "(n,d*3)   ", "(n,d*4)   ", "(n,d*5)   ",
    "(n,d*6)   ", "(n,d*7)   ", "(n,d*8)   ", "(n,d*9)   ", "(n,d*10)  ",
    "(n,d*11)  ", "(n,d*12)  ", "(n,d*13)  ", "(n,d*14)  ", "(n,d*15)  ",
    "(n,d*16)  ", "(n,d*17)  ", "(n,d*18)  ", "(n,d*19)  ", "(n,d*20)  ",
    "(n,d*21)  ", "(n,d*22)  ", "(n,d*23)  ", "(n,d*24)  ", "(n,d*25)  ",
    "(n,d*26)  ", "(n,d*27)  ", "(n,d*28)  ", "(n,d*29)  ", "(n,d*30)  ",
    "(n,d*31)  ", "(n,d*32)  ", "(n,d*33)  ", "(n,d*34)  ", "(n,d*35)  ",
    "(n,d*36)  ", "(n,d*37)  ", "(n,d*38)  ", "(n,d*39)  ", "(n,d*40)  ",
    "(n,d*41)  ", "(n,d*42)  ", "(n,d*43)  ", "(n,d*44)  ", "(n,d*45)  ",
    "(n,d*46)  ", "(n,d*47)  ", "(n,d*48)  ", "(n,d*c)   ", // 300
    "(n,t*0)   ",
    "(n,t*1)   ", "(n,t*2)   ", "(n,t*3)   ", "(n,t*4)   ", "(n,t*5)   ",
    "(n,t*6)   ", "(n,t*7)   ", "(n,t*8)   ", "(n,t*9)   ", "(n,t*10)  ",
    "(n,t*11)  ", "(n,t*12)  ", "(n,t*13)  ", "(n,t*14)  ", "(n,t*15)  ",
    "(n,t*16)  ", "(n,t*17)  ", "(n,t*18)  ", "(n,t*19)  ", "(n,t*20)  ",
    "(n,t*21)  ", "(n,t*22)  ", "(n,t*23)  ", "(n,t*24)  ", "(n,t*25)  ",
    "(n,t*26)  ", "(n,t*27)  ", "(n,t*28)  ", "(n,t*29)  ", "(n,t*30)  ",
    "(n,t*31)  ", "(n,t*32)  ", "(n,t*33)  ", "(n,t*34)  ", "(n,t*35)  ",
    "(n,t*36)  ", "(n,t*37)  ", "(n,t*38)  ", "(n,t*39)  ", "(n,t*40)  ",
    "(n,t*41)  ", "(n,t*42)  ", "(n,t*43)  ", "(n,t*44)  ", "(n,t*45)  ",
    "(n,t*46)  ", "(n,t*47)  ", "(n,t*48)  ", "(n,t*c)   ", // 350
    "(n,he3*0) ",
    "(n,he3*1) ", "(n,he3*2) ", "(n,he3*3) ", "(n,he3*4) ", "(n,he3*5) ",
    "(n,he3*6) ", "(n,he3*7) ", "(n,he3*8) ", "(n,he3*9) ", "(n,he3*10)",
    "(n,he3*11)", "(n,he3*12)", "(n,he3*13)", "(n,he3*14)", "(n,he3*15)",
    "(n,he3*16)", "(n,he3*17)", "(n,he3*18)", "(n,he3*19)", "(n,he3*20)",
    "(n,he3*21)", "(n,he3*22)", "(n,he3*23)", "(n,he3*24)", "(n,he3*25)",
    "(n,he3*26)", "(n,he3*27)", "(n,he3*28)", "(n,he3*29)", "(n,he3*30)",
    "(n,he3*31)", "(n,he3*32)", "(n,he3*33)", "(n,he3*34)", "(n,he3*35)",
    "(n,he3*36)", "(n,he3*37)", "(n,he3*38)", "(n,he3*39)", "(n,he3*40)",
    "(n,he3*41)", "(n,he3*42)", "(n,he3*43)", "(n,he3*44)", "(n,he3*45)",
    "(n,he3*46)", "(n,he3*47)", "(n,he3*48)", "(n,he3*c) ", // 400
    "(n,a*0)   ",
    "(n,a*1)   ", "(n,a*2)   ", "(n,a*3)   ", "(n,a*4)   ", "(n,a*5)   ",
    "(n,a*6)   ", "(n,a*7)   ", "(n,a*8)   ", "(n,a*9)   ", "(n,a*10)  ",
    "(n,a*11)  ", "(n,a*12)  ", "(n,a*13)  ", "(n,a*14)  ", "(n,a*15)  ",
    "(n,a*16)  ", "(n,a*17)  ", "(n,a*18)  ", "(n,a*19)  ", "(n,a*20)  ",
    "(n,a*21)  ", "(n,a*22)  ", "(n,a*23)  ", "(n,a*24)  ", "(n,a*25)  ",
    "(n,a*26)  ", "(n,a*27)  ", "(n,a*28)  ", "(n,a*29)  ", "(n,a*30)  ",
    "(n,a*31)  ", "(n,a*32)  ", "(n,a*33)  ", "(n,a*34)  ", "(n,a*35)  ",
    "(n,a*36)  ", "(n,a*37)  ", "(n,a*38)  ", "(n,a*39)  ", "(n,a*40)  ",
    "(n,a*41)  ", "(n,a*42)  ", "(n,a*43)  ", "(n,a*44)  ", "(n,a*45)  ",
    "(n,a*46)  ", "(n,a*47)  ", "(n,a*48)  ", "(n,a*c)   ", // 450
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", // 475
    "(n,2n*0)  ",
    "(n,2n*1)  ", "(n,2n*2)  ", "(n,2n*3)  ", "(n,2n*4)  ", "(n,2n*5)  ",
    "(n,2n*6)  ", "(n,2n*7)  ", "(n,2n*8)  ", "(n,2n*9)  ", "(n,2n*10) ",
    "(n,2n*11) ", "(n,2n*12) ", "(n,2n*13) ", "(n,2n*14) ", "(n,2n*15) ",
    "(n,2n*c)  ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ", "(n,x)     ",
    "(n,x)     ", "(n,x)     ", "(n,x)     ",
];
const H719: &str = "(n,p*c)x  ";
const H739: &str = "(n,d*c)x  ";
const H759: &str = "(n,t*c)x  ";
const H779: &str = "(n,he3*c)x";
const H799: &str = "(n,a*c)x  ";
const HNDF9: [&str; 7] = ["(n,xn)    ", "(n,xgma)  ", "(n,xp)    ", "(n,xd)    ", "(n,xt)    ", "(n,xhe3)  ", "(n,xa)    "];
const HNDF10: &str = "damage    ";

/// `hndf(i)` with the Fortran bounds: an index out of 1..500 reads other
/// memory in the Fortran; here it panics.
fn hndf(i: i32) -> &'static str {
    HNDF[(i - 1) as usize]
}

/// `mtname`: the reaction name (10 characters) of an ENDF MT number.
/// `iverf` is the ENDF version of the endf module.
pub fn mtname(iverf: i32, mt: i32, izai: i32) -> String {
    let mut name = "          ".to_string();
    if iverf >= 6 || iverf == -1 {
        if (201..=207).contains(&mt) {
            name = HNDF9[(mt - 201) as usize].to_string();
        } else if mt == 444 {
            name = HNDF10.to_string();
        } else {
            let mut i = mt;
            if i > 999 {
                i -= 1000 * (i / 1000);
            }
            if i >= 600 {
                i -= 399;
            }
            name = hndf(i).to_string();
        }
    } else if mt <= 200 {
        name = hndf(mt).to_string();
    } else if (201..=207).contains(&mt) {
        name = HNDF9[(mt - 201) as usize].to_string();
    } else if mt == 444 {
        name = HNDF10.to_string();
    } else if (700..718).contains(&mt) {
        name = hndf(mt - 499).to_string();
    } else if mt == 718 {
        name = hndf(250).to_string();
    } else if mt == 719 {
        name = H719.to_string();
    } else if (720..738).contains(&mt) {
        name = hndf(mt - 469).to_string();
    } else if mt == 738 {
        name = hndf(300).to_string();
    } else if mt == 739 {
        name = H739.to_string();
    } else if (740..758).contains(&mt) {
        name = hndf(mt - 439).to_string();
    } else if mt == 758 {
        name = hndf(350).to_string();
    } else if mt == 759 {
        name = H759.to_string();
    } else if (760..779).contains(&mt) {
        name = hndf(mt - 409).to_string();
    } else if mt == 778 {
        name = hndf(400).to_string();
    } else if mt == 779 {
        name = H779.to_string();
    } else if (780..798).contains(&mt) {
        name = hndf(mt - 379).to_string();
    } else if mt == 798 {
        name = hndf(450).to_string();
    } else if mt == 799 {
        name = H799.to_string();
    }
    // alternate name when processing incident charged particle files
    if izai > 1 {
        if mt == 4 {
            name = "(z,n)     ".to_string();
        } else if mt == 5 {
            name = "(z,x)     ".to_string();
        } else if (izai == 1001 && mt == 103)
            || (izai == 1002 && mt == 104)
            || (izai == 1003 && mt == 105)
            || (izai == 2003 && mt == 106)
            || (izai == 2004 && mt == 107)
        {
            name = hndf(4).to_string();
        }
    }
    name
}

/// A string of exactly `n` characters (cut, or padded with blanks).
pub fn fix(s: &str, n: usize) -> String {
    let t: String = s.chars().take(n).collect();
    format!("{:<w$}", t, w = n)
}

/// `len_trim`.
pub fn len_trim(s: &str) -> usize {
    s.trim_end_matches(' ').len()
}

/// `newsuff`: put the suffix `suff` in the zaid `hz` (13 characters).
pub fn newsuff(c: &mut Ctx, mcnpx: i32, suff: f64, hz: &mut String) {
    let mut b: Vec<u8> = fix(hz, 13).into_bytes();
    let lenhz = len_trim(&String::from_utf8_lossy(&b)) as i32;
    // index(hz,'.',.true.): the last '.'
    let indx = b.iter().rposition(|&x| x == b'.').map(|p| p as i32 + 1).unwrap_or(0);
    if !(1..=7).contains(&indx) {
        c.mess("newsuff", "zaid name is nonstandard, no change made", "");
        return;
    }
    if mcnpx > 0 {
        let s = zero_pad(nint(1000.0 * suff), 3);
        b[indx as usize..indx as usize + 3].copy_from_slice(s.as_bytes());
    } else {
        let s = zero_pad(nint(100.0 * suff), 2);
        b[indx as usize..indx as usize + 2].copy_from_slice(s.as_bytes());
    }
    let indx = if mcnpx > 0 { 12 } else { 10 };
    if lenhz < indx {
        let idiff = indx - lenhz;
        let mut i = indx;
        while i >= indx - lenhz + 1 {
            b[(i - 1) as usize] = b[(i - idiff - 1) as usize];
            i -= 1;
        }
        for x in b.iter_mut().take(idiff as usize) {
            *x = b' ';
        }
    }
    *hz = String::from_utf8_lossy(&b).into_owned();
}

/// `iw.w` with leading zeros (`i2.2`, `i3.3`); a value that does not fit
/// gives stars.
fn zero_pad(v: i32, w: usize) -> String {
    if v < 0 {
        let s = format!("-{:0>width$}", -v, width = w);
        if s.len() > w {
            return "*".repeat(w);
        }
        return s;
    }
    let s = format!("{:0>width$}", v, width = w);
    if s.len() > w {
        return "*".repeat(w);
    }
    s
}

/// The saved variables of `typen` (`save hl,i`).
#[derive(Default)]
pub struct Typen {
    hl: [String; 4],
    i: i32,
}

impl Acer {
    /// `typen`: write an integer (`iflag=1`, i20) or a real (`iflag=2`,
    /// 1pe20.11) of `xss` to a type 1 ACE file, 4 to a line;
    /// `iflag=3` writes the partial line at the end.
    pub fn typen(&mut self, c: &mut Ctx, xss: &RV, l: i32, nout: i32, iflag: i32) {
        let t = &mut self.typen;
        if iflag == 3 && nout > 1 && t.i < 4 {
            let mut s = String::new();
            for j in 1..=t.i {
                s.push_str(&t.hl[(j - 1) as usize]);
            }
            c.io.write_line(nout, &s);
        } else {
            // mod(l-1,4): the sign of l-1, as Rust %
            t.i = (l - 1) % 4 + 1;
            let k = (t.i - 1) as usize;
            if iflag == 1 {
                t.hl[k] = ffmt::i(nint(xss[l]), 20);
            }
            if iflag == 2 {
                t.hl[k] = ffmt::e1p(xss[l], 20, 11);
            }
            if t.i == 4 {
                let s = format!("{}{}{}{}", t.hl[0], t.hl[1], t.hl[2], t.hl[3]);
                c.io.write_line(nout, &s);
            }
        }
    }

    /// `advance_to_locator`.
    pub fn advance_to_locator(&mut self, c: &mut Ctx, xss: &RV, nout: i32, l: &mut i32, locator: i32) {
        if *l < locator {
            let text = format!(
                "expected xss index ({}) greater than current index ({})",
                ffmt::i(locator, 6),
                ffmt::i(*l, 6)
            );
            c.mess("advance", &text, "xss array was padded accordingly");
            while *l < locator {
                self.typen(c, xss, *l, nout, 1);
                *l += 1;
            }
        } else if *l > locator {
            let text =
                format!("expected xss index ({}) less than current index ({})", ffmt::i(locator, 6), ffmt::i(*l, 6));
            c.error("advance", &text, "this may be a serious problem");
        }
    }

    /// `write_integer`.
    pub fn write_integer(&mut self, c: &mut Ctx, xss: &RV, nout: i32, l: &mut i32) {
        self.typen(c, xss, *l, nout, 1);
        *l += 1;
    }

    /// `write_real`.
    pub fn write_real(&mut self, c: &mut Ctx, xss: &RV, nout: i32, l: &mut i32) {
        self.typen(c, xss, *l, nout, 2);
        *l += 1;
    }

    /// `write_integer_list`.
    pub fn write_integer_list(&mut self, c: &mut Ctx, xss: &RV, nout: i32, l: &mut i32, n: i32) {
        for _ in 1..=n {
            self.typen(c, xss, *l, nout, 1);
            *l += 1;
        }
    }

    /// `write_real_list`.
    pub fn write_real_list(&mut self, c: &mut Ctx, xss: &RV, nout: i32, l: &mut i32, n: i32) {
        for _ in 1..=n {
            self.typen(c, xss, *l, nout, 2);
            *l += 1;
        }
    }
}

/// `ascle`: automatic scale for a linear axis (the same in `aceth`,
/// `acepn` and `acefc`).
pub fn ascle(m: i32, z1: &mut f64, z2: &mut f64, major: &mut i32, minor: &mut i32) {
    let one = 1.0f64;
    let ten = 10.0f64;
    let tentho = 10000.0f64;

    //--check input
    //--exit if parameters are unreasonable
    let mut zmin = *z1;
    let mut zmax = *z2;
    if zmax <= zmin || m <= 0 || m > 20 {
        *major = 1;
        *minor = 0;
        *z1 = 0.0;
        *z2 = 2.0 * *z2;
        return;
    }

    //--find minimum span per interval
    let fm = m as f64;
    if zmax == 0.0 || zmin == 0.0 {
        zmax = zmax - zmax.abs() / 1000000.0;
        zmin = zmin + zmin.abs() / 1000000.0;
    } else {
        let zbar = zmax / zmin;
        if zbar.abs() / 1000.0 >= one {
            zmin = 0.0;
        }
        if zbar.abs() * 1000.0 <= one {
            zmax = 0.0;
            zmax = zmax - zmax.abs() / 1000000.0;
            zmin = zmin + zmin.abs() / 1000000.0;
        } else {
            if ((zbar - 1.0).abs() - 5.0 * fm / 100000.0) > 0.0 {
                zmax = zmax - zmax.abs() / 1000000.0;
                zmin = zmin + zmin.abs() / 1000000.0;
            } else {
                let zbar = (zmax + zmin) / 2.0;
                let z = 26.0 * fm * zbar.abs() / 1000000.0;
                zmax = zbar + z;
                zmin = zbar - z;
            }
        }
    }
    let mut p = (zmax - zmin) / fm;

    //--determine k such that 10**k.le.p.lt.10**(k+1)
    let mut iflag = 0;
    let mut tenk = 1.0f64;
    if p < one {
        iflag = 1;
        p = 1.0 / p;
    }
    while p >= tentho {
        p = p / 10000.0;
        tenk = tenk * 10000.0;
    }
    while p >= ten {
        p = p / 10.0;
        tenk = tenk * 10.0;
    }
    if iflag != 0 {
        p = 10.0 / p;
        tenk = one / 10.0 / tenk;
    }

    //--determine dz such that dz = 1, 2 or 5 times 10**k
    let nm;
    let mut test = 2.0 + one / 100.0;
    if p <= test {
        test = 2.0 - one / 100.0;
        if p <= test {
            p = 1.0;
            nm = 5;
        } else {
            p = 2.0;
            nm = 4;
        }
    } else {
        test = 5.0 - one / 100.0;
        if p < test {
            p = 2.0;
            nm = 4;
        } else {
            p = 5.0;
            nm = 5;
        }
    }
    let dz = p * tenk;

    //--find the integers n1 and n2 of the new limits
    let mut n1 = (zmin / dz) as i32;
    let fn1 = n1 as f64;
    let mut z = fn1 * dz;
    if z > zmin {
        z = z - dz;
        n1 = n1 - 1;
    }
    *z1 = z;
    let mut n2 = (zmax / dz) as i32;
    let fn2 = n2 as f64;
    let mut z = fn2 * dz;
    if z < zmax {
        n2 = n2 + 1;
        z = z + dz;
    }
    *z2 = z;

    //--the values of major and minor can be set
    *major = n2 - n1;
    *minor = nm * *major;
}

/// `ascll`: adjust axis limits for a log scale (`aceth` and `acepn`;
/// `acefc` then makes the limits differ, `differ=true`).
pub fn ascll(amin: &mut f64, amax: &mut f64, differ: bool) {
    let b2 = 0.301e0;
    let b3 = 0.699e0;
    let b4 = 1.0e0;
    let ohoh1 = 0.001e0;
    let ten = 10.0f64;
    let top = amax.log10();
    let mut itop = top as i32;
    if top < 0.0 {
        itop -= 1;
    }
    let fi = itop as f64;
    let mut a = (itop + 1) as f64;
    if top <= fi + b3 + ohoh1 {
        a = fi + b3;
    }
    if top <= fi + b2 + ohoh1 {
        a = fi + b2;
    }
    if top <= fi + ohoh1 {
        a = fi;
    }
    *amax = ten.powf(a);
    let bot = amin.log10();
    let mut ibot = bot as i32;
    if bot < 0.0 {
        ibot -= 1;
    }
    let fb = ibot as f64;
    let mut a = fb;
    if bot >= fb + b2 - ohoh1 {
        a = fb + b2;
    }
    if bot >= fb + b3 - ohoh1 {
        a = fb + b3;
    }
    if bot >= fb + b4 - ohoh1 {
        a = fb + b4;
    }
    *amin = ten.powf(a);
    // make sure amin and amax differ.
    if differ && *amin == *amax {
        *amin = 0.1f32 as f64 * *amin;
        *amax = 10.0 * *amax;
    }
}
