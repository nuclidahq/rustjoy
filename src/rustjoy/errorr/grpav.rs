//! ERRORR group averages from pointwise data: the weight function
//! (egnwtf, egtwtf), the flux (egtflx), the cross section (egtsig), the
//! panel integrals (epanel) and the group averages on the union grid
//! (grpav).

use super::{Errorr, SLACK};
use crate::endf::Ctx;
use crate::farr::{RV};
use crate::ffmt;
use crate::fio::{Kind, Val};
use crate::fmath::{exp, pow, powc, sqrt};
use crate::groupr_tables::{W_W1, W_W2, W_W8};
use crate::util::physics::BK;
use crate::util::sigfig;

/// The extended claw weight function of ERRORR (not the same as the one
/// of GROUPR).
const W9: [f64; 102] = [
    0.0e0, 0.0e0, 0.0e0, 0.0e0, 1.0e0, 47.0e0, 47.0e0, 5.0e0, 1.39e-4, 3.019e6, 5.0e-4, 1.07e7, 1.0e-3, 2.098e7,
    5.0e-3, 8.939e7, 1.0e-2, 1.4638e8, 2.5e-2, 2.008e8, 4.0e-2, 1.7635e8, 5.0e-2, 1.478e8, 1.0e-1, 4.0e7, 1.4e-1,
    1.13e7, 1.5e-1, 7.6e6, 4.14e-1, 2.79e6, 1.13e0, 1.02e6, 3.06e0, 3.77e5, 8.32e0, 1.39e5, 2.26e1, 5.11e4, 6.14e1,
    1.88e4, 1.67e2, 6.91e3, 4.54e2, 2.54e3, 1.235e3, 9.35e2, 3.35e3, 3.45e2, 9.12e3, 1.266e2, 2.48e4, 4.65e1, 6.76e4,
    1.71e1, 1.84e5, 6.27e0, 3.03e5, 3.88e0, 5.0e5, 3.6e0, 8.23e5, 2.87e0, 1.353e6, 1.75e0, 1.738e6, 1.13e0, 2.232e6,
    0.73e0, 2.865e6, 0.4e0, 3.68e6, 2.05e-1, 6.07e6, 3.9e-2, 7.79e6, 1.63e-2, 1.0e7, 6.5e-3, 1.2e7, 7.6e-3, 1.3e7,
    1.23e-2, 1.35e7, 2.64e-2, 1.4e7, 1.14e-1, 1.41e7, 1.14e-1, 1.42e7, 1.01e-1, 1.43e7, 6.5e-2, 1.46e7, 1.49e-2,
    1.5e7, 4.0e-3, 1.6e7, 1.54e-3, 1.7e7, 0.85e-3,
];

fn getr(v: &Option<Val>, d: f64) -> f64 {
    match v {
        Some(Val::Real(x)) => *x,
        Some(Val::Int(i)) => *i as f64,
        _ => d,
    }
}

fn table(w: &[f64]) -> RV {
    let mut r = RV::new(w.len() + 8);
    r.0[..w.len()].copy_from_slice(w);
    r
}

impl Errorr {
    /// Set up the weight function: read in a TAB1 record or the
    /// parameters of an analytic weight function, or use a built-in one.
    pub(super) fn egnwtf(&mut self, c: &mut Ctx) {
        let zero = 0.0f64;
        let iwtt = self.iwt.abs();
        self.wght = RV::new(0);

        if iwtt == 1 {
            //--arbitrary
            c.io.so("\n weight function......read in");
            let iw = 10000usize;
            let mut win = vec![0.0f64; iw + 1];
            let v = c.io.input.read(&vec![Kind::Real; iw]);
            for i in 1..=iw {
                win[i] = getr(&v[i - 1], win[i]);
            }
            let mut iww = 0;
            for (i, w) in win.iter().enumerate().skip(1) {
                if *w != zero {
                    iww = i;
                }
            }
            self.wght = RV::new(iww + 8);
            for i in 1..=iww {
                self.wght[i as i32] = win[i];
            }
        } else if iwtt == 2 {
            //--constant
            c.io.so("\n weight function......constant for all l");
        } else if iwtt == 3 {
            //--1/e
            c.io.so("\n weight function......1/e for all l");
        } else if iwtt == 4 {
            //--1/e+fission+thermal
            let v = c.io.input.read(&[Kind::Real; 4]);
            self.eb = getr(&v[0], self.eb);
            self.tb = getr(&v[1], self.tb);
            self.ec = getr(&v[2], self.ec);
            self.tc = getr(&v[3], self.tc);
            let (eb, tb, ec, tc) = (self.eb, self.tb, self.ec, self.tc);
            if eb > 50.0 * tb {
                self.ab = 1.0;
                self.ac = 0.0;
            } else {
                self.ab = 1.0 / (exp(-eb / tb) * powc(eb, 2));
                let mut pwr = 3.0f64;
                pwr = pwr / 2.0;
                self.ac = 1.0 / (exp(-ec / tc) * pow(ec, pwr));
            }
            self.wght = RV::new(6 + 8);
            self.wght[1] = eb;
            self.wght[2] = tb;
            self.wght[3] = self.ab;
            self.wght[4] = ec;
            self.wght[5] = tc;
            self.wght[6] = self.ac;
            c.io.so(&format!(
                "\n weight function......thermal + 1/e + fission\n thermal breakpoint and temperature  {}{}\n fission breakpoint and temperature  {}{}",
                ffmt::e1p(eb, 12, 4),
                ffmt::e1p(tb, 12, 4),
                ffmt::e1p(ec, 12, 4),
                ffmt::e1p(tc, 12, 4)
            ));
        } else if iwtt == 5 {
            //--epri-cell light water reactor weight.
            c.io.so("\n weight function......epri-cell lwr");
            let mut w = W_W1.to_vec();
            w.extend_from_slice(&W_W2);
            self.wght = table(&w);
        } else if iwtt == 6 || iwtt == 7 {
            //--(thermal) -- (1/e) -- (fission + fusion)
            c.io.so("\n weight function......(thermal) -- (1/e) -- (fission + fusion)");
            if iwtt > 6 {
                c.io.so(&format!("{}temperature dependent", " ".repeat(22)));
            }
        } else if iwtt == 8 {
            //--thermal--1/e--fast reactor--fission + fusion
            c.io.so("\n weight function...thermal--1/e--fast reactor--fission + fusion");
            self.wght = table(&W_W8);
        } else if iwtt == 9 || iwtt == 10 {
            //--extended claw weight function
            c.io.so("\n weight function......extended claw weight function");
            if iwtt > 9 {
                c.io.so(&format!("{}temperature dependent", " ".repeat(22)));
            }
            self.wght = table(&W9);
        } else if iwtt == 11 || iwtt == 12 {
            //--vitamin-e weight function
            c.io.so("\n weight function......vitamin-e");
            if iwtt > 11 {
                c.io.so(&format!("{}temperature dependent", " ".repeat(22)));
            }
        } else {
            c.error("egnwtf", "illegal weight function requested.", " ");
        }
    }

    /// Retrieve or compute the weight function set up by egnwtf.
    pub(super) fn egtwtf(&mut self, c: &mut Ctx, e: f64, enext: &mut f64, idis: &mut i32, wtf: &mut f64) {
        let con1 = 7.45824e7f64;
        let con2 = 1.0e0f64;
        let con3 = 1.44934e-9f64;
        let con4 = 3.90797e-2f64;
        let con5 = 2.64052e-5f64;
        let con6 = 6.76517e-2f64;
        let en1 = 0.414e0f64;
        let en2 = 2.12e6f64;
        let en3 = 1.0e7f64;
        let en4 = 1.252e7f64;
        let en5 = 1.568e7f64;
        let therm = 0.0253e0f64;
        let theta = 1.415e6f64;
        let fusion = 2.5e4f64;
        let ep = 1.407e7f64;
        let emax = 1.0e10f64;
        let s110 = 1.10e0f64;
        let s101 = 1.01e0f64;
        let s1002 = 1.002e0f64;
        let s1005 = 1.005e0f64;
        let s10001 = 1.0001e0f64;
        let tenth = 0.1e0f64;
        let half = 0.5e0f64;
        let two = 2.0e0f64;
        let veb = 5.0e5f64;
        let wt6a = 0.054e0f64;
        let wt6b = 1.57855e-3f64;
        let wt6c = 2.1e6f64;
        let wt6d = 2.32472e-12f64;
        let wt6e = 1.4e6f64;
        let wt6f = 2.5e4f64;
        let wt6g = 1.407e7f64;
        let wt6h = 2.51697e-11f64;
        let wt6i = 1.6e6f64;
        let wt6j = 3.3e5f64;
        let wt10a = 0.15e0f64;
        let wt10b = 300.0e0f64;
        let wt10c = 1.15e6f64;
        let exmin = -89.0e0f64;
        let zero = 0.0f64;

        //--initialize
        *idis = 0;
        if e == zero {
            self.wt_ip = 2;
            self.wt_ir = 1;
            self.wt_ipl = 0;
            *enext = emax;
            self.wt_step = s110;
            return;
        }

        //--branch to desired method
        let iwtt = self.iwt.abs();

        if iwtt == 1 || iwtt == 5 || iwtt == 8 || iwtt == 9 {
            //--tabulated
            c.terpa(wtf, e, enext, idis, &self.wght.at(1), &mut self.wt_ip, &mut self.wt_ir);
            if *wtf != zero {
                if self.wt_ip != self.wt_ipl {
                    self.wt_step = s10001 * pow(*enext / e, tenth);
                    self.wt_ipl = self.wt_ip;
                }
                let mut enxt = self.wt_step * e;
                if enxt > s101 * e {
                    enxt = s101 * e;
                }
                if *enext > enxt {
                    *idis = 0;
                }
                if *enext > enxt {
                    *enext = enxt;
                }
            }
        } else if iwtt == 2 {
            //--constant for all orders
            *wtf = 1.0;
            *enext = s101 * e;
        } else if iwtt == 3 {
            //--1/e for all orders
            *wtf = 1.0 / e;
            *enext = s101 * e;
        } else if iwtt == 4 {
            //--thermal + 1/e + fission
            //--wght(1) to wght(6) are eb, tb, ab, ec, tc, ac
            let w = &self.wght;
            if e <= w[1] {
                *wtf = w[3] * e * exp(-e / w[2]);
                *enext = s101 * e;
                if e < w[1] && *enext > w[1] {
                    *enext = w[1];
                }
            } else if e <= w[4] {
                *wtf = 1.0 / e;
                *enext = s101 * e;
                if e < w[4] && *enext > w[4] {
                    *enext = w[4];
                }
            } else {
                *wtf = w[6] * sqrt(e) * exp(-e / w[5]);
                *enext = s101 * e;
            }
        } else if iwtt == 6 || iwtt == 7 {
            //--(thermal) -- (1/e) -- (fission + fusion)
            //--with optional t dependence
            let mut tt = wt6a;
            if iwtt > 6 {
                tt = self.tempin * BK;
            }
            let bb = 2.0 * tt;
            let mut cc = 1.0f64;
            if iwtt > 6 {
                cc = wt6b * exp(two) / powc(bb, 2);
            }
            if e <= bb {
                *wtf = cc * e * exp(-e / tt);
                *enext = s101 * e;
            } else if e <= wt6c {
                *wtf = wt6b / e;
                *enext = s101 * e;
            } else {
                *wtf = wt6d * sqrt(e) * exp(-e / wt6e);
                let pow_ = -powc(sqrt(e / wt6f) - sqrt(wt6g / wt6f), 2) / 2.0;
                if pow_ > exmin {
                    *wtf = *wtf + wt6h * exp(pow_);
                }
                *enext = s101 * e;
                let mut test = wt6i;
                if (e - wt6g).abs() <= test {
                    *enext = s1005 * e;
                }
                test = wt6j;
                if (e - wt6g).abs() <= test {
                    *enext = s1002 * e;
                }
            }
        } else if iwtt == 10 {
            //--temperature-dependent thermal part
            let ea = BK * self.tempin;
            let eb = wt10a * self.tempin / wt10b;
            if e < eb {
                *wtf = wt10c * (e / powc(eb, 2)) * exp(-(e - eb) / ea);
                *enext = s101 * e;
                if *enext > eb {
                    *enext = eb;
                }
            } else {
                c.terpa(wtf, e, enext, idis, &self.wght.at(1), &mut self.wt_ip, &mut self.wt_ir);
                if *wtf == zero {
                    *enext = emax;
                } else {
                    if self.wt_ip != self.wt_ipl {
                        self.wt_step = s10001 * pow(*enext / e, tenth);
                        self.wt_ipl = self.wt_ip;
                    }
                    let mut enxt = self.wt_step * e;
                    if enxt > s101 * e {
                        enxt = s101 * e;
                    }
                    if *enext > enxt {
                        *idis = 0;
                    }
                    if *enext > enxt {
                        *enext = enxt;
                    }
                }
            }
        } else if iwtt == 11 || iwtt == 12 {
            //--vitamin-e weight function (ornl-5510)
            //--with optional t dependence
            *enext = s101 * e;
            if e < en1 {
                let mut tt = therm;
                if iwtt > 11 {
                    tt = self.tempin * BK;
                }
                let mut cc = con1;
                if iwtt > 11 {
                    cc = con2 * exp(en1 / tt) / powc(en1, 2);
                }
                *wtf = cc * e * exp(-e / tt);
                if *enext > en1 {
                    *enext = en1;
                }
            } else if e < en2 {
                *wtf = con2 / e;
                if *enext > en2 {
                    *enext = en2;
                }
            } else if e < en3 {
                *wtf = con3 * pow(e, half) * exp(-e / theta);
                if *enext > en3 {
                    *enext = en3;
                }
            } else if e < en4 {
                *wtf = con4 / e;
                if *enext > en4 {
                    *enext = en4;
                }
            } else if e < en5 {
                *wtf = con5 * exp(-5.0 * powc(pow(e, half) - pow(ep, half), 2) / fusion);
                if (e - ep).abs() <= veb {
                    *enext = s1002 * e;
                }
                if *enext > en5 {
                    *enext = en5;
                }
            } else {
                *wtf = con6 / e;
            }
        }

        //--warn User when the weight function is zero; it most likely
        //  means the xs energy range extends beyond the weight function
        //  energy range.
        if *wtf == zero && self.mwtf == 0 {
            self.mwtf = 1;
            c.mess(
                "egtwtf",
                "xs energy range exceeds weight function range",
                "some multgroup data may be suspect",
            );
        }

        //--return enext on an even grid
        *enext = sigfig(*enext, 7, 0);
    }

    /// Retrieve or compute the weighting fluxes.
    #[allow(unused_assignments)]
    pub(super) fn egtflx(
        &mut self,
        c: &mut Ctx,
        e: f64,
        enext: &mut f64,
        idis: &mut i32,
        flux: &mut [[f64; 11]; 11],
        nl: i32,
        nz: i32,
    ) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let big = 1.0e10f64;
        let zero = 0.0f64;
        let mut en = 0.0f64;
        let mut wtf = 0.0f64;
        let mut t = 0.0f64;
        let mut tot = [0.0f64; 11];

        //--initialize.
        if e == zero {
            self.egtwtf(c, e, &mut en, idis, &mut wtf);
            if self.nscr2 == 0 {
                return;
            }
            c.findf(self.matd, 3, 1, self.nscr2);
            nw = c.npage + 50;
            if self.fx_atot.len() == 0 {
                self.fx_atot = RV::new(nw as usize + SLACK);
            }
            c.contio(self.nscr2, 0, 0, &mut self.fx_atot.at(1), &mut nb, &mut nw);
            c.gety2(e, enext, idis, &mut t, self.nscr2, &mut self.fx_atot.at(1));
            return;
        }

        //--compute self-shielded point flux assuming flux
        //--is proportional to the inverse total cross section.
        //--test for infinite dilution (i.e., nscr2=0)
        if self.nscr2 == 0 {
            *enext = big;
        } else {
            c.gety2(e, enext, idis, &mut t, self.nscr2, &mut self.fx_atot.at(1));
            for iz in 1..=nz as usize {
                tot[iz] = t;
            }
        }
        let mut idisc = 0i32;
        for il in 1..=nl as usize {
            self.egtwtf(c, e, &mut en, &mut idisc, &mut wtf);
            if en < *enext {
                *idis = idisc;
            }
            if en < *enext {
                *enext = en;
            }
            for iz in 1..=nz as usize {
                flux[iz][il] = wtf;
                if self.nscr2 != 0 {
                    let mut tmin = 1.0f64;
                    tmin = tmin / 1000.0;
                    if tot[iz] <= zero {
                        tot[iz] = tmin;
                    }
                    if il == 1 {
                        flux[iz][1] = flux[iz][1] / (1.0 + tot[iz] / self.sigz[iz]);
                    } else {
                        flux[iz][il] = flux[iz][il - 1] / (1.0 + tot[iz] / self.sigz[iz]);
                    }
                }
            }
        }
    }

    /// Retrieve the reaction cross section defined by mfd and mtd.
    /// Initialize if e=0.
    fn egtsig(&mut self, c: &mut Ctx, e: f64, enext: &mut f64, idis: &mut i32, sig: &mut [f64; 11]) {
        let zero = 0.0f64;
        let mut s = 0.0f64;
        if e == zero {
            //--initialize
            self.sg_nsig = self.npend;
            let mut mf = 3;
            if self.mfd == 13 || self.mfd == 17 {
                mf = 13;
            }
            let mtd = self.mtd;
            let mut mt = 0;
            if mtd <= 200 {
                mt = mtd;
            }
            if mtd == 207 {
                mt = mtd;
            }
            if mtd == 261 {
                mt = mtd;
            }
            if (600..=699).contains(&mtd) {
                mt = mtd;
            }
            if (700..=799).contains(&mtd) {
                mt = mtd;
            }
            if (800..=891).contains(&mtd) {
                mt = mtd;
            }
            if mtd == 251 || mtd == 252 || mtd == 253 {
                mt = 2;
            }
            if mt == 0 {
                c.error("egtsig", "mt=0.", " ");
            }
            c.findf(self.matd, mf, mt, self.sg_nsig);
            let (mut nb, mut nw) = (0i32, c.npage + 50);
            // asig(350) in the Fortran
            if self.sg_asig.len() == 0 {
                self.sg_asig = RV::new(350 + SLACK);
            }
            c.contio(self.sg_nsig, 0, 0, &mut self.sg_asig.at(1), &mut nb, &mut nw);
            c.gety1(e, enext, idis, &mut s, self.sg_nsig, &mut self.sg_asig.at(1));
        } else {
            //--retrieve point cross sections.
            c.gety1(e, enext, idis, &mut s, self.sg_nsig, &mut self.sg_asig.at(1));
            for iz in 1..=self.nsigz as usize {
                sig[iz] = s;
            }
        }
    }

    /// Generalized group constant integrals for one panel. The upper
    /// boundary of the panel is the smallest of ehi, the next cross
    /// section point and the next flux point. `ans` is `ans(nl,nz,*)`.
    pub(super) fn epanel(
        &mut self,
        c: &mut Ctx,
        elo: f64,
        ehi: &mut f64,
        ans: &mut [f64],
        nl: i32,
        nz: i32,
        iglo: &mut i32,
        mfcov: i32,
    ) {
        let delta = 0.999995e0f64;
        let mut sig = [0.0f64; 11];
        let mut flux = [[0.0f64; 11]; 11];
        let mut en = 0.0f64;
        let a = |n: i32, iz: i32, k: i32| ((n - 1) + nl * ((iz - 1) + nz * (k - 1))) as usize;

        //--retrieve factors in integrands at lower boundary.
        let il = 1usize;
        let iz = 1usize;
        *iglo = 1;
        if self.ep_idisc != 0 || elo != self.ep_elast {
            self.ep_elast = elo;
            let mut enext = self.ep_enext;
            let mut idisc = self.ep_idisc;
            let mut slst = self.ep_slst;
            if mfcov == 34 {
                self.egtlgc(c, elo, &mut enext, &mut idisc, &mut slst);
            } else {
                self.egtsig(c, elo, &mut enext, &mut idisc, &mut slst);
            }
            let mut flst = self.ep_flst;
            let mut idiscf = self.ep_idiscf;
            self.egtflx(c, elo, &mut en, &mut idiscf, &mut flst, nl, nz);
            if en == enext && idiscf > idisc {
                idisc = idiscf;
            }
            if en < enext {
                idisc = idiscf;
            }
            if en < enext {
                enext = en;
            }
            self.ep_enext = enext;
            self.ep_idisc = idisc;
            self.ep_slst = slst;
            self.ep_flst = flst;
            self.ep_idiscf = idiscf;
        }

        //--retrieve cross section and flux at upper boundary.
        if self.ep_enext < *ehi {
            *ehi = self.ep_enext;
        }
        let mut ehigh = *ehi;
        if self.ep_idisc > 0 {
            ehigh = *ehi * delta;
        }
        let mut enext = self.ep_enext;
        let mut idisc = self.ep_idisc;
        if mfcov == 34 {
            self.egtlgc(c, ehigh, &mut enext, &mut idisc, &mut sig);
        } else {
            self.egtsig(c, ehigh, &mut enext, &mut idisc, &mut sig);
        }
        let mut idiscf = self.ep_idiscf;
        self.egtflx(c, ehigh, &mut en, &mut idiscf, &mut flux, nl, nz);
        if en == enext && idiscf > idisc {
            idisc = idiscf;
        }
        if en < enext {
            idisc = idiscf;
        }
        if en < enext {
            enext = en;
        }

        //--compute group cross sections and fluxes.
        let bq = (ehigh - elo) / 2.0;
        let flst = &self.ep_flst;
        ans[a(il as i32, iz as i32, 1)] = ans[a(il as i32, iz as i32, 1)] + (flux[iz][il] + flst[iz][il]) * bq;
        for n in 1..=nl {
            let rr = (sig[n as usize] * flux[iz][il] + self.ep_slst[n as usize] * flst[iz][il]) * bq;
            ans[a(n, iz as i32, 2)] = ans[a(n, iz as i32, 2)] + rr;
        }

        //--save last values.
        self.ep_elast = *ehi;
        for n in 1..=nl as usize {
            self.ep_slst[n] = sig[n];
        }
        self.ep_flst[1][1] = flux[1][1];
        if en == enext && idiscf > idisc {
            idisc = idiscf;
        }
        if en < enext {
            idisc = idiscf;
        }
        if en < enext {
            enext = en;
        }
        self.ep_enext = enext;
        self.ep_idisc = idisc;
        self.ep_idiscf = idiscf;
    }

    /// Compute multigroup cross sections for the reactions needed for the
    /// covariance matrices, on the union of the user group structure and
    /// the energy grid of mfcov.
    #[allow(unused_assignments)]
    pub(super) fn grpav(&mut self, c: &mut Ctx, mprint: i32, tempin: f64) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let nt = 1;
        let nz = 1;
        let ngg = 0;
        let eps = 1.0e-9f64;
        let big = 1.0e10f64;
        let elow = 1.0e-5f64;
        let zero = 0.0f64;
        let mut sig = [0.0f64; 11];
        let mut flux = [[0.0f64; 11]; 11];
        let mut b = RV::new(8 + SLACK);
        let mut ans = [0.0f64; 2];

        //--initialize
        if self.iread == 2 {
            c.error("grpav", "not coded for multimaterial group averaging.", " ");
        }
        let sec = c.timer();
        c.io.so(&format!("\n computing multigroup cross sections{}{}s", " ".repeat(33), ffmt::f(sec, 8, 1)));
        self.egnwtf(c);
        let mut nwds = self.nunion + 10;
        if (c.npage + 50) > nwds {
            nwds = c.npage + 50;
        }
        let mut scr = RV::new(nwds as usize + SLACK);
        self.nsigz = 1;
        self.sigz[1] = big;
        self.nscr2 = 11;
        self.ngout = -10; // careful ... must match ntp (colaps) and ntape (errorr)!
        c.repoz(self.ngout);
        c.math = 0;
        c.mfh = 0;
        c.mth = 0;
        let mut z = RV::new(20 + SLACK);
        crate::farr::pack_text(&[b' '; 68], &mut z.0[..17]);
        c.tpidio(0, self.ngout, 0, &mut z.at(1), &mut nb, &mut nw);
        if (self.egn[1] - elow).abs() <= eps {
            self.egn[1] = elow;
        }
        let etop = self.un[1 + self.nunion];

        //--search for desired mat and temperatures on pendf tape
        c.repoz(self.npend);
        c.findf(self.matd, 1, 0, self.npend);
        c.contio(self.npend, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let mut idone = 0;
        while idone == 0 {
            self.za = c.c1h;
            self.awr = c.c2h;
            if c.iverf >= 5 {
                c.contio(self.npend, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            }
            if c.iverf >= 6 {
                c.contio(self.npend, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            }
            c.hdatio(self.npend, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if (c.c1h - tempin).abs() <= tempin / 10000.0 {
                idone = 1;
            }
            if idone == 0 {
                if c.c1h > tempin {
                    idone = 2;
                }
                if idone == 0 {
                    c.tomend(self.npend, 0, 0, &mut scr.at(1));
                    c.contio(self.npend, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    if c.math != self.matd {
                        idone = 2;
                    }
                }
            }
        }
        if idone == 2 {
            let strng = format!("unable to find temp={}", ffmt::e1p(tempin, 11, 3));
            c.error("grpav", &strng, " ");
        }

        //--write head record for this material on gout tape.
        c.nsh = 1;
        c.math = self.matd;
        c.mfh = 1;
        c.mth = 451;
        scr[1] = self.za;
        scr[2] = self.awr;
        scr[3] = 0.0;
        scr[4] = nz as f64;
        scr[5] = -11.0;
        scr[6] = nt as f64;
        c.contio(0, self.ngout, 0, &mut scr.at(1), &mut nb, &mut nw);
        scr[1] = tempin;
        scr[2] = 0.0;
        scr[3] = self.nunion as f64;
        scr[4] = ngg as f64;
        scr[5] = (self.nunion + 4) as f64;
        scr[6] = 0.0;
        nw = 7;
        scr[nw] = 0.0;
        nw += 1;
        scr[nw] = self.sigz[1];
        let np1 = self.nunion + 1;
        for i in 1..=np1 {
            scr[i + nw] = self.un[i];
        }
        nw += np1;
        // add a zero for the ngg+1 entry, redefine nwds for listio
        scr[nw + 1] = 0.0;
        nwds = nt + nz + self.nunion + 1 + ngg + 1;
        let mut nl = 1;
        scr[5] = nw as f64;
        let mut indx = 1;
        c.listio(0, self.ngout, 0, &mut scr.at(1), &mut nb, &mut nwds);
        while nb != 0 {
            indx += nwds;
            c.moreio(0, self.ngout, 0, &mut scr.at(indx), &mut nb, &mut nwds);
        }
        let mut mfold = 1;
        let mut mtold = 451;
        let nshold = c.nsh;
        c.asend(self.ngout, 0);

        //--store total cross section from pendf tape for later use

        //--if this is an infinite dilution calculation,
        //--omit the reading and storing of mt=1
        let mut infdel = 1;
        for nsz in 1..=self.nsigz as usize {
            if self.sigz[nsz] < 1.0e8 {
                infdel = 0;
            }
        }
        if infdel == 1 {
            self.nscr2 = 0;
        } else {
            c.findf(self.matd, 3, 1, self.npend);
            if self.npend < 0 {
                self.nscr2 = -self.nscr2;
            }
            c.repoz(self.nscr2);
            c.nsh = 1;
            c.math = 1;
            c.afend(self.nscr2, 0);
            c.contio(self.npend, self.nscr2, 0, &mut scr.at(1), &mut nb, &mut nw);
            c.tosend(self.npend, self.nscr2, 0, &mut scr.at(1));
            c.amend(self.nscr2, 0);
            c.atend(self.nscr2, 0);
            c.repoz(self.nscr2);
        }
        c.nsh = nshold;

        //--main loop over reactions
        self.mfd = 3;
        for imt in 1..=self.nga {
            self.mtd = self.iga[imt];
            if self.mfcov == 34 && self.mtd != 2 {
                continue;
            }
            if self.mtd == 452 || self.mtd == 455 || self.mtd == 456 {
                let strng = format!("cannot group average mt={}", ffmt::i(self.mtd, 3));
                c.error("grpav", &strng, "use groupr first, then error with ngout.ne.0");
            }
            if self.mtd == 3 {
                c.mess("grpav", "mt3 cross sections are constructed", " from total minus elastic");
                continue;
            }
            let mtname = " ".repeat(60);
            let time = c.timer();

            //--initialize
            let ng2 = 2;
            nl = 1;
            let e = 0.0f64;
            let mut thresh = 0.0f64;
            let mut idis = 0i32;
            self.egtsig(c, e, &mut thresh, &mut idis, &mut sig);

            // for threshold less than highest union group
            if thresh <= etop {
                let mut enext = 0.0f64;
                self.egtflx(c, e, &mut enext, &mut idis, &mut flux, nl, nz);
                if mprint != 0 {
                    if tempin == zero {
                        c.io.so(&format!(
                            "\n group constants at t=zero deg k{}{}s",
                            " ".repeat(37),
                            ffmt::f(time, 8, 1)
                        ));
                    }
                    if tempin != zero {
                        c.io.so(&format!(
                            "\n group constants at t={} deg k{}{}s",
                            ffmt::e1p(tempin, 9, 3),
                            " ".repeat(32),
                            ffmt::f(time, 8, 1)
                        ));
                    }
                    c.io.so(&format!(
                        " for mf{} and mt{} {}",
                        ffmt::i(self.mfd, 2),
                        ffmt::i(self.mtd, 3),
                        mtname
                    ));
                    c.io.so(&format!("{}group{}constant", " ".repeat(15), " ".repeat(5)));
                }

                //--loop over initial energy groups
                for ig in 1..=self.nunion {
                    let mut elo = self.un[ig];
                    let ehi = self.un[1 + ig];
                    let mut ig2lo = 0;
                    if ehi > thresh {
                        //--compute the group integrals
                        enext = ehi;
                        ans[0] = 0.0;
                        ans[1] = 0.0;
                        let mut idone = 0;
                        while idone == 0 {
                            self.epanel(c, elo, &mut enext, &mut ans, nl, nz, &mut ig2lo, 33);
                            if enext == ehi {
                                idone = 1;
                            }
                            if idone == 0 {
                                elo = enext;
                                enext = ehi;
                            }
                        }

                        //--write this group on gout tape.
                        nw = nl * nz * ng2;
                        if ans[0] != zero {
                            ans[1] = ans[1] / ans[0];
                        } else {
                            ans[1] = zero;
                        }
                        if mprint != 0 {
                            c.io.so(&format!("{}{}{}{}", " ".repeat(14), ffmt::i(ig, 4), " ".repeat(5), ffmt::e1p(ans[1], 11, 4)));
                        }
                        c.mfh = self.mfd;
                        c.mth = self.mtd;
                        if c.mfh != mfold {
                            c.afend(self.ngout, 0);
                            c.mfh = self.mfd;
                            c.mth = self.mtd;
                        }
                        if c.mth != mtold {
                            b[1] = self.za;
                            b[2] = self.awr;
                            b[3] = nl as f64;
                            b[4] = nz as f64;
                            b[5] = 0.0;
                            b[6] = self.nunion as f64;
                            nwds = 6;
                            c.contio(0, self.ngout, 0, &mut b.at(1), &mut nb, &mut nwds);
                            mfold = self.mfd;
                            mtold = self.mtd;
                        }
                        if ans[1] != zero || ig == self.nunion {
                            b[1] = tempin;
                            b[2] = 0.0;
                            b[3] = ng2 as f64;
                            b[4] = ig2lo as f64;
                            b[5] = nw as f64;
                            b[6] = ig as f64;
                            b[7] = ans[0];
                            b[8] = ans[1];
                            nwds = 8;
                            c.listio(0, self.ngout, 0, &mut b.at(1), &mut nb, &mut nwds);
                        }
                    }
                }
                c.asend(self.ngout, 0);
            } else {
                // write message if mt has threshold gt highest union energy
                let strng = format!("mf {} mt {}", ffmt::i(self.mfd, 2), ffmt::i(self.mtd, 3));
                c.mess("grpav", &strng, "has threshold gt highest union energy.");
            }
        }

        //--grpav is finished.
        c.afend(self.ngout, 0);
        c.amend(self.ngout, 0);
        c.atend(self.ngout, 0);
        let sec = c.timer();
        c.io.so(&format!("\n group averaging completed{}{}s\n", " ".repeat(43), ffmt::f(sec, 8, 1)));
    }
}
