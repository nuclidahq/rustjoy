//! MF32 resolved resonances with the SAMMY method (`rpxsamm`): LRF=3 or 7,
//! LCOMP=1 or 2. The group sensitivities come from the SAMMY partial
//! derivatives (`Want_Partial_Derivs`), and are folded with the parameter
//! covariances into `crr`, which `rescon` adds to the File 33 covariances.

use super::Errorr;
use crate::endf::Ctx;
use crate::farr::{RM, RV};
use crate::ffmt;
use crate::fmath::{ipow, nint, pow, powc};
use crate::util::physics::AMASSN;
use crate::util::sigfig;

const RC1: f64 = 0.123e0;
const RC2: f64 = 0.08e0;
const THIRD: f64 = 0.333333333e0;

impl Errorr {
    /// Resolved resonances with the SAMMY method.
    ///
    /// The Fortran sets the module variable `ier` to 1 here; `resprx`
    /// keeps that effect on its loop over energy ranges.
    pub(super) fn rpxsamm(&mut self, c: &mut Ctx, nwscr: i32, a: &mut RV, cflx: &RV, csig: &RM) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let eps = 0.01e0f64;
        let epm = 1.0e-7f64;
        let zero = 0.0f64;
        let ten = 10.0f64;
        const NODMAX: i32 = 30000;
        const MAXB: i32 = 90000;
        let mut enode = RV::new(NODMAX as usize);
        let mut b = RV::new(MAXB as usize);
        let mut l3 = 1i32;

        //--read in the resonance parameters for computing cross sections
        let isrrr = 1;
        self.ier = 1;
        let ier = 1;
        self.rskiprp(c, self.nscr6, &mut b, isrrr, ier, MAXB);
        let mut jnow = 1;
        c.contio(self.nscr6, 0, 0, &mut b.at(jnow), &mut nb, &mut nw);
        let el = c.c1h;
        enode[1] = sigfig(el, 7, 1);
        let eh = c.c2h;
        enode[2] = sigfig(eh, 7, -1);
        let mut nodes = 2;
        self.lru = c.l1h;
        self.lrf = c.l2h;
        jnow += 6;
        let mut spin = 0.0f64;
        let mut ap = 0.0f64;
        self.samm.rdsammy(
            c, self.nscr6, ier, &mut jnow, self.nro, self.naps, self.lrf, el, eh, &mut enode, &mut nodes, NODMAX, &mut spin,
            &mut ap, &mut b, MAXB,
        );
        let mut nresp = 1;
        let mut ncoef = 0;
        self.samm.ppsammy(c, 1, &mut ncoef, &mut nresp);
        let lrf = self.lrf;
        let lcomp = self.lcomp;

        //--read the parameter covariances
        let ncov = if lrf != 7 || lcomp != 2 { nresp } else { 2 * nresp };
        let mut sdev = RV::new(ncov.max(0) as usize);
        let mut cov = RM::new(ncov.max(0) as usize, ncov.max(0) as usize);

        if lrf == 3 && lcomp == 1 {
            //--lrf=3 and lcomp=1
            let mut l1 = self.lptr;
            c.contio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
            let nsrs = c.n1h;
            self.nsrs = nsrs;
            self.nlrs = c.n2h;
            for _i in 1..=nsrs {
                l1 = self.lptr;
                c.listio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                l1 += nw;
                while nb > 0 {
                    if l1 > nwscr {
                        c.error("rpxsamm", "storage exceeded", " ");
                    }
                    c.moreio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                    l1 += nw;
                }
                self.mpar = nint(a[self.lptr + 2]);
                self.nrb = nint(a[self.lptr + 5]);
                self.nvs1 = 6 * self.nrb;
                self.npar = self.mpar * self.nrb;
            }
        } else if lrf == 3 && lcomp == 2 {
            //--lrf=3 and lcomp=2
            self.nrb = 0;
            let mut nind = 1;
            let lbg = self.lptr;
            for nn in 1..=self.nls {
                let mut l1 = self.lptr;
                c.listio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                l1 += nw;
                while nb > 0 {
                    c.moreio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                    l1 += nw;
                }
                if l1 > nwscr {
                    let strng2 = format!(
                        "require={}  supply={} for nwds given in s.covout",
                        ffmt::i(l1, 8),
                        ffmt::i(nwscr, 8)
                    );
                    c.error("rpxsamm", "storage exceeded", &strng2);
                }
                let lptr = self.lptr;
                if nn == 1 {
                    let awri = a[lptr];
                    self.arat = awri / (awri + 1.0);
                    let aw = AMASSN * awri;
                    self.ra = RC1 * pow(aw, THIRD) + RC2;
                    self.ral = self.ra;
                    self.apl = ap;
                }
                self.mpar = nint(a[lptr + 2]);
                let nrs = nint(a[lptr + 5]);
                self.nrb += nrs;
                l3 = lptr;
                for _n2 in 1..=nrs {
                    l3 += 12;
                    cov[(nind, nind)] = a[l3];
                    cov[(nind + 1, nind + 1)] = a[l3 + 2];
                    cov[(nind + 2, nind + 2)] = a[l3 + 3];
                    nind += 3;
                }
                l3 = lbg + (self.nrb - nrs + 1) * 6;
                let mut l2 = lptr + 6;
                for _n2 in 1..=nrs {
                    for n3 in 1..=6 {
                        a[l3 + n3 - 1] = a[l2 + n3 - 1];
                    }
                    l3 += 6;
                    l2 += 12;
                }
                self.lptr = l1;
            }
            c.contio(self.nendf, 0, 0, &mut a.at(l3), &mut nb, &mut nw);
            let mut nx = c.l1h;
            if nx == 0 {
                nx = 2;
            }
            let nm = c.n1h;
            for _n2 in 1..=nm {
                nw = nx;
                c.intgio(self.nendf, 0, 0, &mut a.at(l3), &mut nb, &mut nw);
                let nn1 = nint(a[l3]);
                let nn2 = nint(a[l3 + 1]);
                let mut nn2p = nn2 - 1;
                let fact = (2 * ipow(10, nx)) as f64;
                for n3 in 3..=nw {
                    nn2p += 1;
                    if nn2p >= nn1 {
                        break;
                    }
                    let l2 = l3 - 1 + n3;
                    if nint(a[l2]) > 0 {
                        cov[(nn2p, nn1)] = ((2.0 * a[l2] + 1.0) / fact) * cov[(nn2p, nn2p)] * cov[(nn1, nn1)];
                    } else if nint(a[l2]) < 0 {
                        cov[(nn2p, nn1)] = (-(-2.0 * a[l2] + 1.0) / fact) * cov[(nn2p, nn2p)] * cov[(nn1, nn1)];
                    }
                    cov[(nn1, nn2p)] = cov[(nn2p, nn1)];
                }
            }
        } else if lrf == 7 && lcomp == 1 {
            //--lrf=7 and lcomp=1
            let lptr = self.lptr;
            c.contio(self.nendf, 0, 0, &mut a.at(lptr), &mut nb, &mut nw);
            self.nsrs = c.n1h;
            self.nlrs = c.n2h;
            c.contio(self.nendf, 0, 0, &mut a.at(lptr), &mut nb, &mut nw);
            for _i in 1..=self.nls {
                let mut l1 = lptr;
                c.listio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                self.nrb = c.l2h;
                while nb != 0 {
                    l1 += nw;
                    if l1 > nwscr {
                        c.error("rpxsam", "storage exceeded", "in a");
                    }
                    c.moreio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                }
            }
            let mut l1 = lptr;
            c.listio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
            let nparb = c.n2h;
            while nb != 0 {
                l1 += nw;
                if l1 > nwscr {
                    c.error("rpxsam", "storage exceeded", "in a");
                }
                c.moreio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
            }
            let mut l2 = lptr + 5;
            for i1 in 1..=nparb {
                for i2 in i1..=nparb {
                    l2 += 1;
                    cov[(i1, i2)] = a[l2];
                    if i1 != i2 {
                        cov[(i2, i1)] = cov[(i1, i2)];
                    }
                }
            }
        } else if lrf == 7 && lcomp == 2 {
            //--lrf=7 and lcomp=2
            c.listio(self.nendf, 0, 0, &mut a.at(1), &mut nb, &mut nw);
            let lptr = self.lptr;
            let mut ip = 0;
            for _i in 1..=self.nls {
                let mut l1 = lptr;
                c.listio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                let nch = c.n2h;
                c.listio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                let nx = c.n2h;
                while nb != 0 {
                    l1 += nw;
                    if l1 > nwscr {
                        c.error("rpxsam", "storage exceeded", "in a");
                    }
                    c.moreio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                }

                //--extract the standard deviations (uncertainties)
                for i1 in 1..=nx {
                    for i2 in 1..=1 + nch {
                        ip += 1;
                        sdev[ip] = a[lptr + 6 + (i1 - 1) * 12 + 6 + i2 - 1];
                    }
                }
            }
            self.npar = ip;

            //--read the compact correlation matrix
            l3 = lptr;
            c.contio(self.nendf, 0, 0, &mut a.at(l3), &mut nb, &mut nw);
            let mut nx = c.l1h;
            if nx == 0 {
                nx = 2;
            }
            let nm = c.n1h;
            for i in 1..=self.npar {
                cov[(i, i)] = 1.0;
            }
            for _n2 in 1..=nm {
                nw = nx;
                c.intgio(self.nendf, 0, 0, &mut a.at(l3), &mut nb, &mut nw);
                let nn1 = nint(a[l3]);
                let nn2 = nint(a[l3 + 1]);
                let mut nn2p = nn2 - 1;
                let fact = 2.0 * powc(ten, nx);
                for n3 in 3..=nw {
                    nn2p += 1;
                    if nn2p >= nn1 {
                        break;
                    }
                    let l2 = l3 - 1 + n3;
                    if nint(a[l2]) > 0 {
                        cov[(nn2p, nn1)] = (2.0 * a[l2] + 1.0) / fact;
                    } else if nint(a[l2]) < 0 {
                        cov[(nn2p, nn1)] = -(-2.0 * a[l2] + 1.0) / fact;
                    }
                    cov[(nn1, nn2p)] = cov[(nn2p, nn1)];
                }
            }

            //--convert the correlation matrix to a covariance matrix
            for i in 1..=self.npar {
                for j in 1..=self.npar {
                    cov[(i, j)] = cov[(i, j)] * sdev[i] * sdev[j];
                }
            }
        }

        //--calculate the group-wise sensitivities using sammy derivatives
        let ngn = self.ngn;
        let nmt = self.nmt;
        let nmtres = self.nmtres;
        let mut nnn = nmt;
        if nmtres + 2 > nnn {
            nnn = nmtres + 2;
        }
        let nnn = nnn as usize;
        let sidx = |n1: i32, i1: i32, n3: i32| -> usize {
            ((n1 - 1) + nmt * ((i1 - 1) + ngn * (n3 - 1))) as usize
        };
        let mut sens = vec![0.0f64; (nmt * ngn * nresp).max(0) as usize];
        // sens of one group, in the order in which it is used
        let mut group = RM::new(nresp.max(0) as usize, nmt.max(0) as usize);
        let mut sigp = RV::new(nnn);
        let mut sigpn = RV::new(nnn);
        let mut sigpl = RV::new(nnn);
        let (nc, nr, nmr) = (ncoef.max(1) as usize, nresp.max(1) as usize, nmtres.max(1) as usize);
        let mut siga = RM::new(nc, nmr);
        let mut sigan = RM::new(nc, nmr);
        let mut sigal = RM::new(nc, nmr);
        let mut sigx = RM::new(nr, nmr);
        let mut sigxn = RM::new(nr, nmr);
        let mut sigxl = RM::new(nr, nmr);
        let mut sflx = RV::new(ngn as usize);
        let mut sigs = RM::new(ngn as usize, nnn);
        let mut e = 0.0f64;
        let mut enext = 0.0f64;
        let mut idis = 0i32;
        let mut wtl = 0.0f64;
        let mut wt = 0.0f64;
        self.egtwtf(c, e, &mut enext, &mut idis, &mut wtl);
        let mmtres = self.mmtres;
        for i1 in 1..=ngn {
            let mut frac = 0.0f64;
            let elo = self.egn[i1];
            let ehi = self.egn[i1 + 1];
            e = elo;
            self.samm.cssammy(c, e, &mut sigpl, &mut sigal, &mut sigxl, &mmtres, nmtres, ncoef, nresp, ier, &b);
            if e > enode[nodes] {
                for n1 in 1..=nmtres + 2 {
                    sigpl[n1] = 0.0;
                }
                for n1 in 1..=nmtres {
                    for n2 in 1..=nresp {
                        sigxl[(n2, n1)] = 0.0;
                    }
                }
            }
            self.egtwtf(c, e, &mut enext, &mut idis, &mut wtl);
            let mut ee = elo;
            let mut eel = ee;
            enext = ehi;
            loop {
                // 100 continue
                if ee > enode[nodes] {
                    enext = ehi;
                } else if ee == enode[nodes] {
                    enext = sigfig(enode[nodes], 7, 1);
                } else {
                    if (1.0 + eps) * ee < enext {
                        enext = (1.0 + eps) * ee;
                    }
                    let mut i2 = 1;
                    while enode[i2] <= ee && i2 < nodes {
                        i2 += 1;
                    }
                    if i2 <= nodes && enode[i2] < enext {
                        enext = enode[i2];
                    }
                }
                ee = enext;
                // the values at ee are the ones of the last middle point
                let mut known = false;
                'l110: loop {
                    if known {
                        std::mem::swap(&mut sigp, &mut sigpn);
                        std::mem::swap(&mut sigx, &mut sigxn);
                    } else {
                        self.samm.cssammy(c, ee, &mut sigp, &mut siga, &mut sigx, &mmtres, nmtres, ncoef, nresp, ier, &b);
                        if ee > enode[nodes] {
                            for n1 in 1..=nmtres + 2 {
                                sigp[n1] = 0.0;
                            }
                            for n1 in 1..=nmtres {
                                for n2 in 1..=nresp {
                                    sigx[(n2, n1)] = 0.0;
                                }
                            }
                        }
                    }
                    self.egtwtf(c, ee, &mut enext, &mut idis, &mut wt);
                    e = (ee + eel) / 2.0;
                    let listing = c.io.listing_len();
                    self.samm.cssammy(c, e, &mut sigpn, &mut sigan, &mut sigxn, &mmtres, nmtres, ncoef, nresp, ier, &b);
                    if e > enode[nodes] {
                        for n1 in 1..=nmtres + 2 {
                            sigpn[n1] = 0.0;
                        }
                        for n1 in 1..=nmtres {
                            for n2 in 1..=nresp {
                                sigxn[(n2, n1)] = 0.0;
                            }
                        }
                    }
                    if eel < e {
                        for n1 in 1..=nmtres + 2 {
                            if ee >= enode[nodes] {
                                break;
                            }
                            if (sigpn[n1] - (sigp[n1] + sigpl[n1]) / 2.0).abs() > eps * sigpn[n1] + epm {
                                ee = e;
                                // (a message comes each time)
                                known = c.io.listing_len() == listing;
                                continue 'l110;
                            }
                        }
                    } else {
                        let strng1 = format!("convergence issue for e={}", ffmt::e1p(eel, 10, 3));
                        c.mess("rpxsamm", &strng1, "check reconstructed xs for steep increase");
                    }
                    break;
                }
                let mut k = 0usize;
                for i in 1..=self.nek as usize {
                    if ee >= self.ek[i] && ee < self.ek[i + 1] {
                        k = i;
                    }
                }
                for n1 in 1..=nmt {
                    for n2 in 1..=nmt {
                        let mt2 = self.mts[n2 as usize];
                        let mut k2 = 0;
                        if mt2 == 2 {
                            k2 = 2;
                        }
                        if mt2 == 18 {
                            k2 = 3;
                        }
                        if mt2 == 102 {
                            k2 = 4;
                        }
                        for i in 3..=nmtres {
                            if mt2 == mmtres[i as usize] {
                                k2 = i + 2;
                            }
                        }
                        if k2 != 0 {
                            let ak = self.akxy_k(n2, n1, k);
                            sigs[(i1, n1)] = sigs[(i1, n1)] + ak * (ee - eel) * (sigp[k2] * wt + sigpl[k2] * wtl) / 2.0;
                        }
                    }
                }
                for n1 in 1..=nmt {
                    for n2 in 1..=nmt {
                        let mt2 = self.mts[n2 as usize];
                        let mut k2 = 0;
                        for i in 1..=nmtres {
                            if mt2 == mmtres[i as usize] {
                                k2 = i;
                            }
                        }
                        if k2 != 0 {
                            let de = self.akxy_k(n2, n1, k) * (ee - eel);
                            let col = |s: &RM| (k2 - 1) as usize * s.n1..(k2 - 1) as usize * s.n1 + nresp.max(0) as usize;
                            let x = sigx.v[col(&sigx)].iter().zip(&sigxl.v[col(&sigxl)]);
                            for (s, (x, xl)) in group.col_mut(n1).iter_mut().zip(x) {
                                *s = *s + de * (x * wt + xl * wtl) / 2.0;
                            }
                        }
                    }
                }
                sflx[i1] = sflx[i1] + (ee - eel) * (wt + wtl) / 2.0;
                if sigp[1] != zero {
                    frac = frac + (ee - eel) * (wt + wtl) / 2.0;
                }
                for n1 in 1..=nmtres + 2 {
                    sigpl[n1] = sigp[n1];
                }
                eel = ee;
                wtl = wt;
                for n1 in 1..=nmtres {
                    for n3 in 1..=ncoef {
                        sigal[(n3, n1)] = siga[(n3, n1)];
                    }
                    for n3 in 1..=nresp {
                        sigxl[(n3, n1)] = sigx[(n3, n1)];
                    }
                }
                if ee >= ehi {
                    break;
                }
            }

            //--adjust to groupr cross sections
            frac = frac / sflx[i1];
            for n1 in 1..=nmt {
                let mut rat = 1.0f64;
                if sigs[(i1, n1)] != zero {
                    rat = cflx[i1] * csig[(i1, n1)] / sigs[(i1, n1)];
                }
                for (n3, s) in (1..).zip(group.col_mut(n1)) {
                    sens[sidx(n1, i1, n3)] = *s * rat * frac;
                    *s = 0.0;
                }
            }
        }

        //--fold sensitivities with covariances to get cross reaction values
        //  For each element of crr, the Fortran adds the terms with i in the
        //  outer loop and j in the inner loop. Here the loops over ig2 and n2
        //  are inside them, which does not change the order for an element.
        self.crr = vec![0.0f64; (ngn * ngn * nmt * nmt).max(0) as usize];
        if ngn < 1 || nmt < 1 || nresp < 1 {
            return;
        }
        // cov(i,j) for each i is one run of memory, and the part of each run
        // that has values which are not zero (no list of them: it can be
        // larger than cov)
        let (n, step) = (nresp as usize, cov.n1);
        for i in 0..n {
            for j in 0..i {
                cov.v.swap(i * step + j, j * step + i);
            }
        }
        let mut nonzero = 0usize;
        let part: Vec<(u32, u32)> = cov
            .v
            .chunks_exact(step)
            .take(n)
            .map(|v| {
                let v = &v[..n];
                nonzero += v.iter().filter(|x| **x != zero).count();
                let first = v.iter().position(|x| *x != zero).unwrap_or(0);
                let end = v.iter().rposition(|x| *x != zero).map_or(0, |k| k + 1);
                (first as u32, end as u32)
            })
            .collect();
        // sens(n2,ig2) for each j is one run of memory
        let run = (nmt * ngn) as usize;
        let nmt = nmt as usize;
        // a term with a zero adds a zero, which changes nothing (the sums
        // start at +0, so they are never -0), if the other value is finite
        let finite = sens.iter().chain(cov.v.iter()).all(|x| x.is_finite());
        // rows(n2,ig2,n1) of crr for one ig
        let fold = |ig: usize, rows: &mut [f64]| {
            for (i, &(first, end)) in part.iter().enumerate() {
                let si = &sens[i * run + ig * nmt..][..nmt];
                let (first, end) = (first as usize, end as usize);
                for (j, &tmp) in (first..end).zip(&cov.v[i * step + first..]) {
                    if tmp == zero {
                        continue;
                    }
                    let sj = &sens[j * run..][..run];
                    for (rows, &s) in rows.chunks_exact_mut(run).zip(si) {
                        if s == zero && finite {
                            continue;
                        }
                        let t = tmp * s;
                        for (r, s) in rows.iter_mut().zip(sj) {
                            *r = *r + t * s;
                        }
                    }
                }
            }
        };
        let work = nonzero * ngn as usize * nmt * run;
        let threads = if work < 1_000_000 { 1 } else { c.threads.min(ngn as usize) };
        let next = std::sync::atomic::AtomicUsize::new(0);
        let ngn = ngn as usize;
        let crr = std::sync::Mutex::new(&mut self.crr);
        let some = || {
            let mut rows = vec![0.0f64; nmt * run];
            loop {
                let ig = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if ig >= ngn {
                    break;
                }
                rows.fill(0.0);
                fold(ig, &mut rows);
                let mut crr = crr.lock().unwrap();
                for (k, x) in rows.iter().enumerate() {
                    let (n2, ig2, n1) = (k % nmt, k % run / nmt, k / run);
                    // (as crr_off)
                    crr[ig + ngn * (ig2 + ngn * (n1 + nmt * n2))] = *x;
                }
            }
        };
        std::thread::scope(|scope| {
            for _ in 1..threads {
                scope.spawn(some);
            }
            some();
        });
    }

    /// `akxy(n2,n1,k)`; the Fortran reads outside the array when no ek
    /// interval holds the energy (k=0). Here that value is taken as zero.
    fn akxy_k(&self, n2: i32, n1: i32, k: usize) -> f64 {
        if k == 0 {
            0.0
        } else {
            self.akxy[(n2, n1, k as i32)]
        }
    }

    /// Flat offset of `crr(ig,ig2,n1,n2)` (column-major, 0-based).
    pub(super) fn crr_off(&self, ig: i32, ig2: i32, n1: i32, n2: i32) -> usize {
        let (ngn, nmt) = (self.ngn, self.nmt);
        ((ig - 1) + ngn * ((ig2 - 1) + ngn * ((n1 - 1) + nmt * (n2 - 1)))) as usize
    }
}
