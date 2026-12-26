//! RECENT `FILE3`: add the resonance contribution to the MF=3 background.

use super::*;

impl Recent {
    fn head_save(&mut self) {
        let h = self.e.h;
        self.f3.save1 = [h.c1, h.c2];
        self.f3.isave1 = [h.l1, h.l2, h.n1, h.n2, h.mat, h.mf, h.mt];
    }
    fn head_restore(&mut self) {
        let s = self.f3.isave1;
        let h = &mut self.e.h;
        h.c1 = self.f3.save1[0];
        h.c2 = self.f3.save1[1];
        h.l1 = s[0];
        h.l2 = s[1];
        h.n1 = s[2];
        h.n2 = s[3];
        h.mat = s[4];
        h.mf = s[5];
        h.mt = s[6];
    }

    fn makeplus23(&mut self, n: i32) {
        if self.makeplus == 1 {
            for kp in 1..=n {
                if self.b[x_sig23(kp)] < 0.0 {
                    self.e.minus3 += 1;
                    self.b[x_sig23(kp)] = 0.0;
                }
            }
        }
    }

    /// POINTO of n points of (ETAB23, SIG23) from index i0
    fn pointo23(&mut self, n: i32) {
        let n = n.max(0) as usize;
        let x: Vec<f64> = self.b[x_etab23(1)..x_etab23(1) + n].to_vec();
        let y: Vec<f64> = self.b[x_sig23(1)..x_sig23(1) + n].to_vec();
        self.e.pointo(&x, &y, n as i32);
    }

    fn react_line(t: &mut L, r: &[u8; 8], mt: i32) {
        t.s(" ").a(r, 8).i(mt, 5);
    }

    /// `FILE3`
    pub(crate) fn file3(&mut self) {
        let bcdcp: [&[u8; 8]; 5] = [b"   (n,p)", b"   (n,d)", b"   (n,t)", b" (n,He3)", b"   (n,a)"];
        let mtcp = [600, 650, 700, 750, 800];
        let izero = 0;
        let ione = 1;
        let okdiff = 1.0e-9f64;
        let zerod = 0.0f64;
        self.e.maxie0();
        let f = &mut self.f3;
        f.mreact[1] = 1;
        f.mreact[2] = 2;
        f.mreact[3] = 3;
        f.negadd[1] = self.negtab[1];
        f.negadd[2] = self.negtab[2];
        f.negadd[3] = self.negtab[3];
        f.mtadd[1] = 1;
        f.mtadd[2] = 2;
        f.mtadd[3] = 102;
        f.reacts[1] = *b"   Total";
        f.reacts[2] = *b" Elastic";
        f.reacts[3] = *b" Capture";
        f.qadd[1] = 0.0;
        f.qadd[2] = 0.0;
        f.qadd[3] = 0.0;
        let mut nrout = 3i32;
        if self.lrf7 != 0 {
            // 10
            nrout = self.nreact;
            let mut kreact = self.nreact;
            for j in 3..=self.nreact as usize {
                f.mreact[j] = j as i32;
                f.negadd[j] = self.negtab[j];
                f.mtadd[j] = self.mtreact[j];
                f.reacts[j] = *b"   Other";
                f.qadd[j] = self.qreact[j];
                if f.mtadd[j] == 18 {
                    f.reacts[j] = *b" Fission";
                    kreact += 1;
                    let k = kreact as usize;
                    f.mreact[k] = f.mreact[j];
                    f.negadd[k] = self.negtab[j];
                    f.mtadd[k] = 19;
                    f.reacts[k] = *b" (n,f) 1";
                    f.qadd[k] = self.qreact[j];
                    continue;
                }
                let mut kk = 0;
                for k in 103..=107 {
                    if f.mtadd[j] == k {
                        kk = k;
                        break;
                    }
                }
                if kk != 0 {
                    f.reacts[j] = *bcdcp[(kk - 103) as usize];
                    kreact += 1;
                    let k = kreact as usize;
                    f.mreact[k] = f.mreact[j];
                    f.negadd[k] = self.negtab[j];
                    f.mtadd[k] = mtcp[(kk - 103) as usize];
                    f.reacts[k] = *b"   Level";
                    f.qadd[k] = self.qreact[j];
                    continue;
                }
                if f.mtadd[j] == 102 {
                    f.reacts[j] = *b" Capture";
                }
                if f.mtadd[j] == 19 {
                    f.reacts[j] = *b" (n,f) 1";
                }
                if f.mtadd[j] >= 50 && f.mtadd[j] <= 91 {
                    f.reacts[j] = *b"   Level";
                }
            }
            self.nreact = kreact;
            nrout = kreact;
            let n = self.nreact as usize;
            for j in 3..=n {
                for jj in j + 1..=n {
                    if f.mtadd[jj] >= f.mtadd[j] {
                        continue;
                    }
                    let mm1 = f.mtadd[jj];
                    let mm2 = f.mreact[jj];
                    let mm3 = f.negadd[jj];
                    let rsort = f.reacts[jj];
                    let qsort = f.qadd[jj];
                    f.mtadd[jj] = f.mtadd[j];
                    f.negadd[jj] = f.negadd[j];
                    f.mreact[jj] = f.mreact[j];
                    f.reacts[jj] = f.reacts[j];
                    f.qadd[jj] = f.qadd[j];
                    f.mtadd[j] = mm1;
                    f.mreact[j] = mm2;
                    f.negadd[j] = mm3;
                    f.reacts[j] = rsort;
                    f.qadd[j] = qsort;
                }
            }
            let _ = nrout;
        } else if self.nreact != 3 {
            f.mreact[3] = 4;
            f.mreact[4] = 4;
            f.mreact[5] = 3;
            f.negadd[3] = self.negtab[4];
            f.negadd[4] = self.negtab[4];
            f.negadd[5] = self.negtab[3];
            f.mtadd[3] = 18;
            f.mtadd[4] = 19;
            f.mtadd[5] = 102;
            f.reacts[3] = *b" Fission";
            f.reacts[4] = *b" (n,f) 1";
            f.reacts[5] = *b" Capture";
            f.qadd[3] = 0.0;
            f.qadd[4] = 0.0;
            f.qadd[5] = 0.0;
            nrout = 5;
        }
        // 70
        let mut t = L::new();
        t.s(" Summary of Output MT #").nl().s(&rule('-', 78)).nl();
        for (k, kk) in (1..=nrout as usize).enumerate() {
            t.i(self.f3.mtadd[kk], 5);
            if k % 10 == 9 {
                t.nl();
            }
        }
        if nrout <= 0 || nrout % 10 != 0 {
            t.nl();
        }
        self.e.tty(&t);
        self.e.lst(&t);
        if self.imedit == 2 {
            let mut t = L::new();
            t.s(&rule('=', 78)).nl().s(" Edit of File 3 Data").nl().s(&rule('=', 78)).nl();
            t.s(" Reaction   MT  File 3").nl().s("                Points Comments").nl().s(&rule('=', 78)).nl();
            self.e.both(&t);
        } else {
            if self.npoint <= 0 {
                self.e.copym();
                self.e.maxie3(1);
                self.e.timemat();
                return;
            }
            let mut t = L::new();
            t.s(&rule('=', 78)).nl().s(" Combining File 2 and File 3 Data").nl().s(&rule('=', 78)).nl();
            t.s(" Reaction   MT  File 2  File 3  Combined")
                .nl()
                .s("                Points  Points    Points Comments")
                .nl()
                .s(&rule('=', 78))
                .nl();
            self.e.both(&t);
        }
        // 100
        let mut mf3end = 0i32;
        self.neg1 = 0;
        for i in 1..=nrout as usize {
            self.negtab[i] = 0;
        }
        for ireact in 1..=nrout {
            let ir = ireact as usize;
            let mut nout2 = self.npoint;
            let mut mskip;
            let index = self.f3.mreact[ir];
            if index <= 0 {
                continue;
            }
            self.e.minus3 = 0;
            self.e.implus = 0;
            self.e.elast = 0.0;
            let reacts = self.f3.reacts[ir];
            let mtaddi = self.f3.mtadd[ir];
            let mut lbl;
            if mf3end == 0 {
                lbl = 120;
            } else if mf3end > 0 {
                lbl = 580;
            } else {
                self.head_restore();
                mf3end = 0;
                lbl = 150;
            }
            'one: loop {
                match lbl {
                    120 => {
                        self.e.conti();
                        let h = self.e.h;
                        if h.mf == 3 {
                            lbl = 150;
                            continue;
                        }
                        if h.mf > 3 || h.mat <= 0 {
                            mf3end = 2;
                            self.head_save();
                            lbl = 580;
                            continue;
                        }
                        mf3end = 1;
                        lbl = 580;
                    }
                    150 => {
                        let mth = self.e.h.mt;
                        if mth == mtaddi {
                            lbl = 160;
                            continue;
                        }
                        if mth > mtaddi {
                            // 560
                            self.head_save();
                            mf3end = -1;
                            lbl = 580;
                            continue;
                        }
                        self.e.conto();
                        self.e.copys();
                        lbl = 120;
                    }
                    160 => {
                        let c = self.e.cardi();
                        self.leader_set(&c);
                        let (n1, n2) = (c.n1, c.n2);
                        let (mut int, mut nbt) = (self.int, self.nbt);
                        self.e.terpi(&mut nbt[1..], &mut int[1..], n1);
                        self.int = int;
                        self.nbt = nbt;
                        self.e.terptest(&nbt[1..], &int[1..], n1, n2, 3);
                        let temp;
                        if self.iverse == 6 {
                            temp = self.temp3;
                        } else {
                            let mut tp = self.e.ld.c1;
                            if self.e.h.mt == 1 {
                                self.f3.temp1 = tp;
                            }
                            if self.e.ld.l2 != 0 {
                                tp = self.f3.temp1;
                            }
                            temp = tp;
                        }
                        if temp > 0.0 {
                            let mut f = [b' '; 11];
                            out9(temp, &mut f);
                            let mut t = L::new();
                            Self::react_line(&mut t, &reacts, mtaddi);
                            t.i(nout2, 8).i(izero, 8).i(nout2, 10).s(" Background ").b(&f).s(" Kelvin.").nl();
                            t.rep(9, "ERROR===").s("ERROR==").nl();
                            t.s(" This code calculates 0 Kelvin cross section and Outputs them to MF=3.").nl();
                            t.s(" To be COMPATIBLE the Background Temperature included in MF/MT=1/451").nl();
                            t.s(" MUST be 0 Kelvin. PLEASE correct the Temperature in MF/MT=1/451 and").nl();
                            t.s(" re-run this code.").nl().s(&rule('=', 79)).nl().s(" EXECUTION TERMINATED.").nl();
                            self.e.both(&t);
                            self.e.enderror();
                        }
                        if self.imedit == 2 {
                            let mut t = L::new();
                            Self::react_line(&mut t, &reacts, mtaddi);
                            t.i(n2, 8).nl();
                            self.e.both(&t);
                            self.e.skips();
                            break 'one;
                        }
                        let mth = self.e.h.mt;
                        if self.lfwx == 0 && (mth == 18 || mth == 19) {
                            let mut t = L::new();
                            warn7(&mut t);
                            Self::react_line(&mut t, &reacts, mtaddi);
                            t.i(izero, 8).i(n2, 8).i(n2, 10).s(" All Fission Widths are ZERO.").nl();
                            t.x(35).s(" WilL Output Background Cross Section.").nl();
                            self.e.both(&t);
                            self.e.conto();
                            let mut c = self.e.ld;
                            c.n1 = ione;
                            self.e.cardo(&mut c);
                            let nbto = [n2];
                            self.e.terpo(&nbto, &[2], 1);
                            self.e.copys();
                            break 'one;
                        }
                        // 210
                        self.merge(index, &reacts, mtaddi, n2, okdiff);
                        lbl = 650;
                    }
                    580 => {
                        if mtaddi == 18 || mtaddi == 19 {
                            if self.lfwx <= 0 {
                                break 'one;
                            }
                        }
                        if self.imedit == 2 {
                            let mut t = L::new();
                            Self::react_line(&mut t, &reacts, mtaddi);
                            t.x(8).s(" No Background.").nl();
                            self.e.both(&t);
                            break 'one;
                        }
                        if mtaddi == 19 {
                            let mut t = L::new();
                            Self::react_line(&mut t, &reacts, mtaddi);
                            t.i(izero, 8)
                                .i(izero, 8)
                                .i(izero, 10)
                                .s(" No Background. Never Output for first chance fission")
                                .nl();
                            self.e.both(&t);
                            break 'one;
                        }
                        if self.imback != 1 {
                            let mut t = L::new();
                            Self::react_line(&mut t, &reacts, mtaddi);
                            t.i(izero, 8)
                                .i(izero, 8)
                                .i(izero, 10)
                                .s(" No Background. No Output (as per Input Parameter)")
                                .nl();
                            self.e.both(&t);
                            break 'one;
                        }
                        // 610
                        self.e.h.mat = self.matnow;
                        self.e.h.mf = 3;
                        self.e.h.mt = mtaddi;
                        let c2out = self.f3.qadd[ir];
                        if self.f3.negadd[ir] <= 0 {
                            self.f3.negadd[ir] = 1;
                        }
                        mskip = self.f3.negadd[ir] - 1;
                        mskip = 3 * (mskip / 3);
                        nout2 = self.npoint - mskip;
                        let mut t = L::new();
                        Self::react_line(&mut t, &reacts, mtaddi);
                        t.i(nout2, 8).i(izero, 8).i(nout2, 10).s(" No Background. Output Resonance Part.").nl();
                        self.e.both(&t);
                        let mut c = Card {
                            c1: self.za,
                            c2: self.awr,
                            l1: izero,
                            l2: izero,
                            n1: izero,
                            n2: izero,
                            ..Default::default()
                        };
                        self.e.cardo(&mut c);
                        let mut c = Card {
                            c1: zerod,
                            c2: c2out,
                            l1: izero,
                            l2: izero,
                            n1: ione,
                            n2: nout2,
                            ..Default::default()
                        };
                        self.e.cardo(&mut c);
                        self.e.terpo(&[nout2], &[2], 1);
                        let h = self.e.h;
                        self.e.maxie1(h.mat, h.mf, h.mt);
                        if self.npoint > self.npage {
                            self.iscr2.rewind();
                        }
                        let mut ipoint = 1;
                        loop {
                            if self.npoint > self.npage {
                                self.iscr2_read();
                            }
                            self.kpoint = ipoint + self.npagm1;
                            if self.kpoint > self.npoint {
                                self.kpoint = self.npoint;
                            }
                            let kout = (self.kpoint - ipoint) + 1;
                            for k in 1..=kout {
                                self.b[x_sig3(k)] = self.b[x_sig2(index, k)];
                            }
                            if self.makeplus == 1 {
                                for kp in 1..=kout {
                                    if self.b[x_sig3(kp)] < 0.0 {
                                        self.e.minus3 += 1;
                                        self.b[x_sig3(kp)] = 0.0;
                                    }
                                }
                            }
                            if mskip <= 0 {
                                let n = kout.max(0) as usize;
                                let x: Vec<f64> = self.b[x_etab2(1)..x_etab2(1) + n].to_vec();
                                let y: Vec<f64> = self.b[x_sig3(1)..x_sig3(1) + n].to_vec();
                                self.e.pointo(&x, &y, kout);
                                let (a, b) = (self.b[x_etab2(kout)], self.b[x_sig3(kout)]);
                                self.e.maxie2(a, b);
                            } else {
                                if mskip <= kout {
                                    let kkout = kout - mskip;
                                    let nout1 = mskip + 1;
                                    let n = kkout.max(0) as usize;
                                    let x: Vec<f64> = self.b[x_etab2(nout1)..x_etab2(nout1) + n].to_vec();
                                    let y: Vec<f64> = self.b[x_sig3(nout1)..x_sig3(nout1) + n].to_vec();
                                    self.e.pointo(&x, &y, kkout);
                                    let (a, b) = (self.b[x_etab2(nout1)], self.b[x_sig3(nout1)]);
                                    self.e.maxie2(a, b);
                                }
                                // 640
                                mskip -= kout;
                                if mskip <= 0 {
                                    mskip = 0;
                                }
                            }
                            ipoint += self.npage;
                            if ipoint > self.npoint {
                                break;
                            }
                        }
                        let h = self.e.h;
                        self.e.outs(h.mat, h.mf);
                        lbl = 650;
                    }
                    _ => {
                        // 650
                        if self.e.minus3 > 0 {
                            let mut t = L::new();
                            warn7(&mut t);
                            t.x(35).s(" Above Cross Section is Negative at").i(self.e.minus3, 6).s(" Energies.").nl();
                            self.e.both(&t);
                            if self.makeplus == 1 {
                                let mut t = L::new();
                                t.x(35).s(" As per INPUT Option, Negative Cross Section Set = 0.").nl();
                                self.e.both(&t);
                            }
                        }
                        if self.e.implus <= 0 {
                            let mut t = L::new();
                            warn7(&mut t);
                            t.x(35).s(" Above Cross Section is NOT Positive at ANY Energy").nl();
                            self.e.lst(&t);
                            self.e.tty(&t);
                        }
                        break 'one;
                    }
                }
            }
        }
        // 660 done
        let mut t = L::new();
        t.s(&rule('=', 78)).nl();
        self.e.both(&t);
        if mf3end < 0 {
            self.head_restore();
            self.e.conto();
            self.e.copyf();
        } else if mf3end == 0 {
            self.e.copyf();
        } else if mf3end == 1 {
            let m = self.e.h.mat;
            self.e.outf(m);
        } else {
            let m = self.e.h.mat;
            self.e.outf(m);
            self.head_restore();
            self.e.conto();
            if self.e.h.mat <= 0 {
                self.e.maxie3(1);
                self.e.timemat();
                return;
            }
        }
        // 730
        self.e.copym();
        self.e.maxie3(1);
        self.e.timemat();
    }

    /// FILE3 statements 210-560: merge the File 2 points with the File 3
    /// background of one section and write it.
    fn merge(&mut self, index: i32, reacts: &[u8; 8], mtaddi: i32, n2: i32, okdiff: f64) {
        let izero = 0;
        let _ = izero;
        let ione = 1;
        let npoint = self.npoint;
        let npage = self.npage;
        let mut npt2 = npoint;
        let mut npt3 = n2;
        let mut left2 = npoint;
        let mut left3 = n2;
        let mut ipt23 = 0i32;
        let mut npt23 = 0i32;
        let mut kmplus = 0;
        let mut ipt2 = 1i32;
        let mut ipt3 = 1i32;
        let mut kpt2 = ipt2;
        let mut kpt3 = ipt3;
        if npoint > npage {
            self.iscr2.rewind();
        }
        if npt3 > npage {
            npt3 = npage;
        }
        self.pointi3(npt3);
        left3 -= npt3;
        let mut allzero = left3 <= 0;
        if allzero {
            for i in 1..=npt3 {
                if self.b[x_sig3(i)].abs() != 0.0 {
                    allzero = false;
                    break;
                }
            }
        }
        if allzero {
            npt23 = npoint;
            let mut t = L::new();
            Self::react_line(&mut t, reacts, mtaddi);
            t.i(npoint, 8).i(n2, 8).i(npt23, 10).s(" Background = 0 at ALL Energies - Ignored.").nl();
            self.e.both(&t);
            self.e.conto();
            let mut c = self.e.ld;
            c.n1 = ione;
            c.n2 = npt23;
            self.e.cardo(&mut c);
            self.e.terpo(&[npt23], &[2], 1);
            let h = self.e.h;
            self.e.maxie1(h.mat, h.mf, h.mt);
            ipt23 = 0;
            npt2 = 1;
            loop {
                // 230
                ipt2 = npt2 + self.npagm1;
                if ipt2 > npoint {
                    ipt2 = npoint;
                }
                if npoint > npage {
                    self.iscr2_read();
                }
                let jpt2 = (ipt2 - npt2) + 1;
                for i in 1..=jpt2 {
                    ipt23 += 1;
                    if ipt23 > npage {
                        self.makeplus23(npage);
                        self.pointo23(npage);
                        let (a, b) = (self.b[x_etab23(npage)], self.b[x_sig23(npage)]);
                        self.e.maxie2(a, b);
                        ipt23 = 1;
                    }
                    // 240
                    self.b[x_etab23(ipt23)] = self.b[x_etab2(i)];
                    self.b[x_sig23(ipt23)] = self.b[x_sig2(index, i)];
                    npt2 += npage;
                }
                if npt2 > npoint {
                    break;
                }
            }
            self.makeplus23(ipt23);
            self.pointo23(ipt23);
            let (a, b) = (self.b[x_etab23(ipt23)], self.b[x_sig23(ipt23)]);
            self.e.maxie2(a, b);
            self.e.copys();
            return;
        }
        // 260
        let mut e3 = self.b[x_etab3(ipt3)];
        let mut xc3 = self.b[x_sig3(ipt3)];
        let mut e3lst = e3;
        let mut xc3lst = xc3;
        if npoint > npage {
            npt2 = npage;
            self.iscr2_read();
        }
        // 270
        left2 -= npt2;
        let mut e2 = self.b[x_etab2(1)];
        let mut xc2 = self.b[x_sig2(index, 1)];
        let mut e2lst = e2;
        let mut xc2lst = xc2;
        let mut e23 = 0.0f64;
        let mut xc23 = 0.0f64;
        let mut lbl = 280;
        loop {
            match lbl {
                280 => {
                    if e2 == e3 {
                        lbl = 410;
                    } else if e2 > e3 {
                        lbl = if (e3 - e2).abs() <= okdiff * e3 { 400 } else { 370 };
                    } else {
                        lbl = if (e2 - e3).abs() <= okdiff * e2 { 410 } else { 300 };
                    }
                }
                300 => {
                    e23 = e2;
                    if kpt3 <= 1 {
                        xc23 = xc2;
                    } else if !(e3 > e3lst) {
                        xc23 = xc2 + xc3;
                    } else {
                        xc23 = xc2 + ((e3 - e2) * xc3lst + (e2 - e3lst) * xc3) / (e3 - e3lst);
                    }
                    // 330
                    e2lst = e2;
                    xc2lst = xc2;
                    ipt2 += 1;
                    kpt2 += 1;
                    if ipt2 <= npt2 {
                        e2 = self.b[x_etab2(ipt2)];
                        xc2 = self.b[x_sig2(index, ipt2)];
                        lbl = 490;
                        continue;
                    }
                    if left2 > 0 {
                        if npt2 > left2 {
                            npt2 = left2;
                        }
                        self.iscr2_read();
                        left2 -= npt2;
                        ipt2 = 1;
                        e2 = self.b[x_etab2(ipt2)];
                        xc2 = self.b[x_sig2(index, ipt2)];
                        lbl = 490;
                        continue;
                    }
                    if xc2 > 0.0 {
                        xc2 = 0.0;
                    } else {
                        e2 = e3;
                    }
                    lbl = 490;
                }
                370 => {
                    e23 = e3;
                    if kpt2 <= 1 {
                        xc23 = xc3;
                    } else if !(e2 > e2lst) {
                        xc23 = xc2 + xc3;
                    } else {
                        xc23 = xc3 + ((e2 - e3) * xc2lst + (e3 - e2lst) * xc2) / (e2 - e2lst);
                    }
                    lbl = 450;
                }
                400 => {
                    e2 = e3;
                    lbl = 410;
                }
                410 => {
                    e23 = e2;
                    xc23 = xc2 + xc3;
                    e2lst = e2;
                    xc2lst = xc2;
                    ipt2 += 1;
                    kpt2 += 1;
                    if ipt2 <= npt2 {
                        e2 = self.b[x_etab2(ipt2)];
                        xc2 = self.b[x_sig2(index, ipt2)];
                    } else if left2 > 0 {
                        if npt2 > left2 {
                            npt2 = left2;
                        }
                        self.iscr2_read();
                        left2 -= npt2;
                        ipt2 = 1;
                        e2 = self.b[x_etab2(ipt2)];
                        xc2 = self.b[x_sig2(index, ipt2)];
                    } else if xc2 > 0.0 {
                        xc2 = 0.0;
                    } else {
                        e2 = e3;
                    }
                    lbl = 450;
                }
                450 => {
                    e3lst = e3;
                    xc3lst = xc3;
                    ipt3 += 1;
                    kpt3 += 1;
                    if ipt3 <= npt3 {
                        e3 = self.b[x_etab3(ipt3)];
                        xc3 = self.b[x_sig3(ipt3)];
                    } else if left3 > 0 {
                        if npt3 > left3 {
                            npt3 = left3;
                        }
                        self.pointi3(npt3);
                        left3 -= npt3;
                        ipt3 = 1;
                        e3 = self.b[x_etab3(ipt3)];
                        xc3 = self.b[x_sig3(ipt3)];
                    } else if xc3 > 0.0 {
                        xc3 = 0.0;
                    } else {
                        e3 = e2;
                    }
                    lbl = 490;
                }
                _ => {
                    // 490
                    ipt23 += 1;
                    if ipt23 > npage {
                        if npt23 <= 0 && self.iuse23 > 0 {
                            self.iscr23.rewind();
                        }
                        npt23 += npage;
                        self.iscr23_write();
                        if self.monitr != 0 {
                            let (a, b) = (self.b[x_etab23(1)], self.b[x_etab23(npage)]);
                            self.monitor(npt23, a, b, false);
                        }
                        ipt23 = 1;
                    }
                    // 510
                    self.b[x_etab23(ipt23)] = e23;
                    self.b[x_sig23(ipt23)] = xc23;
                    if kmplus == 0 {
                        if xc23 != 0.0 {
                            kmplus = 1;
                        } else if ipt23 > 2 {
                            self.b[x_etab23(2)] = self.b[x_etab23(ipt23)];
                            self.b[x_sig23(2)] = self.b[x_sig23(ipt23)];
                            ipt23 = 2;
                        }
                    }
                    // 530
                    if ipt2 <= npt2 || left2 > 0 {
                        lbl = 280;
                        continue;
                    }
                    if xc2 == 0.0 {
                        e2 = e3;
                    }
                    if ipt3 <= npt3 || left3 > 0 {
                        lbl = 280;
                        continue;
                    }
                    break;
                }
            }
        }
        npt23 += ipt23;
        if npt23 > npage {
            self.iscr23_write();
            self.iscr23.endfile();
            self.iscr23.rewind();
            self.iuse23 = 1;
            if self.monitr != 0 {
                let (a, b) = (self.b[x_etab23(1)], self.b[x_etab23(ipt23)]);
                self.monitor(npt23, a, b, false);
            }
        }
        // 540
        let mut t = L::new();
        Self::react_line(&mut t, reacts, mtaddi);
        t.i(npoint, 8).i(n2, 8).i(npt23, 10).nl();
        self.e.both(&t);
        self.e.conto();
        let mut c = self.e.ld;
        c.n1 = ione;
        c.n2 = npt23;
        self.e.cardo(&mut c);
        self.e.terpo(&[npt23], &[2], 1);
        let h = self.e.h;
        self.e.maxie1(h.mat, h.mf, h.mt);
        let mut iptb = 1;
        loop {
            if npt23 > npage {
                self.iscr23_read();
            }
            ipt23 = iptb + self.npagm1;
            if ipt23 > npt23 {
                ipt23 = npt23;
            }
            let jpt23 = (ipt23 - iptb) + 1;
            self.makeplus23(jpt23);
            self.pointo23(jpt23);
            let (a, b) = (self.b[x_etab23(jpt23)], self.b[x_sig23(jpt23)]);
            self.e.maxie2(a, b);
            iptb += npage;
            if iptb > npt23 {
                break;
            }
        }
        self.e.copys();
    }

    /// CALL POINTI(ETAB3,SIG3,N)
    fn pointi3(&mut self, n: i32) {
        let k = n.max(0) as usize;
        let mut x = vec![0.0f64; k];
        let mut y = vec![0.0f64; k];
        self.e.pointi(&mut x, &mut y, n);
        self.b[x_etab3(1)..x_etab3(1) + k].copy_from_slice(&x);
        self.b[x_sig3(1)..x_sig3(1) + k].copy_from_slice(&y);
    }
}
