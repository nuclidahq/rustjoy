//! RECENT: SIGMA as the main program calls it (through the values worker
//! threads computed ahead, then `Sx`), the radius and penetration helpers
//! the readers use, and the energy grid helpers (SUBINT, NOODLE).

use super::sx::{facphi, facts2, facts3, rho_at, Res, SigErr, Sx};
use super::times::{NTIMES, TIMES};
use super::*;
use std::collections::HashMap;

/// SAVEd values of NOODLE.
#[derive(Default)]
pub(crate) struct SigmaSave {
    addnod: i32,
}

impl Recent {
    pub(crate) fn facts2(&self, l: i32, rho2: f64) -> (f64, f64) {
        facts2(l, rho2)
    }
    pub(crate) fn facts3(&self, l: i32, rho2: f64) -> f64 {
        facts3(l, rho2)
    }
    #[allow(dead_code)]
    pub(crate) fn facphi(&self, l: i32, rhop: f64) -> f64 {
        facphi(l, rhop)
    }

    /// `SETRHO1`: the scattering radius at |Er| for section ksect.
    pub(crate) fn setrho1(&mut self, erabs: f64, ksect: i32) {
        let k = ksect as usize;
        match rho_at(erabs, k, &self.nrho, &self.inxrho, &self.erhotb, &self.rhotab, &self.nbtrho, &self.intrho) {
            Ok(v) => self.rhop1[k] = v,
            Err(err) => self.sig_error(err),
        }
        self.rhox2[k] = self.rhop1[k] * self.rhop1[k];
    }

    /// The copy of the parameters SIGMA uses (after READ2 and Answer1).
    pub(crate) fn build_sx(&mut self) {
        let n = self.nsect.max(0) as usize;
        let mut top = 0i32;
        for i in 1..=n {
            top = top.max(self.nhigh[i]);
        }
        let mut res = vec![Res::default(); top.max(0) as usize + 2];
        for jr in 1..=top {
            let r = &mut res[jr as usize];
            for k in 1..=12 {
                r.t[k as usize] = self.b[x_restab(k, jr)];
            }
            r.enres = self.b[x_enres(jr)];
            r.shift2 = self.b[x_shift2(jr)];
            r.resj = self.b[x_resjtab(jr)];
        }
        self.sx = Sx {
            pi2: self.pi2,
            nreact: self.nreact,
            nsect: self.nsect,
            mode: self.mode.clone(),
            nlow: self.nlow.clone(),
            nhigh: self.nhigh.clone(),
            lvalue: self.lvalue.clone(),
            rhox2: self.rhox2.clone(),
            rhop1: self.rhop1.clone(),
            beta: self.beta.clone(),
            potl: self.potl.clone(),
            addl: self.addl.clone(),
            lrxtab: self.lrxtab.clone(),
            qvalue: self.qvalue.clone(),
            lfwl: self.lfwl.clone(),
            gjtab: self.gjtab.clone(),
            excite: self.excite.clone(),
            naptab: self.naptab.clone(),
            nrho: self.nrho.clone(),
            numrho: self.numrho,
            inxrho: self.inxrho.clone(),
            erhotb: self.erhotb.clone(),
            rhotab: self.rhotab.clone(),
            nbtrho: self.nbtrho.clone(),
            intrho: self.intrho.clone(),
            res,
            ..Default::default()
        };
        let mut packs = vec![None; n + 2];
        let mut fis = vec![None; n + 2];
        for i in 1..=n {
            if self.mode[i].abs() != 3 {
                continue;
            }
            let (low, lhi) = (self.nlow[i], self.nhigh[i]);
            if self.lfwl[i] == 0 {
                packs[i] = Some(std::sync::Arc::new(super::sx::RmPack::build(&self.sx.res, low, lhi)));
            } else {
                fis[i] = Some(std::sync::Arc::new(super::sx::RmFisPack::build(&self.sx.res, low, lhi)));
            }
        }
        self.sx.rmpack = packs;
        self.sx.rmfis = fis;
        self.pfmap = HashMap::new();
    }

    /// `SIGMA`: the resonance cross sections at energy e.
    pub(crate) fn sigma(&mut self, e: f64, signow: &mut [f64; MAXNREACT + 1]) {
        crate::cancel::check();
        if let Some(v) = self.pfmap.get(&e.to_bits()) {
            let n = self.nreact as usize;
            signow[1..=n].copy_from_slice(&v[1..=n]);
            let f = v[0].to_bits() as u32;
            if f != 0 {
                crate::prustpro::fio::record_worker_fpe(f);
            }
            return;
        }
        let mut sx = std::mem::take(&mut self.sx);
        let r = {
            let me = &mut *self;
            let mut rml = |e: f64, isect: i32, s: &mut [f64; MAXNREACT + 1]| -> Result<(), SigErr> {
                me.rml_section(e, isect, s);
                Ok(())
            };
            sx.sigma(e, signow, &mut rml)
        };
        self.sx = sx;
        if let Err(err) = r {
            self.sig_error(err);
        }
    }

    /// SIGMA statement 70: an R-Matrix Limited section.
    fn rml_section(&mut self, e: f64, isect: i32, signow: &mut [f64; MAXNREACT + 1]) {
        let is = isect as usize;
        self.rm.npp = self.npptab[is];
        self.ngr1 = self.ngrtab[is][1];
        self.ngr2 = self.ngrtab[is][2];
        self.rm.low = self.nlow[is];
        self.rm.lhi = self.nhigh[is];
        self.sigrml(e);
        for j in 1..=self.nreact as usize {
            signow[j] = self.rm.rmlsigma[j];
            if self.nthres[j] <= 0 {
                if signow[j] < self.ec.xclow {
                    signow[j] = 0.0;
                } else {
                    self.nthres[j] = 1;
                }
            }
        }
    }

    /// Print a SIGMA error as the Fortran does and stop.
    pub(crate) fn sig_error(&mut self, err: SigErr) -> ! {
        let mut t = L::new();
        match err {
            SigErr::IllegalMode => {
                t.nl().nl().nl().s(" ERROR - Illegal Resonance Parameter Mode.").nl();
                t.s("         Execution Terminated.").nl().nl().nl().nl();
                self.e.lst(&t);
                self.e.tty(&t);
            }
            SigErr::Grm => {
                t.nl().nl().nl().s(" ERROR - General R-Matrix Formalism has NOT yet been Implemented").nl();
                t.s("         Execution Terminated").nl().nl().nl().nl();
                self.e.both(&t);
            }
            SigErr::Urs => {
                t.nl().nl().nl().s(" ERROR - Unresolved Parameter Interpolation has not yet been imlemented.").nl();
                t.s("         Execution Terminated").nl();
                self.e.both(&t);
            }
            SigErr::RhoCode(intx) => {
                t.nl().nl().nl().s(" ERROR - Interpolating Scattering Radius.").nl();
                t.s("         Illegal Interpolation Code =").i(intx, 5).s(" (MUST be 1 to 5).").nl();
                t.s("         Correct Evaluated Data and Re-Run Program.").nl();
                self.e.both(&t);
            }
            SigErr::RhoZero(e1, e2) | SigErr::UpZero(e1, e2) => {
                let mut f = [[b' '; 11]; 2];
                out9(e1, &mut f[0]);
                out9(e2, &mut f[1]);
                let what =
                    if matches!(err, SigErr::RhoZero(..)) { "Scattering Radius" } else { "Unresolved Parameters" };
                t.nl().nl().nl().s(" ERROR - Interpolating ").s(what).s(".").nl();
                t.s("         Illegal Interpolation Over ZERO Length Interval.").nl();
                t.s("         E1,E2=").b(&f[0]).x(1).b(&f[1]).nl();
                if matches!(err, SigErr::RhoZero(..)) {
                    t.s("         Correct Evaluated Data and Rr-Run Program.").nl();
                } else {
                    t.s("         Correct Evaluated Data and Re-Run Program.").nl();
                }
                t.s("         Execution Terminated.").nl().nl().nl().nl();
                self.e.both(&t);
            }
            SigErr::RhoLog | SigErr::UpLog => {
                let what = if matches!(err, SigErr::RhoLog) { "Scattering Radius" } else { "Unresolved Parameters" };
                t.nl().nl().nl().s(" ERROR - Interpolating ").s(what).s(".").nl();
                if matches!(err, SigErr::RhoLog) {
                    t.s("         Illegal Log Energy Interpolation Using Negative Energy.").nl();
                } else {
                    t.s("         Illegal Log Energy Interpolation Using Negative Energy.").nl();
                }
                t.s("         Interpolation Code=");
                self.e.both(&t);
                // the first item of the list is a character: a run-time error
                crate::prustpro::endfio_sr::fatal(
                    "Fortran runtime error: Expected INTEGER for item 1 in formatted transfer, got CHARACTER",
                );
            }
            SigErr::UpCode(intx) => {
                t.nl().nl().nl().s(" ERROR - Interpolating Unresolved Parameters.").nl();
                t.s("         Illegal Interpolation Code =").i(intx, 5).s(" (MUST be 1 to 5).").nl();
                t.s("         Correct Evaluated Data and Re-Run Program.").nl();
                t.s("         Execution Terminated.").nl().nl().nl().nl();
                self.e.both(&t);
            }
            SigErr::Rml => {}
        }
        self.e.enderror();
    }

    /// `SUBINT`: the energies between two nodes (into ESUB, NSUB).
    pub(crate) fn subint(&mut self) {
        let v = subint(self.enodm, self.enodp, self.widm, self.widp);
        self.nsub = (v.len() - 1) as i32;
        if v.len() > self.esub.len() {
            self.esub.resize(v.len(), 0.0);
        }
        self.esub[..v.len()].copy_from_slice(&v);
    }

    /// `NOODLE`: add a node (energy with a width) to the ordered table.
    pub(crate) fn noodle(&mut self, eres: f64, wid: f64, elow: f64, ehigh: f64) {
        if eres < elow || eres > ehigh {
            return;
        }
        let maxres = MAXRES as i32;
        let mut go40 = self.nodes <= 0;
        if !go40 {
            let mut i = 1;
            let mut ins = 0;
            while i <= self.nodes {
                let en = self.b[x_enode(i)];
                if eres < en {
                    ins = i;
                    break;
                }
                if !(eres > en) {
                    self.b[x_widnod(i)] += wid;
                    return;
                }
                i += 1;
            }
            if ins == 0 {
                go40 = true;
            } else {
                // 20
                let mut nn = self.nodes + 1;
                if nn + self.sg.addnod > self.nednod {
                    self.nednod = nn + self.sg.addnod;
                }
                if nn > maxres {
                    self.noodle_full(eres, wid);
                    return;
                }
                for _j in ins..=self.nodes {
                    self.b[x_enode(nn)] = self.b[x_enode(nn - 1)];
                    self.b[x_widnod(nn)] = self.b[x_widnod(nn - 1)];
                    nn -= 1;
                }
                self.b[x_enode(ins)] = eres;
                self.b[x_widnod(ins)] = wid;
                self.nodes += 1;
                return;
            }
        }
        if go40 {
            self.nodes += 1;
            if self.nodes + self.sg.addnod > self.nednod {
                self.nednod = self.nodes + self.sg.addnod;
            }
            if self.nodes > maxres {
                self.noodle_full(eres, wid);
                return;
            }
            self.b[x_enode(self.nodes)] = eres;
            self.b[x_widnod(self.nodes)] = wid;
        }
    }

    fn noodle_full(&mut self, eres: f64, wid: f64) {
        if self.imedit != 2 {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - More than").i(MAXRES as i32, 5).s(" Nodes").nl();
            t.s("         Re-Run Program in Edit Mode to Determine Memory Requirements").nl();
            t.s("         Execution Terminated").nl().nl().nl().nl();
            self.e.both(&t);
            self.e.enderror();
        }
        self.sg.addnod += MAXRES as i32;
        self.nodes = 1;
        self.b[x_enode(self.nodes)] = eres;
        self.b[x_widnod(self.nodes)] = wid;
    }
}

/// `SUBINT`: the energies between two nodes; v[1..] are ESUB(1..NSUB).
pub(crate) fn subint(enodm: f64, enodp: f64, widm: f64, widp: f64) -> Vec<f64> {
    let dnode = 1.1f64;
    let nstep = 4i32;
    let nt = NTIMES as i32;
    let times = |i: i32| TIMES[i as usize];
    let mut es = Vec::with_capacity(64);
    es.push(0.0);
    let mut v = enodm;
    incore10(&mut v);
    es.push(v);
    let push = |es: &mut Vec<f64>, mut en: f64| {
        incore10(&mut en);
        if en > *es.last().unwrap() {
            es.push(en);
        }
    };
    'done: {
        if widm > 0.0 {
            // 70
            if !(widp > 0.0) {
                let mut ip = 1;
                while ip <= nt {
                    let ep = enodm + times(ip) * widm;
                    if ep >= enodp {
                        break 'done;
                    }
                    push(&mut es, ep);
                    ip += nstep;
                }
                break 'done;
            }
            // 80
            let mut ip = 1;
            let mut ep = enodm + widm * times(ip);
            let mut im = nt;
            let mut em = 0.0;
            let mut found = false;
            while im >= 0 {
                em = enodp - widp * times(im);
                if em > enodm {
                    found = true;
                    break;
                }
                im -= nstep;
            }
            if !found {
                break 'done;
            }
            loop {
                // 90
                let en;
                if ep < em {
                    en = ep;
                    ip += nstep;
                    ep = if ip <= nt { enodm + widm * times(ip) } else { enodp + enodp };
                } else if em < ep {
                    en = em;
                    im -= nstep;
                    if im <= 0 {
                        break 'done;
                    }
                    em = enodp - widp * times(im);
                } else {
                    im -= nstep;
                    if im <= 0 {
                        break 'done;
                    }
                    em = enodp - widp * times(im);
                    en = ep;
                    ip += nstep;
                    ep = if ip <= nt { enodm + widm * times(ip) } else { enodp + enodp };
                }
                push(&mut es, en);
            }
        }
        if !(widp > 0.0) {
            // 50
            if enodp > 1.0e-1 {
                break 'done;
            }
            let mut ep = enodm * dnode;
            while !(ep >= enodp) {
                push(&mut es, ep);
                ep = ep * dnode;
            }
            break 'done;
        }
        let mut ep = enodm * dnode;
        let mut im = nt;
        let mut em = 0.0;
        let mut found = false;
        while im >= 0 {
            em = enodp - widp * times(im);
            if em > enodm {
                found = true;
                break;
            }
            im -= nstep;
        }
        if !found {
            break 'done;
        }
        loop {
            // 10
            let en;
            if ep < em {
                en = ep;
                ep = ep * dnode;
            } else if em < ep {
                en = em;
                im -= nstep;
                if im < 0 {
                    break 'done;
                }
                em = enodp - widp * times(im);
            } else {
                im -= nstep;
                if im < 0 {
                    break 'done;
                }
                em = enodp - widp * times(im);
                en = ep;
                ep = ep * dnode;
            }
            push(&mut es, en);
        }
    }
    // 130
    if enodp > *es.last().unwrap() {
        let mut v = enodp;
        incore10(&mut v);
        es.push(v);
    }
    es
}
