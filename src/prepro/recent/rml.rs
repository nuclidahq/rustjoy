//! RECENT: R-Matrix Limited (LRF=7) parameters, from the SAMMY routines in
//! recent.f (RDRML, READPART, READRESP, ..., Fourch) and the same0/same1/
//! same2/same3, Answer1 and Answers glue.

use super::*;

/// The RML COMMON blocks (rmlcom.h and the others the RML code uses).
pub(crate) struct Rml {
    // /MRMLWCOM/
    pub(crate) npp: i32,
    // /rmlfinal/
    pub(crate) rmlsigma: [f64; 12],
    // /rmlcross/
    pub(crate) sigma: Vec<f64>,
}

impl Rml {
    pub(crate) fn new() -> Rml {
        Rml { npp: 0, rmlsigma: [0.0; 12], sigma: vec![0.0; 101] }
    }
}

impl Recent {
    /// `same0`
    pub(crate) fn same0(&mut self) {
        self.lrf7 = 0;
        self.imfissy = 0;
        self.kres_sum = 0;
        self.kgr_sum = 0;
        self.npp_sum = 0;
    }

    /// `Answer1`: the list of reactions to calculate.
    pub(crate) fn answer1(&mut self) {
        let mut lbl20 = false;
        if self.lrf7 <= 0 {
            self.mtreact[1] = 1;
            self.mtreact[2] = 2;
            self.mtreact[3] = 102;
            self.qreact[1] = 0.0;
            self.qreact[2] = 0.0;
            self.qreact[3] = 0.0;
            self.nreact = 3;
            if self.lfwsum > 0 {
                self.mtreact[4] = 18;
                self.qreact[4] = 0.0;
                self.nreact = 4;
            }
            lbl20 = true;
        }
        if !lbl20 {
            self.imfissy = 0;
            if self.lfwsum > 0 {
                self.imfissy = 1;
            }
            let mut nofiss = 0;
            for i in 1..=self.npp_sum as usize {
                if self.mtuse_sum[i] == 18 {
                    nofiss = 1;
                }
            }
            self.mtreact[1] = 1;
            self.mtreact[2] = 2;
            self.mtreact[3] = 102;
            self.qreact[1] = 0.0;
            self.qreact[2] = 0.0;
            self.qreact[3] = 0.0;
            self.nreact = 3;
            if nofiss != 0 {
                self.imfissy = 0;
            }
            if self.imfissy == 1 && nofiss == 0 {
                self.mtreact[4] = 18;
                self.qreact[4] = 0.0;
                self.nreact = 4;
            }
            if self.npp_sum > 2 {
                for i in 1..=self.npp_sum as usize {
                    if self.mtuse_sum[i] != 2 && self.mtuse_sum[i] != 102 {
                        self.nreact += 1;
                        let n = self.nreact as usize;
                        self.mtreact[n] = self.mtuse_sum[i];
                        self.qreact[n] = self.quse_sum[i];
                    }
                }
            }
        }
        // 20
        let mut t = L::new();
        t.s(&rule('=', 78)).nl().s(" Summary of Calculated MT #").nl().s(&rule('-', 78)).nl();
        let n = self.nreact.max(0) as usize;
        for (k, i) in (1..=n).enumerate() {
            t.i(self.mtreact[i], 5);
            if k % 10 == 9 {
                t.nl();
            }
        }
        if n == 0 || n % 10 != 0 {
            t.nl();
        }
        self.e.tty(&t);
        self.e.lst(&t);
    }

    /// `Answers`: the RECENT cross sections from the SAMMY ones.
    pub(crate) fn answers(&mut self) {
        let s = &self.rm.sigma;
        let mut out = [0.0f64; 12];
        out[1] = s[1] + s[2];
        out[2] = s[1];
        let npp = self.rm.npp;
        if npp <= 2 {
            out[3] = s[2];
            if self.imfissy == 1 {
                out[4] = 0.0;
            }
            self.rm.rmlsigma = out;
            return;
        }
        let mut subrml = 0.0f64;
        for i in 3..=npp as usize {
            subrml = subrml + s[i];
        }
        out[3] = s[2] - subrml;
        let mut kpp = 3usize;
        if self.imfissy == 1 {
            out[4] = 0.0;
            kpp = 4;
        }
        for i in 3..=npp as usize {
            kpp += 1;
            if kpp < 12 {
                out[kpp] = s[i];
            }
        }
        self.rm.rmlsigma = out;
    }

    /// `RDRML`: R-Matrix Limited parameters (not yet ported).
    pub(crate) fn rdrml(&mut self) {
        let mut t = L::new();
        t.nl().nl().nl().s(" ERROR - R-Matrix Limited (LRF=7) is not yet in this port.").nl();
        t.s("         Execution Terminated.").nl().nl().nl().nl();
        self.e.both(&t);
        self.e.enderror();
    }

    /// `SIGRML`
    pub(crate) fn sigrml(&mut self, _e: f64) {
        self.answers();
    }
}
