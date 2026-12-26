//! RECENT FILE2: worker threads that refine the energy intervals between
//! nodes ahead of the main program and keep every cross section they
//! compute (by energy). The main program runs the original FILE2 loop and
//! takes a worker's value only for exactly the same energy; SIGMA is a pure
//! function of the energy (no R-Matrix Limited section, whose threshold
//! flags keep state, is computed ahead), so the output cannot depend on the
//! threads or the timing.

use super::sigma::subint;
use super::sx::{SigErr, Sx};
use super::*;
use crate::prefetch::RunAhead;
use std::collections::HashMap;
use std::sync::Arc;

type Map = HashMap<u64, [f64; MAXNREACT + 1]>;

/// What a worker needs besides the parameters.
struct Ctx {
    node1: i32,
    enode: Vec<f64>,
    widnod: Vec<f64>,
    nreact: i32,
    mtreact: [i32; 12],
    ec: ErrorCom,
    maxer3: i32,
    ener3: Vec<f64>,
    er3: Vec<f64>,
    noerr: i32,
}

impl Recent {
    /// Start the workers for the nodes node1..=node2 of a range (None: one
    /// thread, or an R-Matrix Limited section).
    pub(crate) fn start_prefetch(&mut self, node1: i32, node2: i32) -> Option<RunAhead<Map>> {
        let nthr = crate::prefetch::threads();
        if nthr <= 1 || node2 < node1 {
            return None;
        }
        for i in 1..=self.nsect as usize {
            if self.mode[i].abs() == 7 {
                return None;
            }
        }
        let lo = (node1 - 1).max(0);
        let mut enode = vec![0.0f64; (node2 + 1) as usize];
        let mut widnod = vec![0.0f64; (node2 + 1) as usize];
        for k in lo..=node2 {
            enode[k as usize] = self.b[x_enode(k)];
            widnod[k as usize] = self.b[x_widnod(k)];
        }
        let ctx = Arc::new(Ctx {
            node1,
            enode,
            widnod,
            nreact: self.nreact,
            mtreact: self.mtreact,
            ec: self.ec,
            maxer3: self.maxer3,
            ener3: self.ener3.clone(),
            er3: self.er3.clone(),
            noerr: self.noerr,
        });
        // the modes as FILE2 has set them for this range
        let mut base = self.sx.clone();
        base.mode = self.mode.clone();
        let workers: Vec<(Sx, Arc<Ctx>)> = (0..nthr).map(|_| (base.clone(), ctx.clone())).collect();
        let n = (node2 - node1 + 1) as usize;
        Some(RunAhead::start(workers, 0, n, 4 * nthr, |w: &mut (Sx, Arc<Ctx>), p| {
            let (sx, c) = w;
            simulate(sx, c, c.node1 + p as i32).unwrap_or_default()
        }))
    }
}

/// FILE2 statements 60-250 for the interval of node knode: the energies
/// and cross sections the main program will ask for.
fn simulate(sx: &mut Sx, c: &Ctx, knode: i32) -> Option<Map> {
    let mut out: Map = HashMap::new();
    let es = subint(
        c.enode[(knode - 1) as usize],
        c.enode[knode as usize],
        c.widnod[(knode - 1) as usize],
        c.widnod[knode as usize],
    );
    let mut calc = |sx: &mut Sx, e: f64| -> Option<[f64; MAXNREACT + 1]> {
        if let Some(v) = out.get(&e.to_bits()) {
            return Some(*v);
        }
        let mut s = [0.0f64; MAXNREACT + 1];
        let mut no_rml = |_: f64, _: i32, _: &mut [f64; MAXNREACT + 1]| -> Result<(), SigErr> { Err(SigErr::Rml) };
        // the floating-point exceptions of this SIGMA go with its value
        // (in the unused element 0): the main program adds them when it
        // takes the value, as the Fortran would raise them there
        crate::prustpro::fio::fpe_clear();
        sx.sigma(e, &mut s, &mut no_rml).ok()?;
        s[0] = f64::from_bits(crate::prustpro::fio::fpe_flags() as u64);
        out.insert(e.to_bits(), s);
        Some(s)
    };
    let nsub = es.len() - 1;
    let mut ea = es[1];
    let mut sa = calc(sx, ea)?;
    let nreact = c.nreact;
    let mut miner2 = 2;
    // the save stack (ESAVE, SIGSAVE)
    let mut save: Vec<(f64, [f64; MAXNREACT + 1])> = Vec::new();
    for isub in 2..=nsub {
        let mut eb = es[isub];
        let mut sb = calc(sx, eb)?;
        if c.noerr > 0 {
            ea = eb;
            sa = sb;
            continue;
        }
        let mut emid = 0.0f64;
        let mut sm = [0.0f64; MAXNREACT + 1];
        let mut lbl = 90;
        loop {
            match lbl {
                90 => {
                    emid = 0.5 * (ea + eb);
                    incore10(&mut emid);
                    if emid <= ea || emid >= eb {
                        lbl = 140;
                        continue;
                    }
                    sm = calc(sx, emid)?;
                    lbl = 100;
                }
                100 => {
                    let errxc3 = if c.maxer3 > 1 {
                        errok2_val(emid, &c.ener3, &c.er3, c.maxer3, &mut miner2)
                    } else {
                        c.ec.errxc3
                    };
                    let de = eb - ea;
                    let wta = (eb - emid) / de;
                    let wtb = (emid - ea) / de;
                    if converged(c, nreact, &sa, &sb, &sm, wta, wtb, errxc3) {
                        lbl = 140;
                        continue;
                    }
                    // 120
                    if save.len() < MAXSAVE {
                        save.push((eb, sb));
                    } else {
                        *save.last_mut().unwrap() = (eb, sb);
                    }
                    eb = emid;
                    sb = sm;
                    lbl = 90;
                }
                _ => {
                    // 140 / 210
                    ea = eb;
                    sa = sb;
                    if save.is_empty() {
                        break;
                    }
                    if save.len() == 1 {
                        let (e, s) = save.pop().unwrap();
                        eb = e;
                        sb = s;
                        lbl = 90;
                        continue;
                    }
                    let (e2, s2) = save.pop().unwrap();
                    let (e1, s1) = save.pop().unwrap();
                    eb = e1;
                    sb = s1;
                    emid = e2;
                    sm = s2;
                    if emid <= ea || emid >= eb {
                        lbl = 140;
                        continue;
                    }
                    lbl = 100;
                }
            }
        }
    }
    let _ = sa;
    Some(out)
}

/// FILE2 statements 100-110: true when the midpoint is converged.
#[allow(clippy::too_many_arguments)]
fn converged(c: &Ctx, nreact: i32, sa: &[f64], sb: &[f64], sm: &[f64], wta: f64, wtb: f64, errxc3: f64) -> bool {
    let ec = &c.ec;
    for ir in 1..=nreact as usize {
        let mtnow = c.mtreact[ir];
        let (siga, sigb, sigm) = (sa[ir], sb[ir], sm[ir]);
        let siglin = wta * siga + wtb * sigb;
        if siga < 0.0 || sigb < 0.0 {
            continue;
        }
        if sigm <= 1.0e-10 {
            continue;
        }
        if mtnow > 102 {
            if sigm <= 1.0e-5 {
                continue;
            }
            if (sigm - siglin).abs() <= (ec.ersoft * sigm).abs() {
                continue;
            }
            return false;
        }
        if (sigm > siga && sigm > sigb) || (sigm < siga && sigm < sigb) {
            if (sigm - siglin).abs() <= (ec.erminmax * sigm).abs() {
                continue;
            }
            return false;
        }
        if siga > 0.0 && sigb > 0.0 && (siga > 1.1 * sigb || sigb > 1.1 * siga) {
            return false;
        }
        if mtnow == 2 {
            if (sigm - siglin).abs() <= (ec.ermt2 * sigm).abs() {
                continue;
            }
            return false;
        }
        if mtnow == 18 || mtnow == 102 {
            if (sigm - siglin).abs() <= (ec.ermt102 * sigm).abs() {
                continue;
            }
            return false;
        }
        if (sigm - siglin).abs() > (errxc3 * sigm).abs() {
            return false;
        }
    }
    true
}
