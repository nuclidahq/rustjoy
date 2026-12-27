//! Builders for the unit tests of the flow API: small fake tapes made in
//! memory, a hand-made [`State`], and fake operations. No ENDF file is read and
//! no NJOY module runs.

use std::collections::BTreeSet;

use crate::deck::Options;
use crate::tape::{Mode, Tape};

use super::data::{AnyData, Evaluation, Pointwise};
use super::format::DataKind;
use super::header::MaterialKind;
use super::operation::{pipe, Failure, Process, State};

/// A fake material: its MAT, ZA, NSUB, temperatures (one block each) and
/// the sections (MF, MT) of each block after MF1/MT451.
#[derive(Clone, Debug)]
pub(crate) struct Fake {
    pub mat: i32,
    pub za: f64,
    pub nsub: i32,
    pub temperatures: Vec<f64>,
    pub sections: Vec<(i32, i32)>,
}

impl Fake {
    /// H-2 (MAT 128), neutron data at 0 K with MF3/MT1 and MF3/MT2.
    pub fn h2() -> Fake {
        Fake { mat: 128, za: 1002.0, nsub: 10, temperatures: vec![0.0], sections: vec![(3, 1), (3, 2)] }
    }

    pub fn mat(mut self, mat: i32, za: f64) -> Fake {
        self.mat = mat;
        self.za = za;
        self
    }

    pub fn nsub(mut self, nsub: i32) -> Fake {
        self.nsub = nsub;
        self
    }

    pub fn temperatures(mut self, ts: &[f64]) -> Fake {
        self.temperatures = ts.to_vec();
        self
    }

    pub fn sections(mut self, s: &[(i32, i32)]) -> Fake {
        self.sections = s.to_vec();
        self
    }

    /// The lines of the blocks of the material (no tape label and no tape
    /// end).
    fn lines(&self) -> Vec<String> {
        let mut out = Vec::new();
        for &t in &self.temperatures {
            let head = [
                [f(self.za), f(2.0 * self.za / 1000.0), i(0), i(0), i(0), i(0)],
                [f(0.0), f(0.0), i(0), i(0), i(0), i(6)],
                [f(1.0), f(2.0e7), i(0), i(0), i(self.nsub), i(8)],
                [f(t), f(0.0), i(0), i(0), i(0), i(0)],
            ];
            for (n, h) in head.iter().enumerate() {
                out.push(line(h, self.mat, 1, 451, n as i32 + 1));
            }
            out.push(line(&blank(), self.mat, 1, 0, 99999));
            out.push(line(&blank(), self.mat, 0, 0, 0));
            for &(mf, mt) in &self.sections {
                out.push(line(&[f(self.za), f(1.0), i(0), i(0), i(0), i(0)], self.mat, mf, mt, 1));
                out.push(line(&blank(), self.mat, mf, 0, 99999));
            }
            out.push(line(&blank(), 0, 0, 0, 0));
        }
        out
    }

    /// The text tape of this material alone.
    pub fn tape(&self) -> Tape {
        tape_of(std::slice::from_ref(self))
    }

    pub fn evaluation(&self) -> Evaluation {
        Evaluation::from_tape(self.tape()).unwrap()
    }

    pub fn pointwise(&self) -> Pointwise {
        Pointwise::from_tape(self.tape()).unwrap()
    }
}

/// One text tape with the materials, in order.
pub(crate) fn tape_of(materials: &[Fake]) -> Tape {
    let mut lines = vec![format!("{:<66}{:>4}{:>2}{:>3}{:>5}", " fake tape", 1, 0, 0, 0)];
    for m in materials {
        lines.extend(m.lines());
    }
    lines.push(line(&blank(), -1, 0, 0, 0));
    let mut text = lines.join("\n");
    text.push('\n');
    Tape::from_bytes(Mode::Text, text.as_bytes())
}

fn f(x: f64) -> String {
    format!("{:>11}", format!("{:.5E}", x))
}

fn i(n: i32) -> String {
    format!("{:>11}", n)
}

fn blank() -> [String; 6] {
    [f(0.0), f(0.0), i(0), i(0), i(0), i(0)]
}

fn line(fields: &[String; 6], mat: i32, mf: i32, mt: i32, ns: i32) -> String {
    format!("{}{:>4}{:>2}{:>3}{:>5}", fields.concat(), mat, mf, mt, ns)
}

/// A state by hand: pointwise neutron data of MAT 128 with its evaluation,
/// at `temperatures`, with `sections` and the operations `done`.
pub(crate) fn state(temperatures: &[f64], sections: &[(i32, i32)], done: &[&str]) -> State {
    State {
        kind: DataKind::Pointwise,
        material: MaterialKind::Neutron,
        mat: 128,
        temperatures: temperatures.to_vec(),
        sections: sections.iter().copied().collect::<BTreeSet<_>>(),
        done: done.iter().map(|s| s.to_string()).collect(),
        has_evaluation: true,
        has_pointwise: false,
    }
}

/// A fake pointwise operation: it gives its input, or `fail` as an error. Its
/// check gives `warning`, if set, and refuses data that has `refuse` in
/// its done operations.
#[derive(Debug, Default, Clone)]
pub(crate) struct Same {
    pub name: &'static str,
    pub warning: Option<&'static str>,
    pub fail: Option<&'static str>,
    pub refuse: Option<&'static str>,
    pub invalid: Option<&'static str>,
}

impl Same {
    pub fn named(name: &'static str) -> Same {
        Same { name, ..Default::default() }
    }
}

impl Process for Same {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        self.name
    }
    fn validate(&self) -> std::result::Result<(), String> {
        self.invalid.map_or(Ok(()), |m| Err(m.to_string()))
    }
    fn check_state(&self, state: &mut State) -> std::result::Result<Vec<String>, String> {
        if let Some(r) = self.refuse {
            if state.was_done(r) {
                return Err(format!("{} after {}", self.name, r));
            }
        }
        Ok(self.warning.iter().map(|w| w.to_string()).collect())
    }
    fn apply(&self, input: &Pointwise, _options: &Options) -> std::result::Result<Pointwise, Failure> {
        match self.fail {
            Some(m) => Err(Failure::Data(m.to_string())),
            None => Ok(input.clone()),
        }
    }
}

pipe!(Same);

/// The input as any data.
pub(crate) fn any(p: &Pointwise) -> AnyData {
    AnyData::Pointwise(p.clone())
}
