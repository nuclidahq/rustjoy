//! What is on a tape: its material blocks, read from the records without a
//! module run.
//!
//! A material block is one material at one temperature: from the first
//! record of a material to its MEND record. An ENDF tape has one block for
//! each material; a PENDF tape from BROADR has one block for each
//! temperature of a material (with the same MAT).

use crate::ffmt;
use crate::tape::{Mode, Tape};

/// The sublibrary of a material (NSUB of MF1/MT451).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MaterialKind {
    /// Incident neutron data (NSUB 10).
    Neutron,
    /// Photo-atomic data (NSUB 3).
    Photon,
    /// Thermal neutron scattering data (NSUB 12).
    ThermalScattering,
    /// Another sublibrary (its NSUB).
    Other(i32),
}

impl MaterialKind {
    fn from_nsub(nsub: i32) -> MaterialKind {
        match nsub {
            10 => MaterialKind::Neutron,
            3 => MaterialKind::Photon,
            12 => MaterialKind::ThermalScattering,
            n => MaterialKind::Other(n),
        }
    }

    /// A short name: `neutron`, `photon`, `thermal-scattering`, `nsub-N`.
    pub fn name(&self) -> String {
        match self {
            MaterialKind::Neutron => "neutron".into(),
            MaterialKind::Photon => "photon".into(),
            MaterialKind::ThermalScattering => "thermal-scattering".into(),
            MaterialKind::Other(n) => format!("nsub-{}", n),
        }
    }
}

/// One material block of a tape.
#[derive(Clone, Debug, PartialEq)]
pub struct Block {
    /// The MAT number.
    pub mat: i32,
    /// The ZA value (1000 Z + A).
    pub za: f64,
    /// The mass ratio to the neutron.
    pub awr: f64,
    /// The isomeric state number (LISO; 0 for the ground state).
    pub liso: i32,
    /// The sublibrary.
    pub kind: MaterialKind,
    /// The temperature in K (from MF1/MT451; 0 when not given).
    pub temperature: f64,
    /// The ENDF format version (4, 5 or 6), as BROADR finds it.
    pub version: i32,
    /// The sections (MF, MT), in the order of the tape.
    pub sections: Vec<(i32, i32)>,
}

impl Block {
    /// True if the block has the section (`mf`, `mt`).
    pub fn has(&self, mf: i32, mt: i32) -> bool {
        self.sections.contains(&(mf, mt))
    }
}

/// MAT, MF and MT of one record.
struct Rec {
    mat: i32,
    mf: i32,
    mt: i32,
}

fn int_field(line: &[u8], start: usize, w: usize) -> i32 {
    ffmt::read_i(&ffmt::fieldx(line, start, w)).unwrap_or(0)
}

fn binary_word(r: &[u8], i: usize) -> i32 {
    r.get(4 * i..4 * i + 4).map_or(0, |b| i32::from_le_bytes(b.try_into().unwrap()))
}

fn read_rec(mode: Mode, r: &[u8]) -> Rec {
    match mode {
        Mode::Text => Rec { mat: int_field(r, 66, 4), mf: int_field(r, 70, 2), mt: int_field(r, 72, 3) },
        Mode::Binary => Rec { mat: binary_word(r, 0), mf: binary_word(r, 1), mt: binary_word(r, 2) },
    }
}

/// The numbers of one record (6 in a text record). Only MF1/MT451 needs
/// them, so they are not read for the other records.
fn read_values(mode: Mode, r: &[u8]) -> Vec<f64> {
    match mode {
        Mode::Text => (0..6).map(|i| ffmt::read_f(&ffmt::fieldx(r, 11 * i, 11), 0).unwrap_or(0.0)).collect(),
        Mode::Binary => r
            .get(20..)
            .unwrap_or(&[])
            .chunks_exact(8)
            .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
            .collect(),
    }
}

/// The material blocks of a tape, in order. The first record (the tape
/// label) is left out.
pub fn blocks(tape: &Tape) -> Vec<Block> {
    let mut out: Vec<Block> = Vec::new();
    // the numbers of MF1/MT451 of the block that is open
    let mut head: Vec<f64> = Vec::new();
    let mut open = false;
    let finish = |b: &mut Block, head: &[f64]| {
        let v = |i: usize| head.get(i).copied().unwrap_or(0.0);
        b.za = v(0);
        b.awr = v(1);
        // as BROADR: N1 of the second record gives ENDF-4, N2 ENDF-6
        b.version = if v(10) != 0.0 {
            4
        } else if v(11) == 0.0 {
            5
        } else {
            6
        };
        match b.version {
            6 => {
                b.liso = v(9).round() as i32;
                b.kind = MaterialKind::from_nsub(v(16).round() as i32);
                b.temperature = v(18);
            }
            5 => b.temperature = v(12),
            _ => b.temperature = v(6),
        }
        if b.version < 6 {
            // No NSUB before ENDF-6: the files on the tape tell.
            let has = |mf: i32| b.sections.iter().any(|s| s.0 == mf);
            if !has(3) && has(23) {
                b.kind = MaterialKind::Photon;
            } else if !has(3) && has(7) {
                b.kind = MaterialKind::ThermalScattering;
            }
        }
    };
    let mut records = tape.cursor();
    records.next();
    while let Some(r) = records.next() {
        let rec = read_rec(tape.mode, r);
        if rec.mat <= 0 {
            // MEND, TEND (or a SEND/FEND, which keep the MAT)
            if rec.mat == 0 || rec.mat == -1 {
                if open {
                    let b = out.last_mut().unwrap();
                    finish(b, &head);
                }
                open = false;
            }
            continue;
        }
        if !open {
            open = true;
            head.clear();
            out.push(Block {
                mat: rec.mat,
                za: 0.0,
                awr: 0.0,
                liso: 0,
                kind: MaterialKind::Neutron,
                temperature: 0.0,
                version: 6,
                sections: Vec::new(),
            });
        }
        let b = out.last_mut().unwrap();
        if rec.mf > 0 && rec.mt > 0 && b.sections.last() != Some(&(rec.mf, rec.mt)) {
            b.sections.push((rec.mf, rec.mt));
        }
        if rec.mf == 1 && rec.mt == 451 && head.len() < 24 {
            head.extend(read_values(tape.mode, r).into_iter().take(24 - head.len()));
        }
    }
    if open {
        let b = out.last_mut().unwrap();
        finish(b, &head);
    }
    out
}

/// The MAT numbers of the blocks, without repeats, in order.
pub fn materials(blocks: &[Block]) -> Vec<i32> {
    let mut m: Vec<i32> = Vec::new();
    for b in blocks {
        if !m.contains(&b.mat) {
            m.push(b.mat);
        }
    }
    m
}

/// The bytes of a file are NJOY binary records if they start with a record
/// between two equal 4-byte length markers.
pub fn looks_binary(b: &[u8]) -> bool {
    if b.len() >= 8 {
        let n = i32::from_le_bytes([b[0], b[1], b[2], b[3]]);
        if n > 0 && (n as usize) + 8 <= b.len() && b[4 + n as usize..8 + n as usize] == b[..4] {
            return true;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow::testing::{tape_of, Fake};

    #[test]
    fn a_block_has_the_numbers_of_mf1_mt451() {
        let b = blocks(&Fake::h2().temperatures(&[296.0]).tape());
        assert_eq!(b.len(), 1);
        assert_eq!(b[0].mat, 128);
        assert_eq!(b[0].za, 1002.0);
        assert_eq!(b[0].temperature, 296.0);
        assert_eq!(b[0].version, 6);
        assert_eq!(b[0].kind, MaterialKind::Neutron);
    }

    #[test]
    fn the_sections_are_in_tape_order() {
        let b = blocks(&Fake::h2().sections(&[(3, 2), (3, 1), (6, 2)]).tape());
        assert_eq!(b[0].sections, vec![(1, 451), (3, 2), (3, 1), (6, 2)]);
        assert!(b[0].has(6, 2) && !b[0].has(6, 1));
    }

    #[test]
    fn each_temperature_is_a_block() {
        let b = blocks(&Fake::h2().temperatures(&[296.0, 600.0]).tape());
        assert_eq!(b.iter().map(|b| b.temperature).collect::<Vec<_>>(), vec![296.0, 600.0]);
        assert_eq!(materials(&b), vec![128]);
    }

    #[test]
    fn each_material_is_a_block() {
        let b = blocks(&tape_of(&[Fake::h2(), Fake::h2().mat(525, 5010.0)]));
        assert_eq!(materials(&b), vec![128, 525]);
    }

    #[test]
    fn nsub_gives_the_kind() {
        let kind = |nsub| blocks(&Fake::h2().nsub(nsub).tape())[0].kind;
        assert_eq!(kind(3), MaterialKind::Photon);
        assert_eq!(kind(12), MaterialKind::ThermalScattering);
        assert_eq!(kind(4), MaterialKind::Other(4));
        assert_eq!(MaterialKind::Other(4).name(), "nsub-4");
    }

    #[test]
    fn a_tape_with_only_a_label_has_no_block() {
        assert!(blocks(&tape_of(&[])).is_empty());
    }

    #[test]
    fn binary_is_a_record_between_two_equal_length_markers() {
        assert!(looks_binary(&[2, 0, 0, 0, 7, 7, 2, 0, 0, 0]));
        assert!(!looks_binary(&[2, 0, 0, 0, 7, 7, 3, 0, 0, 0]));
        assert!(!looks_binary(b" a text line\n"));
        assert!(!looks_binary(&[]));
    }
}
