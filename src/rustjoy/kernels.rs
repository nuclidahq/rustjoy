//! Unit tests of the small numeric routines against NJOY2016: each routine is
//! called with many inputs, and all bits of its results must be those of the
//! Fortran routine. This takes milliseconds and needs no tapes, and it says
//! which routine is wrong.
//!
//! The results of the Fortran are in `kernels.txt`: the name, the number of
//! input sets, and one number from all results. `tools/kernels.sh` makes it
//! with the program `tools/kernels.f90`, which has the same generator of
//! inputs. The tests are in the modules, because most routines are private.

/// The numbers that both programs start from.
const STATE: u64 = 20160101;
const HASH: u64 = 1469598103934665603;

/// The inputs for a routine.
pub(crate) struct Inputs(u64);

impl Inputs {
    /// A number from 0 to 1 (not 1).
    fn unit(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 * 2f64.powi(-53)
    }
    /// A number from a to b.
    pub fn flat(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.unit()
    }
    /// An integer from i to j.
    pub fn pick(&mut self, i: i32, j: i32) -> i32 {
        i + (self.unit() * (j - i + 1) as f64) as i32
    }
    /// One of these integers.
    pub fn one_of(&mut self, v: [i32; 4]) -> i32 {
        v[self.pick(1, 4) as usize - 1]
    }
    /// A number with a power of 2 from i to j.
    pub fn mag(&mut self, i: i32, j: i32) -> f64 {
        let k = self.pick(i, j);
        (1.0 + self.unit()) * 2f64.powi(k)
    }
}

/// All bits of the results of a routine, in one number.
pub(crate) struct Results(u64);

impl Results {
    pub fn put(&mut self, x: f64) {
        self.0 = (self.0 ^ x.to_bits()).wrapping_mul(1099511628211);
        self.0 ^= self.0 >> 29;
    }
    pub fn puts(&mut self, x: &[f64]) {
        x.iter().for_each(|x| self.put(*x));
    }
}

/// Call `f` for each set of inputs, and compare all results with those of the
/// Fortran routine `name`.
pub(crate) fn check(name: &str, mut f: impl FnMut(&mut Inputs, &mut Results)) {
    let mut line = include_str!("kernels.txt")
        .lines()
        .map(|l| l.split(' ').collect::<Vec<_>>())
        .find(|l| l[0] == name)
        .unwrap_or_else(|| panic!("{name} is not in kernels.txt"))
        .into_iter()
        .skip(1);
    let n: usize = line.next().unwrap().parse().unwrap();
    let (mut inputs, mut results) = (Inputs(STATE), Results(HASH));
    for _ in 0..n {
        f(&mut inputs, &mut results);
    }
    // (another C library can give another last bit)
    if cfg!(all(target_os = "linux", target_env = "gnu", target_arch = "x86_64", not(feature = "pure-libm"))) {
        assert_eq!(format!("{:016X}", results.0), line.next().unwrap(), "{name}: not the bits of NJOY2016");
    }
}

/// The nuclides and particles for the Kalbach parameter.
pub(crate) const TARGETS: [i32; 4] = [6012, 26056, 40090, 92238];
pub(crate) const PARTICLES: [i32; 4] = [1, 1001, 2004, 1002];
