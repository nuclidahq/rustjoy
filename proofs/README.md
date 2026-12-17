# Formal Proofs for `rustjoy`

This directory contains formal verification artifacts for numerical physics
kernels in `rustjoy`. All proofs are checked statically and add **zero runtime
overhead** to normal builds (`cargo build --release`).

## `mathm::csevl` (Chebyshev series evaluation / Clenshaw's algorithm)

Three complementary layers verify [`csevl`](../src/rustjoy/mathm.rs) and
[`csevl2`](../src/rustjoy/mathm.rs) on the `ERFCS` table used by `erfc`:

| Layer | Tool | Artifact | Property proved |
| :--- | :--- | :--- | :--- |
| Rust safety & domain preconditions | **Kani** | `#[cfg(kani)] mod verification` in `src/rustjoy/mathm.rs` | `erfc_part` branch transforms always land in `[-1, 1]` with no NaN under IEEE-754 `f64` rounding; `csevl` never panics/overflows and stays finite; `csevl2` matches `csevl` bit-for-bit |
| IEEE-754 `f64` roundoff error bound | **Gappa** | [`proofs/csevl_erfc.gappa`](csevl_erfc.gappa) | For all binary64 `x ∈ [-1, 1]` at full `n = 12` (`nterf`), `csevl(x, &ERFCS, 12) ∈ [-0.1585, 0.1285]` and `|csevl_f64 - M| ≤ 9.0457e-17 < 2^-53.29` |
| Mathematical correctness over ℝ | **Lean 4** | [`proofs/Clenshaw.lean`](Clenshaw.lean) | Zero-dependency inductive proof that Clenshaw's recurrence (and the exact forward loop in `csevl`) computes `b0 - b2 = c_0 T_0(x) + 2 Σ_{k=1}^{n-1} c_k T_k(x)` |

### Reproducing the proofs

```bash
# 1. Kani (requires `cargo install --locked kani-verifier && cargo kani setup`)
cargo kani --lib \
  --harness verify_erfc_chebyshev_domain \
  --harness verify_csevl_erfc_safe_and_finite \
  --harness verify_csevl2_bit_exact

# 2. Gappa (e.g. `sudo apt-get install gappa`)
gappa proofs/csevl_erfc.gappa

# 3. Lean 4 (zero external dependencies; requires Lean 4 via elan)
lean proofs/Clenshaw.lean
```
