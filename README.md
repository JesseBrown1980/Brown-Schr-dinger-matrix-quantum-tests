# Brown–Schrödinger matrix quantum tests

Dedicated research repository for discrete-frame quantum wave functions, ternary three-box systems, freeze/swap/replay, and gauge-invariant lattice experiments.

## Research boundary

The finite matrix universe and the three-box interpretation are hypotheses to test. The first experiments reproduce standard finite-dimensional quantum mechanics. Shared classical coordinates do not establish entanglement; a local operation cannot signal instantly to a distant subsystem. The gauge experiment is an Abelian Z3 open strip, not the non-Abelian S3 or SU(2) Yang–Mills Hamiltonian or a continuum mass-gap proof.

## Experiments

- 01: three qutrits, 27-dimensional Hilbert space, exact rational complex frames. Eleven branches, 99 frames, 729 unitary inner-product checks, complete nonzero amplitudes and frozen receipts.
- 02: three plaquettes on an open Z3 strip, eight vertices and ten links. Exhaustive Gauss-law enumeration of 59,049 flux assignments yields 27 physical states. Exact rational unitary electric/magnetic split update, four replay branches and 20 frames; full 540 amplitudes. The swap acts on the reduced plaquette-flux registers, not a demonstrated spatially local operation on arbitrary link subsystems.

## Reproduce

Run from the repository root with Python 3:

```sh
cd research/three-box
sha256sum -c SHA256SUMS
python3 -I -X utf8 three_boxes_exact.py > /tmp/three_boxes_receipt.txt
cmp /tmp/three_boxes_receipt.txt three_boxes_receipt.txt
python3 -I -X utf8 three_box_gauge.py > /tmp/three_box_gauge_receipt.txt
cmp /tmp/three_box_gauge_receipt.txt three_box_gauge_receipt.txt
sha256sum -c SHA256SUMS
```

Integer-only arithmetic; no floating point in the verification programs. Original artifacts are preserved, not silently rewritten. Hosted acceptance is pending until the Actions run reports success.

## Next objectives

Derive a non-Abelian finite gauge Hamiltonian, explicitly construct its physical basis, prepare gauge-invariant localized Wilson excitations, compare independent versus entangled states and preserve full complex amplitudes. Establish locality tests against matched controls and distinguish Euclidean transfer from real-time evolution. Rust 1.81 native verifier and independent review remain outstanding.

## Related research

[Finite Yang–Mills repository](https://github.com/JesseBrown1980/Finite-universe-Yang-mills-existence-and-mass-gap-using-HEB-C) · [Discrete-frame spectral bridge PR #364](https://github.com/JesseBrown1980/Finite-universe-Yang-mills-existence-and-mass-gap-using-HEB-C/pull/364) · [4D continuum research](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof).

The original archive was first preserved on the finite repository branch research/three-box-gauge-replay. This repository is now the dedicated experimental home.
