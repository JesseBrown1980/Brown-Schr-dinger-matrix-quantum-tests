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

Integer-only arithmetic; no floating point in the verification programs. Original artifacts are preserved, not silently rewritten. Both experiments were replayed locally, with all four regenerated receipt/amplitude files matching byte for byte. All six migrated source/result Git blob hashes match the original archive. Initial hosted acceptance PASS: https://github.com/JesseBrown1980/Brown-Schr-dinger-matrix-quantum-tests/actions/runs/49568054260.

## Next objectives

Derive a non-Abelian finite gauge Hamiltonian, explicitly construct its physical basis, prepare gauge-invariant localized Wilson excitations, compare independent versus entangled states and preserve full complex amplitudes. Establish locality tests against matched controls and distinguish Euclidean transfer from real-time evolution. Rust 1.81 native verifier and independent review remain outstanding.

## Related research

[Finite Yang–Mills repository](https://github.com/JesseBrown1980/Finite-universe-Yang-mills-existence-and-mass-gap-using-HEB-C) · [Discrete-frame spectral bridge PR #364](https://github.com/JesseBrown1980/Finite-universe-Yang-mills-existence-and-mass-gap-using-HEB-C/pull/364) · [4D continuum research](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof).

The original archive was first preserved on the finite repository branch research/three-box-gauge-replay. This repository is now the dedicated experimental home.

## Initial gauge replay results

The complete reduced state of register A is unchanged at the B/C swap. The far register's nonzero-flux probability is identical for localized-A and all-zero flux controls at frames 0, 1 and 2, and differs at frame 3 (rounded values 0.11610774 versus 0.16857628). Magnetic gates themselves generate nonzero flux even without the initial A excitation, so this matched difference is the relevant diagnostic, not raw occupation. This is not a general causal-speed bound. All-zero electric flux is an initial basis state, not a certified Hamiltonian ground state. At replay frame 4, the swapped branch has A–C maximally entangled reference fidelity 0.36497925, above the 1/3 separability threshold for the reduced-register tensor product. This does not certify entanglement between arbitrary spatial gauge subregions.

## 03 — Sliding digital mirror (December 15, 2026)

[Executable](research/three-box/digital_mirror.py) · [exact replay workflow](.github/workflows/digital-mirror.yml). The original 13-stage Z3 split frame (10 electric-link phases and three magnetic-plaquette gates) is reproduced on every physical basis vector. At cut k=0..13, insert a local register flux reversal q -> -q mod 3 or a phase reflection diag(1,-1,-1) on A, B or C and complete the original suffix. The reflected state remains in the physical Gauss-law sector. This is a programmable quantum intervention in an existing frame, not an optical propagation simulation or a measurement of a hidden classical trajectory.

Local exact replay: 9,477 gate inner-product checks, 351 inverse basis checks, 28 prefix echo checks, 168 mirror branches, 77 changed final quantum rays, 4,536 recorded final amplitudes. All mirrors preserve the complete reduced density of the complementary two registers at insertion and preserve norm; applying the same mirror twice gives the original state. No change in C's nonzero-flux probability at the end of the intercepted frame for these particular inputs. For localized A with a phase mirror on B, cuts 0..11 give fidelity 1; cuts 12..13 give 841/2025, with unchanged C occupation 8/45. Fidelity is squared overlap, not entanglement or transmission. Full prefix inversion is a separate echo control; the mirror alone is not a time reversal.

Local receipt SHA256 c792064d990fc5c0b615f4a1e2c188454c3a38edc66d57f058ef3f428943e640; amplitude SHA256 d7ff227bd0aa4aa2963b161ce73cddffde62d1b4c9dc238cd51836852b3cfea1. Hosted replay pending. Future tests: multi-frame delayed interference, separated register controls and non-Abelian physical embedding. No new mass-gap or superluminal claim.

## 04 — Six-class quantum freeze/exchange/resume (December 15, 2026)

[Exact replay and research boundary](research/six-class/README.md) · [source](research/six-class/freeze_swap.py). A chosen seven-mode single-excitation circuit uses the rounded Gaussian reference matrix from 4D PR245 to parameterize 19 reversible pair gates. Five frames, three freeze cuts, fifteen pair swaps plus one double swap, two initial states: all 96 branches preserve norm, untouched reduced density at insertion, passive relabel covariance and inverse echo. All 96 active final rays and source occupations differ from their matched uninterrupted controls. Swapping classes 2 and 4 (zero direct Gaussian source covariances) can change the resumed source occupation through the chosen indirect interactions. Local integer PASS; full amplitude and result checksums pinned. Hosted acceptance pending. This is not derived Yang–Mills time evolution or evidence of spatial signalling.

## 05 — Physical continuous SU(2) freeze and replay (December 15, 2026)

[Derivation and results](research/physical-su2/README.md) · [source](research/physical-su2/su2_physical_replay.py). Inherits the finite Yang–Mills full two-plaquette interacting Hamiltonian and continuous Haar moments. Four physical real-time branches at tau=1/64 + 1/64 with certified full-operator Taylor error <=8271/10^12. Exchange symmetry leaves the initial symmetric evolution unchanged; gauge-invariant rank-one phase reflection suppresses its targeted normalized trace-channel projection probability by >99.94% versus control. No Galerkin dynamics, spatial locality claim, six-class physical embedding or continuum proof. Local integer replay PASS; hosted and independent review pending.

## 06 — Six-class continuous SU(2) fixed-graph embedding (December 15, 2026)

[Exact derivation, limitations and replay](research/physical-six/README.md). Original radius-one shell loops embedded on an open four-spatial-dimensional graph (625 vertices, 2000 links, 2400 plaquettes). Exact Haar moment and center-character checks yield the eight-vector first and second Hamiltonian forms and strictly positive full-operator leakage Gram. Shared-edge residual channels link classes 1–2, 3–4 and 5–6. Equal-size class swaps preserve the compressed Hamiltonian but have exact full commutator norm squared 4798 on normalized input; the eight-vector span is not closed. Local integer PASS, hosted and independent review pending. This is not the reconstructed 3+1D Wilson transfer or a continuum result.

## 07 — Six-class timed physical replay (December 15, 2026)

[Proof and replay](research/physical-six/TIMED-REPLAY.md). PR4 merged after 3/3 hosted checks. For the same open four-spatial-dimensional SU(2) graph, 60 rigorous short-time residual-projection probability bounds across four equal-size swaps, three time scales and five cuts. Midpoint swap suppresses the selected normalized leakage-difference channel by >99.9% relative to endpoint intervention, using full-operator Taylor error <=480800 tau^2. No finite-dimensional closure assumed. Local integer PASS; hosted and independent review pending. Not a complete state replay, a spatial locality result or continuum proof.

## 07 — Six-class timed replay and Matrix Essentials bridge

[Derivation and exact bounds](research/physical-six/MATRIX-LAW-BRIDGE.md): accepted embedding PR4 (3/3). Local integer replay certifies 60 finite-time residual-channel probability enclosures and 36 projected triadic-jump defects. The full fixed-operator power-of-three identity is valid, but projection and cubing do not commute; the exact eight-direction leakage eigenvalues are 2375,2399 (sixfold),2424. No full evolution acceleration or exact finite closure asserted. Hosted and independent review pending.

## 08 — Residual-aware triadic jump

[Derivation and replay](research/physical-six/RESIDUAL-JUMP.md). PR5 merged after 5/5 hosted checks. Extend eight original directions by eight independent Hamiltonian residuals, derive the full third moment, and construct a metric-self-adjoint 16-vector compression. All 192 first-three moment entries and six direct-versus-cubing matrix comparisons pass locally. At 3,9,27 frames of duration 2^-22 the full-operator projected error bound is fourth order in total time; 24 comparisons certify that the naive eight-vector evolution error exceeds the residual-aware error bound by at least 11899-fold. Not full-state closure, measured speedup or continuum proof. Hosted and independent review pending.

## 09 — Physical residual hierarchy and single-intervention bounds

[Rank proof and error budgets](research/physical-six/RESIDUAL-HIERARCHY.md): PR6 accepted 6/6 and merged. On the same original 2400-plaquette graph, disjoint-loop center-character detectors certify full Krylov ranks 8,16,24,48 across three distinct detector banks. Exact compression matches moments through degrees 1,3,5,11 respectively. Projected amplitude bound C_p^2 t^(2p)/(2p)! extends to one retained-space intervention using the exact projected product identity. At fixed frame duration 2^-22, sufficient uninterrupted 10^-8 tolerance horizons are 11,189,555,2120 frames (excluding numerical evaluation error). Local integer PASS; 24/48 higher moment matrices and actual trajectories not assembled. Hosted and independent review pending. No continuum or speedup claim.

## 10 — Exact 24-direction physical residual compression

[Fourth and fifth moments, cube Haar control and replay](research/physical-six/FOURTH-FIFTH-MOMENTS.md): PR7 merged after 7/7 checks. On the original open four-spatial-dimensional graph, 6769 six-face candidate checks recover the 60 target-incident cube boundaries. Exact cube integral 1/16, four axis types, and 54 direct two-plaquette moment comparisons PASS. Assemble M0..M5 and the actual metric-self-adjoint 24-direction operator; 384 entries match through degree five. Forty projected amplitude comparisons at triadic frame counts 3..243 certify improvement over the 16-direction model; at 243 the error upper bound is 2.4447817005214052e-14 with ratio floor 215. Local integer PASS; hosted and independent review pending. 48-direction moments, full-state reconstruction, speedup and continuum remain open.
