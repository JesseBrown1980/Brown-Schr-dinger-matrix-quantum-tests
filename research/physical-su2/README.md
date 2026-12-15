# Physical two-plaquette SU(2) freeze and replay — 2026-12-15

## Inherited Hamiltonian, not a chosen covariance circuit
This bridges the finite Yang–Mills [two-plaquette trace-tail source](https://github.com/JesseBrown1980/Finite-universe-Yang-mills-existence-and-mass-gap-using-HEB-C/blob/257c5b65e2cfc8c704e4ad93ad69f45778e05124/native/ym/su2_two_plaquette_trace_tail.py), Git blob f5f5c6cf6b230506d5e38e6a103125b7579129d3, and its [full omitted-sector spectral enclosure](https://github.com/JesseBrown1980/Finite-universe-Yang-mills-existence-and-mass-gap-using-HEB-C/blob/main/docs/SU2-TWO-PLAQUETTE-EXACT-COUPLING-2026-12-14.md), into the Brown–Schrödinger freeze-and-play research. It inherits the continuous SU(2) fixed open two-plaquette graph, t=1 and shared-edge electric interaction. The inherited gap interval is (3.3537,3.3548) in the stated Hamiltonian units. This is not a continuum theorem.

On the physical gauge-invariant Hilbert space use trace polynomial coordinates x,y,z and the inherited continuous Haar inner product and exact Hamiltonian action. The constant polynomial 1, x and y are normalized, pairwise orthogonal physical vectors. The constant 1 is the electric-vacuum trial state, NOT the interacting ground state. Reimplement the inherited moments and action in explicit integer pairs and verify the algebra on 20 monomials of total degree <=3 (400 Hermiticity comparisons and 20 exchange-symmetry checks). The original operator self-adjointness and polynomial domain properties are inherited, not independently proved by these finite comparisons.

## Certified evolution without Galerkin truncation
Set tau=1/64 in inverse Hamiltonian units, U=exp(-i tau H), and T5=sum_(j=0)^5 (-i tau H)^j/j!. For each polynomial v in the domain of H^6, spectral calculus and the integral Taylor remainder for exp(-i s) on the real line give
 ||(U-T5)v|| <= tau^6 ||H^6 v||/6!.
Compute H powers by the original full polynomial action, including terms beyond the earlier 55-dimensional variational basis. No projected matrix exponential or assumption of exact finite-dimensional closure. The integer program evaluates the continuous Haar norm of H^6 v, rounding its square root upward at scale 2^64. The two-stage exact trajectory is U R U 1; the polynomial approximation is T5 R T5 1. Since U and R are unitary, its total state-norm error is at most the sum of the first step remainder at 1 and second step remainder at R T5 1. With error e and any rank-one normalized physical projection P, the probability error is <=(2+e)e. This certificate concerns the full operator on the fixed graph, not an exact finite frame realization of all real-time evolution.

## Interventions and controls
At tau, freeze and insert one of four unitaries: identity, exchange x and y, reflection I-2|x><x|, or I-2|y><y|. The exchange is a symmetry of the original Hamiltonian and fixes the initial constant state, so it leaves this entire exact evolution unchanged. Both reflections are gauge invariant rank-one channel operations. They are NOT established spatially local gates on separate link tensor factors. They may do work on the system; energy conservation through the intervention is not asserted.

All four polynomial replays preserve the frozen norm under the edit and achieve full two-step state-error upper bounds <=8271/10^12. The physical final projection probabilities onto normalized x and y are enclosed as follows, units 10^-12:
| Intervention | P_x | P_y |
|---|---|---|
| none | 974245241–974278323 | 974245241–974278323 |
| exchange | 974245241–974278323 | 974245241–974278323 |
| phase x | 520061–553067 | 974721169–974754175 |
| phase y | 974721169–974754175 | 520061–553067 |

The targeted projection probability after reflection is less than 0.057% of the control (greater than 99.94% suppression), certified by disjoint interval bounds. This is coherent interference after a chosen intervention, not decay of a mass eigenstate, a proof of spatial signal propagation, or the finite model's spectral gap itself. The untargeted channel is also slightly changed. This is a direct physical-operator counterpart of the earlier chosen seven-mode circuit; the six conditional Gaussian orbit classes have NOT yet been embedded into this two-plaquette Hilbert space. The 4D nonlinear cross-vector and mass gap remain open.

## Source and acceptance
Local integer Python execution PASS; Git source blob 1b1aa9c8ac5b4e342c357362e8fd4e4aec6dbf89 matches executed file. Source SHA256 dda9b0bf84e490098b8f9d75cb58b078007641261ed86cada14322b5d1cf5b36; receipt SHA256 5fad5b9aa1313977b548a2a7aa162c3590e04532c6282596769b06770ee706dd. Hosted replay, native Rust and independent analytic review pending. No proof-node promotion.
