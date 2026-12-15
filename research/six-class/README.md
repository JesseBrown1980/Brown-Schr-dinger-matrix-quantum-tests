# Six-class quantum freeze, exchange and resume — 2026-12-15

## Model and provenance

This is a chosen, finite seven-mode quantum circuit, not a derivation of physical Yang–Mills time evolution. The modes are labelled source (0) and shell classes 1–6. The Hilbert space is the one-excitation subspace of seven two-level registers, dimension seven. It does not claim to encode the complete six-class Yang–Mills field, or a six-qutrit tensor-product dynamics.

The 7 by 7 integer matrix in freeze_swap.py contains the rounded mask-zero rational covariance centers (units 10^-12) from [4D PR245](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/pull/245), source c6ce11a8964d3999f58fab0264503478ff0e600d8e907c471dee463370751193 and full receipt 70ca9a1104ac2a955c6c22f776b77c66bb4262bd9bb4ca4bc5592605a5014607. It is a Gaussian reference, not a nonlinear Wilson result. Treat these rounded centers as chosen exact circuit weights, not intervals for physical couplings.

For each nonzero off-diagonal entry M_ij choose t=M_ij/(2 max |M_ab|) (maximum over off-diagonals). If t=n/d, the pair gate has diagonal (d^2-n^2)/(d^2+n^2), off-diagonal i*2nd/(d^2+n^2), and acts as identity on the remaining five modes. The integer Pythagorean identity certifies unitarity. The gate order is lexicographic in i,j. A frame is the ordered product of 19 nonzero pair gates. The choice of gate normalization, order and number of frames is experimental, not a fitted physical Hamiltonian or a calibrated time scale. Matrix diagonals are unused.

## Intervention and matched controls

Play five frames (95 gates). Freeze after gate counts 19, 28, 38. At each cut, execute all fifteen transpositions of classes 1–6 and the simultaneous disjoint transpositions (2,3)(4,5). Test source-localized |0> and coherent (3|3>+4i|5>)/5 initial states: 2*3*16=96 branches.

An active exchange permutes amplitudes between modes while leaving the subsequent gate schedule fixed. Passive relabelling permutes both amplitudes and the remaining gate labels; this must reproduce the permuted uninterrupted control exactly. No evolution occurs during the exchange. The source and all other untouched registers retain their entire reduced density matrix at insertion, including coherence entries. The subsequent interaction gates can change those probabilities; no instantaneous signalling or spatial locality conclusion follows.

Each branch preserves norm under all gates, exactly agrees with the uninterrupted reference in the no-exchange control, preserves the full untouched reduced state at the exchange, agrees with the transported-gate passive control, and recovers the initial ray under inverse suffix, undo exchange, inverse prefix. Every final active-exchange state differs from its matched control ray and every final source occupation differs (exact integer cross-product tests).

## Results

All 96 branches PASS. For the source-localized input, cut 28 (middle of frame two), unchanged final source probability is enclosed by [989949962,989949963]/10^9. Active swap of classes 3 and 4 gives [983186162,983186163]/10^9; swap of zero-direct-source classes 2 and 4 gives [985963107,985963108]/10^9. The simultaneous (2,3)(4,5) swap has final fidelity [988742810,988742811]/10^9. The source-localized largest absolute occupation change at cut 28 is the 3/4 swap. Across all source-localized cuts the 1/4 swap at cut 38 changes source probability by [-7851418,-7851417]/10^9. For coherent input and cut 28, the 3/5 swap fidelity is [138989175,138989176]/10^9. The coherent cut-38 4/6 swap fidelity is [51549860,51549861]/10^9. Fidelity is squared normalized overlap, not an entanglement measure.

The 2/4 result is a useful test of indirect coupling in this specific constructed circuit. It does not establish new physical Yang–Mills time dynamics or novelty of SWAP gates. All final amplitude numerators and their norms are retained in a generated, reproducible hexadecimal receipt.

## Reproduce

    cd research/six-class
    python3 -B freeze_swap.py > freeze_swap_receipt.hbp

Source SHA256 28345d2cb02a50f199aa756142661212bf61af4fcc97201633e5b07c6a40185d. Text receipt de2ae47afb2f93629a7c9770edd3f2da1fcf7bc527ae9ff14be2b900482d5e9c. Full final-amplitude receipt 0c304297e82aede401ab63ecc35391b8a58602ff1f8247281579d61ec8af0a43. Git blob 6101cded0a0c424ff1b8cecf816b20f401b2d2c9 matches local executed source. Local integer replay completed; hosted and independent review pending. Native Rust verification was not performed.

Next: repeat with continuous-holonomy and genuine nonlinear matrix data if available, compare different orders and gate scales, derive a physical Hamiltonian/embedding before claiming a Yang–Mills intervention. The 4D source covariance and continuum proof remain open.
