# Residual-aware triadic jump — 2026-12-15

Inherits merged Brown–Schrödinger PR5 (5/5 hosted PASS; merge 4fa30ad5f0392539ce18d86b41755b46820ab77d), PR4 exact Haar moments on the open FOUR-SPATIAL-DIMENSION continuous SU(2) graph, and the Matrix Essentials power-of-three and paired moment laws. This is a bounded-time projected approximation to the fixed-graph Hamiltonian, not a proof of exact finite-universe dynamics or the reconstructed 3+1D transfer.

## Third moment and the residual block
Let H=E-W be the centered Hamiltonian, N=2400, v=(1,h_0,...,h_6) the original eight vectors, and G0 their metric (vacuum 1, trace diagonal G=diag(1/m_i)). P projects onto their span and Q=I-P. For unnormalized moment forms M_j=<v,H^j v>, the inherited M1,M2 are recorded in PR4. The third form is
    M3=[[3N,-(3N+8) 1^T],[-(3N+8) 1,(12N+17)G+18J]].
Proof: a center transformation makes every fundamental plaquette odd, while E is invariant. In the trace block only E^3, EW^2, WEW, W^2E survive. E on each single loop is 3, W^2 form is (N-1)G+2J, and WEW form is (6N-4)G+6J: subtract vacuum J and spin-one G from W^2, weight distinct pairs by their electric mean 6 (including shared-edge pairs, inherited PR4), then add 8G from same-loop spin-one states. Vacuum M3 is <W,E W>=3N. Vacuum-trace cross is -9-<1,W^3 h>=-9-(3N-1): fourth moment of one fundamental character is 2, and 3(N-1) terms come from two pairs of loops, each product-square expectation one. All four-distinct terms vanish by a center flip: each of the other three plaquettes covers at most one edge of the first, leaving a link with odd multiplicity. Odd three-one terms vanish similarly. The source code checks the common odd center transform and all 18,960 shared-edge pairs for the at-most-one-edge property. These analytic Haar identities are inherited and extended, not a separate independent full Haar quadrature.

Write A=G0^-1 M1, L=M2-M1 A, and r=QH v. L is positive definite from PR5. Thus the 16 vectors (v,r) are independent; r need not be normalized. Their metric and compressed Hamiltonian form are
    G16=diag(G0,L),
    F16=[[M1,L],[L,D]],
    D=M3-M2 A-A^T M2+A^T M1 A.
The coordinate Hamiltonian K=G16^-1 F16 is self-adjoint in the correct metric. All entries constructed using integer-scaled forms, diagonal-plus-rank-one inversion and exact division. Direct powers verify the first three moments on the original eight vectors (192 entries). This does not assert closure under higher powers.

## Rigorous projected approximation error
Let P1 project onto span(v,r), Q1=I-P1 and K denote the compression on P1. Q1 HP=0 by construction. Every P1 vector is supported on at most two-loop representation products, hence ||HP1||<=4808 (electric Casimir bound 8, magnetic norm <=4800). Inherit ||HP||<=50, ||H^2P||<=240400. For t>=0, Duhamel applied to e^-itK on P1 yields the exact full-vs-compressed difference on P, integrating U(t-s) Q1 H P1 e^-isK P. The left projection P U(t-s) Q1 has norm <=(t-s)^2||H^2P||/2 by the spectral Taylor remainder and Q1 HP=0. The other factor Q1 H P1 e^-isK P has norm <=s ||HP1|| ||K P||<=240400 s, using Q1 HP=0 and bounded compressed evolution. Integrating gives
    ||P U(t) P - P exp(-itK) P|| <= 240400^2 t^4/24.
This fourth-order bound is for the projected amplitudes, not the full-state norm or accumulated error after arbitrary interventions.

## Exact arithmetic triadic ladder and comparisons
At tau=2^-22, use a degree-five complex Taylor matrix for K and separately for the naive eight-vector compression. Both use exact integer numerator matrices and common denominators. The one-step error in the appropriate metric is bounded by (4808*tau)^6/720 <2^-67. Telescoping with ||T5||<=1+epsilon gives at most 2n/2^67 after n<=27 steps. At 3,9,27, exact cubing agrees byte-for-byte in numerator matrices with direct repeated multiplication of the same polynomial (six matrix checks across the two models). No claim of exact exponential evaluation or measured runtime acceleration. For each of eight normalized original input rays, compare the real part of its diagonal amplitude in both models; in the nonorthogonal coordinates the diagonal is the normalized diagonal expectation since original G0 is diagonal. Subtract the certified 16-vector error and naive polynomial error from the magnitude of the computed difference to obtain a lower bound on the exact naive projected error.

24 comparisons passed. Worst across eight rays, at each frame count (units 10^-18):
|frames|16-vector upper error|8-vector lower error|minimum ratio lower bound|
|---|---:|---:|---:|
|3|632|607513406|961255|
|9|51051|5467575294|107100|
|27|4134979|49204501754|11899|
These are ratios of a proved lower error bound for the naive exponential to a proved upper error bound for the residual-aware numerical result, not directly measured errors. The enlarged model improves the certified projected approximation throughout the tested short time range. The chosen frame duration and truncation degree are engineering choices, not calibrated physical time. No acceleration or longer time guarantee established. Need additional moments and residual blocks, controlled interventions including retained residual amplitudes, and independent analytic review.

## Reproducibility
Source SHA256 e4acd35dfe27829ddc729e0daae4d4a4d9ff0bc9839b7b972086dff9672fcb72; receipt 0199ef96b6217c50fc61ad5d34a51e379de1f041ec37029f0dab99f1ac354c51. Git blob f171dd5bdee492fe51d370ec25eaab9a96d2e4da matches executed local source. Hosted acceptance pending. Rust 1.81 port not performed. No proof-node promotion or novelty priority claim.
