# Exact 24-direction physical residual compression
2026-12-15. Inherits accepted PR7 (7/7 hosted PASS, merge 388d127d04970922e93ceb80f8a756c2c8b4f53d). Same continuous SU(2) open four-spatial-dimensional cube, N=2400 plaquettes, normalized product Haar measure, H=E-W (centered energy), W=sum of fundamental traces. This is not the reconstructed 3+1D Wilson Hamiltonian or nonlinear Euclidean Gibbs shell covariance.

## Six-trace integration and geometry
Let x=w_p, y=w_q, d=1 if p=q and 0 otherwise, a=number of adjacent plaquettes at p for p=q, or the shared-edge indicator for p!=q. Distinct elementary plaquettes share at most one edge. Center flips eliminate any trace product whose odd multiplicities do not give a closed edge support. At six factors the possible nonzero terms consist of even repeated-loop powers or six distinct faces with zero XOR. Four or fewer distinct odd factors cannot cover the four edges of a face. For six distinct faces through p, select a distinct partner at each edge of p; the sixth support must equal the XOR of these five. The original graph census checks all 6769 such neighbor choices at 25 targets, and verifies precisely the cube boundaries. There are 1280 elementary cubes globally, 60 distinct cubes incident to targets. Each cube has twelve edges of multiplicity two. Gauge fixing a seven-edge spanning tree leaves five independent Haar variables, each with degree two. Exact four-axis quaternion quadrature (1024 terms for each of the four axis types) verifies the cube product integral 1/16. The axes suffice because degree-two Haar moments are delta/4 and the integrand is even in each free link. Translation preserves these local integrals.

Let c be the count of common cubes for distinct p,q, and c=0 for p=q. Write A4=<W^4 x y>. For p=q, the even terms give 5+14(N-1)+3(N-1)(N-2)=3N^2+5N-3. For distinct p,q, even terms give 16+12(N-2)=12N-8 and each common cube gives 4!/16=3/2. The repeated moments use character moments <w^2>=1,<w^4>=2,<w^6>=5; each other trace squared can be integrated over an exclusive link of that loop. Hence
    A4=(3N^2+5N-3)d+(12N-8)(1-d)+3c/2.
For A2=<W^2 xy>=(N-1)d+2, define E_j=<W x,E^j W y>. From the exact two-loop shared-edge singlet/triplet weights of PR4 (electric energies 9/2,13/2), the residual second and third moments above disjoint-pair energy 6 are 3/4 and 51/4 in the raw powers. Same-loop spin-one character has energy 8 and norm one; the vacuum part energy zero. Thus
    E1=(6N-4)d+6
    E2=(36N-8)d+36+3a/4
    E3=(216N+80)d+216+51a/4.

## Fourth and fifth moments
H^2 x=(9+W^2)x-(E+3)Wx, with opposite common center parities. Therefore
    M4(p,q)=81d+27A2+6E1+E2+A4
            =(99N+22)d+126+3a/4+A4.
For the fifth moment use <H^2 x,H H^2 y>. The even electric term is E3+6E2+9E1. The odd electric term is 243d+54A2+<W^2 x,E W^2 y>. Magnetic cross terms contribute 18E1+54A2+6A4+<W^3 x,E Wy>+<Wx,E W^3 y>. To evaluate the remaining terms write Gamma for the electric Dirichlet bilinear density, with <f,Eg>=integral Gamma(f,g). Put J1=integral W^4 Gamma(x,y), J2=integral W^3[x Gamma(W,y)+y Gamma(W,x)], J3=integral W^2 xy Gamma(W,W). The product rule and E x=3x, E y=3y, E W=3W give J1+2J2=3A4, 3J3+J2=3A4. The three remaining terms sum to 3J1+6J2+10J3=14A4+5J1/3. For p=q, Gamma(x,x)=4-x^2, so J1=9N^2-9N+3. For distinct p,q sharing no edge J1=0. For distinct adjacent p,q, repeated-loop terms vanish by conditioning on the shared edge and integrating independent exclusive path holonomies; any additional repeated loop has an exclusive link outside p,q and integrates to its unit second moment. On a common cube the other four faces do not contain the shared edge, so integration by parts there gives 3/4 times the cube product integral. Thus J1=9c/8 for adjacent p,q. The result is
    M5(p,q)=243d+108A2+E3+6E2+27E1+20A4+5J1/3
            =(702N+59)d+810+69a/4+20A4+5J1/3.
Vacuum-trace rows follow H1=-W, and vacuum-vacuum M4=3N^2+8N, M5=30N^2+17N. Every target row of each raw moment through order four is summed against all N loops and compared to the next vacuum-trace moment. The prior two-plaquette exact trace-polynomial operator, centered by subtracting 4I, independently checks every entry of moments 0..5 (54 comparisons). These checks validate the shared-edge formulas in the two-plaquette graph; cube integration is separately verified above. The full graph derivation and analytic Dirichlet identities still require independent review.

## Executed compression and projected amplitudes
Average the raw moments over the seven original groups. The program constructs six symmetric moment matrices M0..M5, in integer units 1/512. For p=2,3 the block Hankel metric is G_p=(M_{i+j}), Hamiltonian form F_p=(M_{i+j+1}), 0<=i,j<p. Fraction-free elimination verifies positive leading principal minors and solves G_p T=d_p F_p exactly, giving metric-self-adjoint K_p=T/d_p. The 24-dimensional denominator has 160 bits, canonical numerator/denominator SHA256 7c5cbf6569351a32375c610e4a753075a2405face51466abe3aaab1d4dfa5833. The moment powers match all 384 entries through degree five (including degree zero); the 16-direction control matches 256 entries through degree three. This is an actual assembled 24-direction Hamiltonian, not exact full-state closure.

The exact fourth moment improves ||H^2 P||^2<=19696390 by a row-sum bound on M0^-1 M4, similar to a positive symmetric form. Then ||H^3 P||^2<=4815^2*19696390, since H^2 P contains products of at most three fundamental loops. The inherited hierarchy gives the projected 24-direction error bound ||H^3P||^2 t^6/6!. Both 16- and 24-direction compressions have operator norm <=4815. Evaluate the exact degree-eleven Taylor diagonal amplitude polynomials at total time n*2^-22, n=3,9,27,81,243; add spectral Taylor remainder (4815*t)^12/12! and round outwards. These are evaluations at triadic frame counts, not a new direct-versus-cubing speed benchmark. Compare the two rational centers; subtract both numerical remainder bounds and the 24-direction full-projection error to lower-bound the 16-direction error on each normalized original diagonal amplitude. All 40 comparisons certify the 24-direction improvement.
|frames|24 error upper in 10^-30|minimum lower/upper error ratio floor|
|---|---:|---:|
|3|84922|1448523|
|9|61907371|160948|
|27|45130473966|17882|
|81|32900986732378|1985|
|243|24447817005214052|215|
This is projected amplitude accuracy, not measured computational speed, full-state error, or new swap trajectory. Higher moments M6..M11 and the actual 48-vector compression remain unassembled. Next derive connected higher center-character surface integrals, including possible overlapping loop multiplicities, before promoting another tier. Rust 1.81 native port not performed; hosted acceptance and independent review pending. No continuum mass-gap claim or priority claim.

## Replay
    cd research/physical-six
    PYTHONPATH=../physical-su2 python3 -B fourth_fifth_moments.py
Source SHA256 46e208b7093a6a636891be36db8d01712bd0bc60dac3bc675670beadd1b0320a; receipt SHA256 126e1b61afa7b8483c4481e4b95d4ef382945c0f5c31bfcc8043b69da5b89d0e. Git blob b393be9aba2024c5e34518c0f6bdabe5d26003c6 verified against locally executed source.
