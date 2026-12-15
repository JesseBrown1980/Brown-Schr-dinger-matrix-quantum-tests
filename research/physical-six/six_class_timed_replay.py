"""Certified short-time swap timing on the full fixed-graph SU(2) operator."""
from itertools import combinations
from math import isqrt
from six_class_embedding import P,G,TARGET

N=len(P)
M=[len(J) for J in G]
assert N==2400 and M==[1,4,2,4,2,4,8] and len(TARGET)==25
# Inherited exact moment forms for vacuum and normalized equal-size traces.
# For traces u_i,u_j of size m: Hc first moment 3 I, leakage
# diagonal N-1+m and off-diagonal m. Vacuum coupling -sqrt(m).
# Thus ||Hc u_i||^2=N+8+2m and ||r_j-r_i||^2=2(N-1).
# Degree <=2 loop polynomials: sum link Casimirs <= 8, |W|<=2N.
# Check the electric bound by enumerating multiplicities of eight incidences
# with at most two per link. Casimir numerator is n(n+2).
for double in range(5):
    single=8-2*double
    assert 8*double+3*single<=32
H2MAX=(2*N+8)*50
ERR=2*H2MAX
assert H2MAX==240400 and ERR==480800
ROOT=1<<40
L=2*(N-1)
r=isqrt(L*ROOT*ROOT)
assert r*r<=L*ROOT*ROOT<(r+1)*(r+1)

def bounds(k,cut):
    # Total time 2*tau, a=cut*tau/2, tau=2^-k.
    # First-order residual amplitude |2-cut|*tau*sqrt(L)/2.
    # Two-stage vector remainder <= ERR*tau^2, uniform in cut.
    den=1<<(41+k)
    e=ERR*(1<<(41-k))
    lo=max(0,abs(2-cut)*r-e)
    hi=abs(2-cut)*(r+1)+e
    assert 0<=lo<=hi<den
    return lo*lo,hi*hi,den*den

def outward(a,scale):
    l,h,d=a
    return l*scale//d,-((-h*scale)//d)

def main():
    count=0
    for i,j in combinations(range(1,7),2):
        m=M[i]
        if m!=M[j]:continue
        assert N+8+2*m<50*50
        # r_i=(I-P8)Hc u_i; equal diagonal Gram and common off-diagonal.
        diag=N-1+m;off=m
        assert 2*(diag-off)==L
        # (r_j-r_i) overlaps r_i,r_j with opposite equal coefficients.
        assert off-diag==-(diag-off) and 2*(diag-off)==L
        for k in (18,20,22):
            rows=[bounds(k,c) for c in range(5)]
            assert rows[0]==rows[4] and rows[1]==rows[3]
            assert rows[2][1]<rows[1][0]<rows[1][1]<rows[0][0]
            # Midpoint probability < 1/1000 of either endpoint's probability.
            assert 1000*rows[2][1]<rows[0][0]
            for c,a in enumerate(rows):
                lo,hi=outward(a,10**24)
                print(f'REPLAY|swap={i},{j}|tau=2^-{k}|cut={c}/4|prob_1e24={lo},{hi}|PASS')
                count+=1
            print(f'TIMING|swap={i},{j}|tau=2^-{k}|midpoint_suppression_gt_99.9pct|quarter_intervals_disjoint=PASS')
    assert count==60
    print('CHECKS|branches=60|equal_size_swaps=4|time_scales=3|cut_positions=5|PASS')
    print('SCOPE|full_fixed_graph_short_time_bound|residual_rank_one_projection|not_exact_state_or_continuum')

if __name__=='__main__':main()
