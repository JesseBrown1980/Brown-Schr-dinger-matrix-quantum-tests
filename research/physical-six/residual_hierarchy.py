"""Exact rank witnesses and projected bounds for the physical SU2 Krylov hierarchy."""
from itertools import combinations
from math import factorial,prod
from six_class_embedding import P,E,S,B,G,TARGET

N=len(P);m=[len(J) for J in G]
assert N==2400 and m==[1,4,2,4,2,4,8]

def vertices(es):
    out=set()
    for e in es:
        x,i=E[e];out.add(x);out.add(tuple(v+int(j==i) for j,v in enumerate(x)))
    return out

V=[vertices(es) for es in S]
for p in range(N):assert len(V[p])==4 and len(S[p])==4
occupied=set().union(*(V[p] for p in TARGET))
# Three independent choices, in ascending, descending and strided order.
orders=[list(range(N)),list(reversed(range(N))),[(137*i)%N for i in range(N)]]
assert all(len(set(order))==N for order in orders)

def bank(order):
    taken=occupied.copy();out=[]
    for p in order:
        if V[p].isdisjoint(taken):
            out.append(p);taken.update(V[p])
            if len(out)==6:break
    assert len(out)==6 and not set(out).intersection(TARGET)
    return out

def detector(loops):
    d=len(loops)
    assert len(set(loops))==d
    assert len(set().union(*(V[p] for p in loops)))==4*d if d else True
    z=sum(B[p] for p in loops)
    assert z.bit_count()==4*d
    # Any minimal d-insertion route with this center character must use
    # every edge exactly once. These are the only contained plaquettes.
    assert {p for p,b in enumerate(B) if b&z==b}==set(loops)
    return z

def bareiss(A):
    A=[row[:] for row in A];prev=1
    for k in range(len(A)-1):
        pivot=A[k][k];assert pivot
        for i in range(k+1,len(A)):
            for j in range(k+1,len(A)):
                a,r=divmod(pivot*A[i][j]-A[i][k]*A[k][j],prev);assert r==0;A[i][j]=a
        for i in range(k+1,len(A)):A[i][k]=0
        prev=pivot
    return A[-1][-1]

def rank_test(p,sp):
    # Columns of degree d: H^d 1 (if d<p), H^(d-1) h_i (if d>0).
    # Detectors of degree d have zero overlap with lower-degree columns.
    # Unknown upper-degree entries need not be evaluated for a rank proof.
    used=set();dim=0;det=1;checks=0
    for d in range(p+1):
        vac=d<p;tr=d>0;ls=[]
        if vac:ls.append(sp[:d])
        if tr:ls.extend([sp[:d-1]+[J[0]] for J in G])
        a=[]
        for loops in ls:
            z=detector(loops);assert z not in used;used.add(z)
            row=[]
            if vac:row.append(8*(-1)**d*factorial(d))
            if tr:
                for J in G:
                    hits=len(set(loops).intersection(J));assert hits<=1
                    row.append((8//len(J))*(-1)**(d-1)*factorial(d-1)*hits)
            a.append(row);checks+=len(row)
        # Exact diagonal-degree block of 8 times the Haar overlaps.
        assert len(a)==len(ls)>0
        x=bareiss(a);assert x!=0;det*=x;dim+=len(a)
    assert dim==8*p and len(used)==dim
    print(f'RANK|tier={p}|dimension={dim}|known_degree_block_entries={checks}|scaled_overlap_det_abs={abs(det)}|PASS')

# On support of products of <=d fundamental plaquettes, sum Casimir <=d(d+2).
# All n_e<=d and sum n_e<=4d, hence sum n_e(n_e+2)<=4d(d+2).
# E commutes with center flips and preserves representation support.
# H^p P norm bound inherited H P<=50, then at degrees 2..p.
def C(p):return 50*prod(2*N+d*(d+2) for d in range(2,p+1))
assert C(1)==50 and C(2)==240400

def ceil(n,d):return -((-n)//d)

def error(p,n,k,scale):
    # Projected error of exact compression, NOT numerical exponential error.
    return ceil(scale*C(p)**2*n**(2*p),factorial(2*p)*(1<<(2*p*k)))

def midpoint_error(p,n,k,scale):
    # U(t/2) S U(t/2), S=I outside original P; error <= e(t)+4e(t/2).
    return ceil(scale*C(p)**2*n**(2*p)*((1<<(2*p))+4),factorial(2*p)*(1<<(2*p*(k+1))))

def main():
    banks=[bank(o) for o in orders];assert len({tuple(sorted(b)) for b in banks})==3
    for i,b in enumerate(banks):
        print(f'BANK|{i}|plaquettes={b}|PASS')
        for p in (1,2,3,6):rank_test(p,b)
    scale=10**30
    for n in (3,9,27,81,243):
        prev=None
        for p in (1,2,3,6):
            a=error(p,n,22,scale);b=midpoint_error(p,n,22,scale)
            assert a<=b<=5*a
            if prev is not None:assert a<prev
            prev=a
            print(f'BOUND|frames={n}|dimension={8*p}|projected_1e30_le={a}|midpoint_swap_1e30_le={b}|PASS')
    # For a fixed 1e-8 projected tolerance, check maximum integral frame count
    # at tau=2^-22; no exponential assembly or runtime claim.
    for p in (1,2,3,6):
        q=1
        while error(p,2*q,22,10**8)<=1:q*=2
        lo,hi=q,2*q
        while hi-lo>1:
            mid=(lo+hi)//2
            if error(p,mid,22,10**8)<=1:lo=mid
            else:hi=mid
        assert error(p,lo,22,10**8)<=1<error(p,lo+1,22,10**8)
        print(f'HORIZON|dimension={8*p}|projected_tolerance=1e-8|max_frames={lo}|PASS')
    print('SCOPE|exact_Krylov_rank|analytic_error_budgets_for_exact_compressions|24_48_moments_and_evolution_NOT_ASSEMBLED')

if __name__=='__main__':main()
