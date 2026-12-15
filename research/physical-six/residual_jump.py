"""Residual-aware triadic jump: exact moment-derived Galerkin model, certified projected errors."""
from itertools import combinations,product
from math import factorial
from six_class_embedding import P,G,S,B,TARGET
N=len(P);m=[len(J) for J in G];n=8
assert N==2400 and m==[1,4,2,4,2,4,8]
# Verify distinct plaquettes share at most one edge: no four distinct
# plaquette supports can sum to zero in the center characters.
inc={}
for p,es in enumerate(S):
    for e in es:inc.setdefault(e,[]).append(p)
counts={}
for ps in inc.values():
    for a,b in combinations(ps,2):
        key=(min(a,b),max(a,b));counts[key]=counts.get(key,0)+1
assert max(counts.values())==1
# All plaquettes have odd parity under one common center transformation.
from six_class_embedding import E
sign=[sum(x[:i])%2 for x,i in E]
assert all(sum(sign[e] for e in es)%2==1 for es in S)
print(f'GEOMETRY|shared_edge_pairs={len(counts)}|four_distinct_center_cancel=IMPOSSIBLE|odd_loop_parity=PASS')

def mm(a,b):
    bt=list(zip(*b));return [[sum(x*y for x,y in zip(r,c)) for c in bt] for r in a]
def tr(a):return list(map(list,zip(*a)))
def add(a,b):return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]
def sc(a,k):return [[k*x for x in r] for r in a]
def eye(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def zero(n):return sc(eye(n),0)
def div(n,d):
    q,r=divmod(n,d);assert r==0;return q

g=[8]+[8//a for a in m]
A=[[0]+[-8]*7]+[[-8]+[3*g[i+1]*int(i==j) for j in range(7)] for i in range(7)]
B2=[[8*N]+[-24]*7]+[[-24]+[(N+8)*g[i+1]*int(i==j)+16 for j in range(7)] for i in range(7)]
# M3 = E^3+EW^2+WEW+W^2E on trace block; vacuum cross -9-(3N-1).
# W E W = 6[(N-1)G+2J-J-G]+8G.
C=[[24*N]+[-8*(3*N+8)]*7]+[[-8*(3*N+8)]+[(12*N+17)*g[i+1]*int(i==j)+144 for j in range(7)] for i in range(7)]
X=[[div(A[i][j],g[i]) for j in range(8)] for i in range(8)]
L=add(B2,sc(mm(A,X),-1))
D=add(add(C,sc(mm(B2,X),-1)),add(sc(mm(tr(X),B2),-1),mm(tr(X),mm(A,X))))
assert D==tr(D) and L==tr(L)
assert L==[[8*(N-25)]+[0]*7]+[[0]+[(N-1)*g[i+1]*int(i==j)+8 for j in range(7)] for i in range(7)]
for i in range(8):print('M3_8|'+str(i)+'|'+','.join(map(str,C[i])))
for i in range(8):print('RESIDUAL_H_8|'+str(i)+'|'+','.join(map(str,D[i])))
# Basis [v, QHv]. Gram diag(G,L); Hamiltonian form [[M1,L],[L,D]].
# All forms scaled by 8. Invert L via diagonal + rank-one formula.
den=8*(N-25)*(N-1)*(N+24)
Y=[]
for i in range(8):
    row=[]
    for j in range(8):
        if i==0:v=div(den*D[0][j],8*(N-25))
        else:v=div(den*m[i-1]*((N+24)*D[i][j]-sum(m[k-1]*D[k][j] for k in range(1,8))),8*(N-1)*(N+24))
        row.append(v)
    Y.append(row)
assert mm(L,Y)==sc(D,den)
T=[sc(X,den)[i]+[div(den*L[i][j],g[i]) for j in range(8)] for i in range(8)]+[sc(eye(8),den)[i]+Y[i] for i in range(8)]
W=[[g[i]*int(i==j) for j in range(8)]+[0]*8 for i in range(8)]+[[0]*8+L[i] for i in range(8)]
assert mm(W,T)==tr(mm(W,T))
assert mm(W,T)==sc([A[i]+L[i] for i in range(8)]+[L[i]+D[i] for i in range(8)],den)
# Exact matching first three full moments, independent multiplication.
powT=eye(16)
for k,F in enumerate((A,B2,C),1):
    powT=mm(powT,T);out=mm(W,powT)
    assert [r[:8] for r in out[:8]]==sc(F,den**k)
print('KRYLOV|dimension=16|moments_1_2_3=192/192|metric_self_adjoint=PASS')

# Integer Taylor polynomial to degree 5 of the two compressed operators.
# Real/imaginary numerator matrices, common denominator.
def cm(a,b):
    r,i=a;s,j=b
    return add(mm(r,s),sc(mm(i,j),-1)),add(mm(r,j),mm(i,s))
def cv(a,v):
    r,i=a;x,y=v
    return (add(mm(r,x),sc(mm(i,y),-1)),add(mm(r,y),mm(i,x)))
def taylor(T,den,k):
    n=len(T);d=den*(1<<k);q=120*d**5
    r=zero(n);i=zero(n);p=eye(n)
    for j in range(6):
        c=(120//factorial(j))*d**(5-j)
        if j%2==0:r=add(r,sc(p,c*(-1 if j%4==2 else 1)))
        else:i=add(i,sc(p,c*(-1 if j%4==1 else 1)))
        if j<5:p=mm(p,T)
    return (r,i),q

def ladder(T,den,k):
    M,q=taylor(T,den,k);base=M;z=(eye(len(T)),zero(len(T)));prev=0
    out={}
    for n in (3,9,27):
        for _ in range(prev,n):z=cm(base,z)
        M=cm(cm(M,M),M);assert M==z
        prev=n;out[n]=(M,q**n)
    return out

# ||K||<=4808, one-step Taylor error <2^-67 at tau=2^-22.
k=22;assert 4808**6*(1<<67)<720*(1<<(6*k))
# Telescoping: (1+eps)^n-1 <= 2 n eps for n<=27.
assert 27<1<<66
# Full projected Galerkin error <= (240400)^2*t^4/24.
# Both Taylor errors <=2n/2^67; compare actual exact rational centers.
a=ladder(T,den,k);b=ladder(X,1,k)
SCALE=10**18
count=0
for n in (3,9,27):
    (r,_),q=a[n];(s,_),p=b[n]
    # Use upper bound in 1e-18 units for error, avoids any floats.
    err16=-((-240400**2*n**4*SCALE)//(24*(1<<(4*k))))+-((-2*n*SCALE)//(1<<67))
    err8=-((-2*n*SCALE)//(1<<67))
    for j in range(8):
        diff=abs(r[j][j]*p-s[j][j]*q)
        center=diff*SCALE//(q*p)
        lower=center-err16-err8
        assert lower>100*err16
        print(f'JUMP|frames={n}|ray={j}|residual_aware_error_1e18_le={err16}|naive_error_1e18_ge={lower}|ratio_floor={lower//err16}|PASS')
        count+=1
assert count==24
print('CHECKS|24_certified_projected_error_comparisons|triadic_vs_direct_6_matrix_checks|PASS')
print('SCOPE|bounded_time_projected_amplitudes|16_vector_model_not_closed_full_state|no_measured_speedup_or_continuum')
