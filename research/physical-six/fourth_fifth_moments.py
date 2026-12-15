"""Original SU(2) shell fourth/fifth moments and exact 24-vector compression."""
from itertools import combinations,product
from collections import defaultdict,Counter
from math import factorial,gcd
from six_class_embedding import P,E,S,B,G,TARGET,PI,EI,shift

# Raw individual-loop forms in units 1/8. a=shared edge, c=common cubes.
def raw(N,p,q,deg,cubes,adj,common):
    d=int(p==q);a=adj if not d else deg
    A4=(3*N*N+5*N-3) if d else 12*N-8
    A4_8=8*A4+12*common
    J1_8=8*(9*N*N-9*N+3) if d else 9*common*adj
    assert J1_8%3==0
    return [8*d,24*d,8*((N+8)*d+2),8*((12*N+17)*d+18),
            8*((99*N+22)*d+126)+6*a+A4_8,
            8*((702*N+59)*d+810)+138*a+20*A4_8+5*(J1_8//3)]

def vac(N,deg,cubes):
    # vacuum/trace entries, from H1=-W and sum of raw trace forms.
    return [0,-8,-24,-8*(3*N+8),-8*(30*N+17),
            -8*(225*N+22+15*N*N-15*N+5)-12*deg-60*cubes]

def vv(N):return [8,0,8*N,24*N,8*(3*N*N+8*N),8*(30*N*N+17*N)]

def cube_integral(F):
    # Gauge-fix a spanning tree; remaining five independent link variables.
    # Each has degree two, so the four quaternion axes integrate it exactly.
    edges=sorted(set().union(*(S[p] for p in F)))
    parent={}
    def root(x):
        while x in parent:x=parent[x]
        return x
    free=[]
    for e in edges:
        x,i=E[e];a,b=root(x),root(shift(x,i))
        if a!=b:parent[a]=b
        else:free.append(e)
    assert len(parent)==7 and len(free)==5
    tab=((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
    def mul(a,b):return (1 if a*b>0 else -1)*tab[abs(a)-1][abs(b)-1]
    def inv(a):return a if abs(a)==1 else -a
    words=[]
    for p in F:
        x,i,j=P[p]
        words.append([EI[x,i],EI[shift(x,i),j],EI[shift(x,j),i],EI[x,j]])
    val=0
    for u in product(range(1,5),repeat=5):
        q=dict(zip(free,u));v=1
        for a,b,c,d in words:
            w=mul(mul(q.get(a,1),q.get(b,1)),mul(inv(q.get(c,1)),inv(q.get(d,1))))
            v*=2*w if abs(w)==1 else 0
        val+=v
    assert 16*val==4**5

def two_plaquette_control():
    # Direct original independent trace-polynomial Hamiltonian action.
    import su2_physical_replay as q
    vs=[{t:q.R(1)} for t in (q.V,q.X,q.Y)]
    for j,w in enumerate(vs):
        v=w
        for k in range(6):
            for i,u in enumerate(vs):
                expected=vv(2)[k] if i==j==0 else vac(2,1,0)[k] if i==0 or j==0 else raw(2,i,j,1,0,int(i!=j),0)[k]
                assert q.inner(u,v)*8==q.R(expected)
            v=q.plus(q.H(v),q.scale(v,-4))
    print('TWO_PLAQUETTE|54_direct_polynomial_moment_comparisons|PASS')

def geometry():
    inc=defaultdict(list)
    for p,s in enumerate(S):
        for e in s:inc[e].append(p)
    allcube=[]
    for x in product(range(-2,3),repeat=4):
        for I in combinations(range(4),3):
            if any(x[i]==2 for i in I):continue
            faces=[]
            for n in I:
                i,j=[k for k in I if k!=n]
                faces.extend((PI[x,i,j],PI[shift(x,n),i,j]))
            F=tuple(sorted(faces));assert len(set(F))==6
            multiplicity=Counter(e for p in F for e in S[p])
            assert len(multiplicity)==12 and set(multiplicity.values())=={2}
            allcube.append(F)
    assert len(allcube)==len(set(allcube))==1280
    types={}
    for F in allcube:
        key=tuple(sorted({i for p in F for i in P[p][1:]}));types.setdefault(key,F)
    assert len(types)==4
    for F in types.values():cube_integral(F)
    print('CUBE_HAAR|four_axis_types|1024_exact_axis_terms_each|integral=1/16|PASS')
    byface=defaultdict(set)
    for F in allcube:
        for p in F:byface[p].add(F)
    lookup={b:p for p,b in enumerate(B)};assert len(lookup)==len(B)
    trials=0
    for p in TARGET:
        found=set()
        for nb in product(*[[q for q in inc[e] if q!=p] for e in sorted(S[p])]):
            trials+=1
            assert len(set(nb))==4
            b=B[p]
            for q in nb:b^=B[q]
            if b in lookup:
                q=lookup[b];F=tuple(sorted((p,*nb,q)))
                if len(set(F))==6:found.add(F)
        assert found==byface[p]
    adj={p:set(q for e in S[p] for q in inc[e] if q!=p) for p in TARGET}
    assert all(len(S[p]&S[q])==1 for p in TARGET for q in adj[p])
    print(f'CUBES|global={len(allcube)}|target_surfaces={len(set().union(*(byface[p] for p in TARGET)))}|six_face_candidates={trials}|complete=PASS')
    return byface,adj

def forms():
    N=len(P);byface,adj=geometry();M=[[[0]*8 for _ in range(8)] for _ in range(6)]
    for k,a in enumerate(vv(N)):M[k][0][0]=64*a
    for i,I in enumerate(G,1):
        for k in range(6):
            a=sum(vac(N,len(adj[p]),len(byface[p]))[k] for p in I)*(64//len(I))
            M[k][0][i]=M[k][i][0]=a
        for j,J in enumerate(G,1):
            for k in range(6):
                M[k][i][j]=sum(raw(N,p,q,len(adj[p]),len(byface[p]),int(q in adj[p]),
                    len(byface[p]&byface[q]) if p!=q else 0)[k] for p in I for q in J)*(64//(len(I)*len(J)))
    assert all(a==list(map(list,zip(*a))) for a in M)
    # Independent row-sum identity H1=-W: use all 2400 individual loops for each target.
    for p in TARGET:
        vals=[raw(N,p,q,len(adj[p]),len(byface[p]),int(q in adj[p]),len(byface[p]&byface[q]) if p!=q else 0) for q in range(N)]
        assert all(sum(a[k] for a in vals)==-vac(N,len(adj[p]),len(byface[p]))[k+1] for k in range(5))
    print('MOMENTS|orders=0..5|scale=512|symmetry=PASS|25_full_row_sum_checks_per_order=PASS')
    return M

def mm(a,b):return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]
def tr(a):return list(map(list,zip(*a)))
def eye(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def solve(G,F):
    # Fraction-free elimination of Gram with multiple RHS; return T,d for K=T/d.
    n=len(G);A=[a[:]+b[:] for a,b in zip(G,F)];prev=1
    for k in range(n-1):
        p=A[k][k];assert p>0
        for i in range(k+1,n):
            for j in range(k+1,2*n):
                A[i][j],r=divmod(p*A[i][j]-A[i][k]*A[k][j],prev);assert not r
            A[i][k]=0
        prev=p
    d=A[-1][n-1];assert d>0
    T=[[0]*n for _ in range(n)]
    for i in reversed(range(n)):
        for j in range(n):
            T[i][j],r=divmod(d*A[i][n+j]-sum(A[i][k]*T[k][j] for k in range(i+1,n)),A[i][i]);assert not r
    g=gcd(d,*(v for row in T for v in row));d//=g;T=[[v//g for v in row] for row in T]
    assert mm(G,T)==[[d*v for v in row] for row in F]
    return T,d

def build(M,p):
    n=8*p
    G0=[[M[i//8+j//8][i%8][j%8] for j in range(n)] for i in range(n)]
    F=[[M[1+i//8+j//8][i%8][j%8] for j in range(n)] for i in range(n)]
    T,d=solve(G0,F);assert mm(G0,T)==tr(mm(G0,T))
    power=eye(n);mom=[]
    for k in range(12):
        z=mm(G0,power);mom.append([row[:8] for row in z[:8]])
        if k<2*p:assert mom[-1]==[[v*d**k for v in row] for row in M[k]]
        power=mm(power,T)
    print(f'COMPRESSION|dimension={n}|moment_entries={2*p*64}|positive_Gram=PASS|metric_self_adjoint=PASS|denominator_bits={d.bit_length()}')
    if p==3:
        from hashlib import sha256
        payload=(str(d)+'\n'+'\n'.join(','.join(map(str,row)) for row in T)+'\n').encode()
        print('K24_SHA256|'+sha256(payload).hexdigest())
    return mom,d

def ceil(a,b):return -((-a)//b)
def realdiag(mom,d,g,n,i):
    # Normalized real amplitude, Taylor polynomial degree 11 at total n/2^22.
    a=d*(1<<22);den= factorial(11)*a**11*g
    num=sum((-1)**(k//2)*mom[k][i][i]*n**k*(factorial(11)//factorial(k))*a**(11-k) for k in range(0,12,2))
    return num,den

def main():
    two_plaquette_control();M=forms();g=[M[0][i][i] for i in range(8)]
    # All matrices are in the unnormalized monomial basis. Row-sum of G0^-1 M4 bounds ||H^2 P||^2.
    h4=max(ceil(sum(map(abs,row)),g[i]) for i,row in enumerate(M[4]));assert h4<100000000
    print(f'FOURTH_MOMENT|H2_norm_sq_le={h4}|PASS')
    for k in (4,5):
        for i,row in enumerate(M[k]):print(f'M{k}_512|{i}|'+','.join(map(str,row)))
    b,e=build(M,2);a,d=build(M,3)
    scale=10**30
    for n in (3,9,27,81,243):
        # C3^2 <= ||H^2P||^2 * 4815^2. Taylor degree 11 remainder for both compressions.
        err=ceil(scale*h4*4815**2*n**6,720*(1<<132))
        te=ceil(scale*(4815*n)**12,factorial(12)*(1<<264))
        good=0;rat=[]
        for i in range(8):
            x,y=realdiag(a,d,g[i],n,i);u,v=realdiag(b,e,g[i],n,i)
            diff=abs(x*v-u*y)*scale//(y*v)
            low=diff-err-2*te
            if low>err+te:good+=1;rat.append(low//(err+te))
        print(f'JUMP|frames={n}|24_error_1e30_le={err+te}|16_worse_rays={good}/8|min_ratio_floor={min(rat) if rat else 0}')
        assert good==8
    print('SCOPE|exact_24_dimension_compression|projected_amplitudes|48_NOT_ASSEMBLED')

if __name__=='__main__':main()
