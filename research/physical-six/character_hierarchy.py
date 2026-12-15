"""Exact nested SU(2) character-channel compressions on the inherited four-cube."""
from itertools import combinations, product
from math import gcd, factorial
from six_class_embedding import P, G, S, TARGET, B, PI, V as vertices, AX, shift

class R:
    def __init__(self,n=0,d=1):
        if isinstance(n,R):n,d=n.n,n.d
        assert type(n) is int and type(d) is int and d!=0
        if d<0:n,d=-n,-d
        g=gcd(n,d);self.n=n//g;self.d=d//g
    def __add__(self,o):
        o=R(o);return R(self.n*o.d+o.n*self.d,self.d*o.d)
    __radd__=__add__
    def __neg__(self):return R(-self.n,self.d)
    def __sub__(self,o):return self+-R(o)
    def __rsub__(self,o):return R(o)+-self
    def __mul__(self,o):
        o=R(o);return R(self.n*o.n,self.d*o.d)
    __rmul__=__mul__
    def div(self,o):
        o=R(o);return R(self.n*o.d,self.d*o.n)
    def __eq__(self,o):
        o=R(o);return self.n==o.n and self.d==o.d
    def __lt__(self,o):
        o=R(o);return self.n*o.d<o.n*self.d
    def __le__(self,o):return self<o or self==o
    def __bool__(self):return self.n!=0
    def __str__(self):return f'{self.n}/{self.d}'

def dot(a,b):return sum((x*y for x,y in zip(a,b)),R(0))
def mv(A,x):return [dot(r,x) for r in A]
def matmul(A,B):return [[dot(r,c) for c in zip(*B)] for r in A]
def transpose(A):return list(map(list,zip(*A)))
def ldlt(A):
    n=len(A);L=[[R(int(i==j)) for j in range(n)] for i in range(n)];d=[]
    for i in range(n):
        a=A[i][i]-sum((L[i][k]*L[i][k]*d[k] for k in range(i)),R(0));assert R(0)<a;d.append(a)
        for j in range(i+1,n):
            L[j][i]=(A[j][i]-sum((L[j][k]*L[i][k]*d[k] for k in range(i)),R(0))).div(a)
    return L,d

def solve(L,d,b):
    n=len(b);z=[]
    for i in range(n):z.append(b[i]-dot(L[i][:i],z))
    x=[z[i].div(d[i]) for i in range(n)]
    for i in range(n-1,-1,-1):x[i]-=sum((L[j][i]*x[j] for j in range(i+1,n)),R(0))
    return x

N=len(P);assert N==2400
allp=frozenset(range(N));target=frozenset(TARGET);spect=allp-target
inc={}
for p,es in enumerate(S):
    for e in es:inc.setdefault(e,[]).append(p)
adj=[set() for _ in P];pairs=set()
for ps in inc.values():
    for p,q in combinations(ps,2):
        key=(min(p,q),max(p,q));assert key not in pairs;pairs.add(key)
        adj[p].add(q);adj[q].add(p)
assert len(spect)==2375
from six_class_embedding import E
sign=[sum(x[:i])%2 for x,i in E]
assert all(sum(sign[e] for e in es)%2==1 for es in S)
# F(f)=sum f_p w_p; T(f)=W F(f)-sum f; D(f)=(E-6)T(f).
# Indicator supports; the extra singleton channels are chosen by adjacency.
groups=list(map(frozenset,G));groups.append(spect)
chosen=sorted(spect,key=lambda p:(-len(adj[p]&target),p))[:23]
assert all(adj[p]&target for p in chosen)
V=('V',frozenset());basis=[V]+[('F',f) for f in groups]+[('T',f) for f in groups[:7]]
basis += [('T',spect)]+[('D',f) for f in groups[:7]]
basis += [('D',spect)]+[('D',frozenset((p,))) for p in chosen]
assert len(basis)==48

def data(f,g):
    d=len(f&g);a=sum(len(adj[p]) for p in f&g)+sum(len(adj[p]&g) for p in f)
    return d,R((N-1)*d+len(f)*len(g)),R(3*a,4)

def gram(x,y):
    a,f=x;b,g=y
    if a=='V' or b=='V':return R(int(a==b))
    if a=='F' or b=='F':return R(len(f&g) if a==b else 0)
    d,l,h=data(f,g)
    if a==b=='T':return l
    if a==b=='D':return 4*d+h
    return R(2*d)

def ham(x,y):
    a,f=x;b,g=y
    if a=='V':return R(-len(g) if b=='F' else 0)
    if b=='V':return ham(y,x)
    if a=='F' and b=='F':return R(3*len(f&g))
    if b=='F':return ham(y,x)
    d,l,h=data(f,g)
    if a=='F':return -l if b=='T' else R(-2*d)
    if a==b=='T':return 6*l+2*d
    if a==b=='D':return 32*d+5*h
    return 16*d+h

def build(n):
    bs=basis[:n];Gm=[[gram(x,y) for y in bs] for x in bs];H=[[ham(x,y) for y in bs] for x in bs]
    assert Gm==transpose(Gm) and H==transpose(H)
    L,d=ldlt(Gm);K=transpose([solve(L,d,b) for b in transpose(H)])
    assert matmul(Gm,K)==H
    # First 8 vectors are original vacuum and seven trace sums.
    cols=[]
    for j in range(8):
        v=[R(int(i==j)) for i in range(n)];vs=[v]
        for k in range(1,6):
            v=mv(K,v);vs.append(v)
        cols.append(vs)
    forms=[]
    for k in range(11):
        a=k//2;b=k-a
        M=[[dot(cols[i][a],mv(Gm,cols[j][b])) for j in range(8)] for i in range(8)]
        assert M==transpose(M);forms.append(M)
    print(f'BASIS|dimension={n}|positive_pivots={len(d)}|metric_self_adjoint=PASS')
    return forms

def floor(r,s):return r.n*s//r.d
def ceil(r,s):return -((-r.n*s)//r.d)
def real_center(F,t):
    return sum((F[k][0][0]*R((-1)**(k//2),factorial(k))*R(t.n**k,t.d**k) for k in (0,2,4,6,8)),R(0))
def remainder(F,t):return F[10][0][0]*R(t.n**10,t.d**10*factorial(10))

def six_surfaces():
    # All six distinct supports with zero XOR have exactly two faces per
    # occupied edge: four on one edge would leave only two other faces to
    # cover each of the three remaining edges of any one face.
    lookup={b:p for p,b in enumerate(B)};assert len(lookup)==N
    found=set();checks=0
    for p,es in enumerate(S):
        options=[[q for q in inc[e] if q>p] for e in sorted(es)]
        for a,b,c,d in product(*options):
            checks+=1
            q=lookup.get(B[p]^B[a]^B[b]^B[c]^B[d],-1)
            if q>p and q not in (a,b,c,d):
                z=tuple(sorted((p,a,b,c,d,q)));assert len(set(z))==6
                found.add(z)
    cubes=set()
    for x in vertices:
        for i,j,k in combinations(AX,3):
            if max(x[i],x[j],x[k])==2:continue
            z=tuple(sorted(PI[p] for p in ((x,i,j),(shift(x,k),i,j),(x,i,k),(shift(x,j),i,k),(x,j,k),(shift(x,i),j,k))))
            cubes.add(z)
    assert found==cubes and len(cubes)==1280
    print(f'SIX_SURFACES|candidate_checks={checks}|closed_six_sets={len(found)}|all_elementary_cubes=PASS')
    return len(cubes)

def main():
    print(f'GEOMETRY|shared_pairs={len(pairs)}|selected_spectator_channels={len(chosen)}|PASS')
    f16,f24,f48=[build(n) for n in (16,24,48)]
    m=[len(f) for f in groups[:7]]
    for i in range(8):
        for j in range(8):
            for F in (f16,f24,f48):
                if i==0 and j==0:a,b,c=R(0),R(N),R(3*N)
                elif i==0 or j==0:
                    s=m[max(i,j)-1];a,b,c=R(-s),R(-3*s),R(-(3*N+8)*s)
                else:
                    d=m[i-1]*int(i==j);w=m[i-1]*m[j-1]
                    a,b,c=R(3*d),R((N+8)*d+2*w),R((12*N+17)*d+18*w)
                assert (F[1][i][j],F[2][i][j],F[3][i][j])==(a,b,c)
    print('INHERITED|moment_entries=576|PASS')
    # H^2 vacuum is exactly in 24 and 48: N*1-3*F(all)+T(all).
    M4=3*N*N+8*N
    assert f16[4][0][0]<M4 and f24[4][0][0]==f48[4][0][0]==M4
    assert f24[5][0][0]==f48[5][0][0]
    assert f24[6][0][0]<f48[6][0][0]
    # Every original H^2 image has its even part captured by 24; same odd space.
    assert f24[4]==f48[4]
    for j in range(8):assert f16[4][j][j]<f24[4][j][j]
    print(f'VACUUM_M4|16={f16[4][0][0]}|24={f24[4][0][0]}|48={f48[4][0][0]}|full={M4}|PASS')
    print(f'VACUUM_M6|24={f24[6][0][0]}|48={f48[6][0][0]}|increase={f48[6][0][0]-f24[6][0][0]}|PASS')
    # Each cube contributes 2^(8-12)=1/16 by Haar edge pairing.
    cubes=six_surfaces();W6=15*N**3-15*N*N+5*N+45*cubes
    W4=3*N*N-N
    M6=R(9*N*N+81*(2*N*N-N)+36*N+4*N+3*len(pairs)+81*N+18*W4+W6)
    assert f24[6][0][0]<f48[6][0][0]<M6
    # Full H^3 vacuum support: <=12 fundamental incidences, <=3 per edge.
    # Hence electric <=15 and ||H^4 vacuum||^2 <=4815^2 M6.
    M8upper=(2*N+15)**2*M6
    print(f'FULL_VACUUM|W4={W4}|W6={W6}|M6={M6}|M8_upper={M8upper}|PASS')
    # Bound full projected vacuum return error by C^2 t^6/6!,
    # C=4808*4160 >= ||H^3 vacuum|| and ||H Pn|| ||H^2 vacuum||.
    assert M4<4160**2
    C=4808*4160
    for frames in (3,9,27,81,243):
        t=R(frames,1<<22);err=R(C*C*t.n**6,720*t.d**6)
        # Rigorous real scalar Taylor intervals for finite compressions.
        v16=real_center(f16,t);v24=real_center(f24,t);v48=real_center(f48,t)
        e16=remainder(f16,t);e24=remainder(f24,t);e48=remainder(f48,t)
        lower=v24-v16-e24-e16-err
        assert R(0)<lower and err*100<lower
        print(f'FRAMES|{frames}|sixth_order_upper_1e24={ceil(err,10**24)}|old_lower_1e24={floor(lower,10**24)}|ratio_floor={floor(lower.div(err),1)}|PASS')
        # Full real return bracket from exact moments through degree six.
        full=R(1)-R(N,2)*t*t+R(M4,24)*R(t.n**4,t.d**4)-M6*R(t.n**6,t.d**6*720)
        fullerr=M8upper*R(t.n**8,t.d**8*40320)
        gap=v24-v48-e24-e48
        assert R(0)<gap and full+fullerr<v48-e48
        # Both compressed real amplitudes exceed the true one, and 48 is closer.
        print(f'EXTENSION|{frames}|Re24_minus_Re48_lower_1e36={floor(gap,10**36)}|48_strictly_closer_to_full_Re=PASS')
    print('SCOPE|vacuum_return_sixth_order_24_48|not_full_state_closure_or_full_block_Krylov|no_speedup_or_continuum')
if __name__=='__main__':main()
