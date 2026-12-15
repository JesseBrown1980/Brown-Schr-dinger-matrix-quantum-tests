"""Full two-plaquette SU(2) polynomial real-time Taylor replay (no Galerkin evolution)."""
from functools import lru_cache
from math import comb,prod,gcd,isqrt,factorial

class R:
    def __init__(self,n=0,d=1):
        if isinstance(n,R):n,d=n.n,n.d
        assert type(n) is int and type(d) is int and d>0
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
    def __eq__(self,o):
        o=R(o);return self.n==o.n and self.d==o.d
    def __lt__(self,o):
        o=R(o);return self.n*o.d<o.n*self.d
    def __le__(self,o):return self<o or self==o
    def __bool__(self):return self.n!=0

# Algebra transcribed from finite YM native/ym/su2_two_plaquette_trace_tail.py,
# blob f5f5c6cf6b230506d5e38e6a103125b7579129d3.
@lru_cache(None)
def beta(m,l):
    if m%2:return R(0)
    a=m//2
    return R(prod(range(1,2*a,2))*prod(range(3,2*l+2,2)),prod(range(4,4+2*(a+l),2)))
@lru_cache(None)
def moment(i,j,k):
    assert min(i,j,k)>=0
    return (1<<(i+j+k))*sum((R(comb(k,2*l),2*l+1)*beta(i+k-2*l,l)*beta(j+k-2*l,l) for l in range(k//2+1)),R(0))
@lru_cache(None)
def action(t):
    i,j,k=t;d={}
    def add(a,b,c,v):
        if v:
            assert min(a,b,c)>=0
            d[a,b,c]=d.get((a,b,c),R(0))+v
    add(i,j,k,3*(i+j)+R(9,2)*k+i*(i-1)+j*(j-1)+R(3,2)*k*(k-1)+R(1,2)*i*j+R(3,2)*(i+j)*k+4)
    add(i-2,j,k,-4*i*(i-1));add(i,j-2,k,-4*j*(j-1));add(i,j,k-2,-6*k*(k-1))
    add(i-1,j-1,k+1,-i*j);add(i-1,j+1,k-1,-3*i*k);add(i+1,j-1,k-1,-3*j*k)
    add(i+1,j,k,-1);add(i,j+1,k,-1)
    return d
V=(0,0,0);X=(1,0,0);Y=(0,1,0)
def plus(a,b):
    out=a.copy()
    for t,c in b.items():out[t]=out.get(t,R(0))+c
    return {t:c for t,c in out.items() if c}
def scale(a,c):return {t:v*c for t,v in a.items() if v*c}
def H(a):
    out={}
    for t,c in a.items():out=plus(out,scale(action(t),c))
    return out
def inner(a,b):return sum((c*d*moment(*(x+y for x,y in zip(t,u))) for t,c in a.items() for u,d in b.items()),R(0))
def norm(v):return inner(v[0],v[0])+inner(v[1],v[1])
def sqrtup(a):
    assert R(0)<=a
    s=1<<64;v=R(isqrt(a.n*s*s//a.d)+1,s);assert a<=v*v
    return v
def flip(v,t):return tuple(plus(a,{t:-2*inner(a,{t:R(1)})}) for a in v)
def swap(v):return tuple({(j,i,k):c for (i,j,k),c in a.items()} for a in v)
def evolve(v):
    # Degree 5 at tau=1/64, spectral theorem bounds remainder by tau^6 ||H^6 v||/6!.
    a,b=v;out=(a,b)
    for k in range(1,7):
        a,b=H(b),scale(H(a),-1)
        if k<6:
            c=R(1,64**k*factorial(k));out=(plus(out[0],scale(a,c)),plus(out[1],scale(b,c)))
    err=sqrtup(norm((a,b)))*R(1,64**6*factorial(6))
    return out,err

def prob(v,t,e):
    a,b=(inner(u,{t:R(1)}) for u in v);p=a*a+b*b
    # exact state normalized, projection rank one; |p_exact-p_poly| <= (2+e)e.
    err=(2+e)*e
    return max(R(0),p-err),min(R(1),p+err)
def out(a):
    l,h=a;s=10**12
    return f'{l.n*s//l.d},{-((-h.n*s)//h.d)}'
def main():
    assert moment(0,0,0)==moment(2,0,0)==moment(0,2,0)==1 and moment(1,1,0)==0 and moment(1,1,1)==R(1,2)
    assert action(V)=={V:R(4),X:R(-1),Y:R(-1)}
    # Test exact exchange symmetry and Hermiticity on all polynomials through degree 3.
    from itertools import product
    basis=[t for t in product(range(4),repeat=3) if sum(t)<=3]
    for t in basis:
        a={t:R(1)};assert swap((H(a),{}))[0]==H(swap((a,{}))[0])
        for u in basis:
            b={u:R(1)};assert inner(a,H(b))==inner(H(a),b)
    print(f'ALGEBRA|basis={len(basis)}|Hermiticity_checks={len(basis)**2}|exchange_symmetry=PASS')
    initial=({V:R(1)},{});f,e=evolve(initial)
    results={}
    for name,edit in [('control',lambda v:v),('swap',swap),('phase_x',lambda v:flip(v,X)),('phase_y',lambda v:flip(v,Y))]:
        z=edit(f);assert norm(z)==norm(f)
        q,d=evolve(z);err=e+d
        assert err<R(1,10**5)
        results[name]=[prob(q,t,err) for t in (X,Y)]
        print(f'BRANCH|{name}|error_1e12={out((R(0),err))}|P_x_1e12={out(results[name][0])}|P_y_1e12={out(results[name][1])}|PASS')
    assert results['phase_x'][0][1]<results['control'][0][0]
    assert results['phase_y'][1][1]<results['control'][1][0]
    assert results['phase_x'][1]==results['phase_y'][0]
    assert results['swap']==results['control']
    print('CONTROL|exchange_is_symmetry|phase_reflection_changes_physical_Wilson_channel|PASS')
    print('SCOPE|full_fixed_graph_SU2_Hamiltonian|Taylor_remainder_certified|not_spatial_locality_or_continuum')
if __name__=='__main__':main()
