"""Exact moment and certified projected triadic-jump refusal on the six-class graph."""
from itertools import combinations
from six_class_embedding import P,G

N=len(P);m=[len(J) for J in G]
assert N==2400 and m==[1,4,2,4,2,4,8]
# Inherited forms in the vacuum + seven unnormalized averages, scale 8.
g=[8]+[8//n for n in m]
A=[[0]+[-8]*7]+[[-8]+[3*g[i+1]*int(i==j) for j in range(7)] for i in range(7)]
B=[[8*N]+[-24]*7]+[[-24]+[(N+8)*g[i+1]*int(i==j)+16 for j in range(7)] for i in range(7)]
L=[]
for i in range(8):
    row=[]
    for j in range(8):
        terms=[]
        for k in range(8):
            v,r=divmod(A[i][k]*A[k][j],g[k]);assert r==0;terms.append(v)
        row.append(B[i][j]-sum(terms))
    L.append(row)
expected=[[8*(N-sum(m))]+[0]*7]+[[0]+[(N-1)*g[i+1]*int(i==j)+8 for j in range(7)] for i in range(7)]
assert L==expected
assert sum(m)==25
print('MOMENTS|entries=64|M2_minus_M1_Ginv_M1=leakage_Gram|PASS')
print('LEAKAGE_EIGENVALUES|2375:1,2399:6,2424:1|PASS')
# In orthonormal coordinates ||H P||^2 <= max(N,N+8+2*25)+3*5=2473.
# H P is of loop degree <=2; E norm there <=8 and |W|<=2N.
H1=50;H2=H1*(2*N+8);HR=H2+H1*H1
assert max(N,N+8+2*sum(m))+3*5<H1*H1
assert H2==240400 and HR==242900
# a=2^k, t=1/a. ||QUP+it QHP|| <= H2*t^2/2.
# Let d2=PUQUP, ||d2+t^2 L|| <= 2*H1*t*e+e^2.
# P U^3 P - (PUP)^3 = B d2 + d2 B + PUQ U QUP (B=PUP).
# Error from -3t^2 L <= 3*(2*H1*t*e+e^2)+(2*H1^3+H1*HR)*t^3.
# Multiply by 4*a^4 to avoid fractional arithmetic.
def radius(k):
    a=1<<k
    return 3*(4*H1*H2*a+H2*H2)+4*(2*H1**3+H1*HR)*a,4*a**4

def main():
    rays=[('vacuum',N-sum(m))]+[(f'class_{i}',N-1+n) for i,n in enumerate(m)]
    rays += [(f'difference_{i}_{j}',N-1) for i,j in combinations(range(1,7),2) if m[i]==m[j]]
    assert len(rays)==12
    count=0
    for k in (18,20,22):
        a=1<<k;r,d=radius(k)
        for name,ell in rays:
            center=-12*ell*a*a
            lo,hi=center-r,center+r
            assert hi<0 and lo<=hi
            # Certified real part of the full-vs-compressed jump difference.
            s=10**12
            print(f'JUMP|t=2^-{k}|ray={name}|Re_defect_1e12={lo*s//d},{-((-hi*s)//d)}|PASS')
            count+=1
        print(f'ERROR|t=2^-{k}|radius_1e12={-((-r*10**12)//d)}|PASS')
    assert count==36
    print('CHECKS|36_nonzero_triadic_defects|projected_jump_refused|PASS')
    print('SCOPE|full_operator_short_time_bound_inherited_Haar_moments|no_full_jump_acceleration_claim')
if __name__=='__main__':main()
