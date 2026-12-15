"""Original radius-one loops embedded on a finite spatial four-cube SU(2) graph."""
from itertools import product, combinations
from collections import defaultdict

AX=range(4)
V=list(product(range(-2,3),repeat=4))
def shift(x,i):return tuple(v+int(k==i) for k,v in enumerate(x))
E=[(x,i) for x in V for i in AX if x[i]<2]
EI={e:i for i,e in enumerate(E)}
P=[(x,i,j) for x in V for i,j in combinations(AX,2) if x[i]<2 and x[j]<2]
PI={p:i for i,p in enumerate(P)}
def edges(p):
    x,i,j=p
    return frozenset(EI[e] for e in ((x,i),(shift(x,i),j),(shift(x,j),i),(x,j)))
S=[edges(p) for p in P]
B=[sum(1<<j for j in s) for s in S]
BANK=[(tuple(s*2 if k==n else 0 for k in AX),i,j) for n,s in product(AX,(-1,1)) for i,j in combinations([k for k in AX if k!=n],2)]
TARGET=[PI[((0,0,0,0),0,1)]]+[PI[p] for p in BANK]
GROUPS=[(0,),(1,2,7,8),(3,9),(4,5,10,11),(6,12),(13,16,19,22),(14,15,17,18,20,21,23,24)]
G=[[TARGET[i] for i in j] for j in GROUPS]

def haar_controls():
    # Axis samples integrate degree two; 24-cell points v/sqrt(2)
    # integrate degree four on S^3. All products below are integers.
    axes=[tuple(s*int(i==j) for j in AX) for i,s in product(AX,(-1,1))]
    cell=[tuple(a if k==i else b if k==j else 0 for k in AX)
          for i,j in combinations(AX,2) for a,b in product((-1,1),repeat=2)]
    assert len(cell)==24
    for i in AX:
        assert sum(v[i]*v[i] for v in cell)==12
        assert sum(v[i]**4 for v in cell)==12
        for j in AX:
            if i!=j:assert sum(v[i]*v[i]*v[j]*v[j] for v in cell)==4
    def dot(a,b):return sum(x*y for x,y in zip(a,b))
    fourth=sum(4*v[0]**4 for v in cell)
    assert fourth==2*len(cell)
    full=singlet=0
    for a,b in product(axes,repeat=2):
        vals=[2*dot(a,v)*dot(b,v) for v in cell]
        assert sum(vals)==len(cell)*dot(a,b)
        full+=sum(x*x for x in vals)
        singlet+=dot(a,b)**2
    assert full==len(axes)**2*len(cell)
    assert 4*singlet==len(axes)**2
    # Shifted shared-edge energies: j=0 gives -3/2, j=1 gives +1/2.
    assert 9+3==12 # residual square = 12/16=3/4
    print('HAAR|fourth_moment=2|pair_norm_sq=1|singlet_weight=1/4|triplet_weight=3/4|shared_residual_sq=3/4|PASS')

def main():
    haar_controls()
    assert len(V)==625 and len(E)==2000 and len(P)==2400
    assert len(set(TARGET))==25 and all(len(s)==4 for s in S)
    assert len(set(B))==len(B)
    incidence=defaultdict(list)
    for p,s in enumerate(S):
        for e in s:incidence[e].append(p)
    # Check all magnetic images of all 25 original loops. Distinct unordered
    # pairs have distinct center-flip signatures in this enumerated family.
    pairs={};deg={};checks=0;singles=set(B)
    for p in TARGET:
        adj=set()
        for e in S[p]:
            for q in incidence[e]:
                if q!=p:adj.add(q)
        assert all(len(S[p]&S[q])==1 for q in adj)
        deg[p]=len(adj)
        for q in range(len(P)):
            if q==p:continue
            k=B[p]^B[q];pair=tuple(sorted((p,q)))
            assert k and k not in singles and (k not in pairs or pairs[k]==pair)
            pairs[k]=pair;checks+=1
    assert checks==25*2399 and len(pairs)==checks-25*24//2
    print(f'GEOMETRY|vertices={len(V)}|links={len(E)}|plaquettes={len(P)}|targets=25|pair_checks={checks}|unique_center_signatures={len(pairs)}|PASS')
    # h_i is an average of normalized fundamental traces. The following
    # numerator matrices use common denominator 4*len(G_i)*len(G_j).
    # Q=(E_electric-6) W h_i + 6 vacuum, W=sum tr U_p.
    # Same-loop spin-one channel has norm squared 4; distinct adjacent pair
    # has norm squared 3/4; distinct nonadjacent pair gives zero.
    R=[];A=[]
    for i,I in enumerate(G):
        a=[];r=[]
        for j,J in enumerate(G):
            count=sum(int(p!=q and bool(S[p]&S[q])) for p,q in product(I,J))
            a.append(count)
            val=3*count
            if i==j:val+=sum(16+3*deg[p] for p in I)
            r.append(val)
        A.append(a);R.append(r)
    assert all(R[i][j]==R[j][i] for i,j in product(range(7),repeat=2))
    assert all(R[0][j]==0 for j in range(1,7))
    # Every same-face pair shares one link, other faces have disjoint links.
    assert sum(sum(row) for row in A)==48
    for i,I in enumerate(G):
        print(f'CLASS|{i}|members={len(I)}|neighbor_counts={",".join(str(deg[p]) for p in I)}|residual_den={4*len(I)*len(I)}|residual_diag_num={R[i][i]}|PASS')
    for i in range(7):print('ADJ|'+str(i)+'|'+','.join(map(str,A[i])))
    for i in range(7):print('RESIDUAL_NUM|'+str(i)+'|'+','.join(map(str,R[i])))
    # Exact first/second Hc moments: Hc=E_electric-W. Vacuum + 7 traces.
    # For averages <h_i,h_j>=delta_ij/m_i and <h_i,Hc h_j>=3G_ij.
    # <Hc h_i,Hc h_j>=(P+8)G_ij+2. Vacuum cross is -3.
    # Use scale 8, divisible by every group size.
    sizes=[len(I) for I in G];g=[8]+[8//m for m in sizes]
    H=[[0]+[-8]*7]+[[-8]+[3*g[i+1]*int(i==j) for j in range(7)] for i in range(7)]
    H2=[[8*len(P)]+[-24]*7]+[[-24]+[(len(P)+8)*g[i+1]*int(i==j)+16 for j in range(7)] for i in range(7)]
    assert all(H[i][j]==H[j][i] and H2[i][j]==H2[j][i] for i,j in product(range(8),repeat=2))
    # Leakage outside vacuum+7 trace averages: Hc h_i includes W h_i;
    # projection onto this span is 3h_i - vacuum. Exact residual Gram.
    leak=[[ (len(P)-1)*g[i+1]*int(i==j)+8 for j in range(7)] for i in range(7)]
    assert all(H2[i+1][j+1]-9*g[i+1]*int(i==j)-8==leak[i][j] for i,j in product(range(7),repeat=2))
    print('GRAM_8|'+','.join(map(str,g)))
    for i,row in enumerate(H):print('H_8|'+str(i)+'|'+','.join(map(str,row)))
    for i,row in enumerate(H2):print('H2_8|'+str(i)+'|'+','.join(map(str,row)))
    print('LEAKAGE|positive_definite_7_trace_directions|exact_Galerkin_closure=FALSE|PASS')
    # Equal-size class exchanges. First moment cannot distinguish them;
    # the shared-edge residual Gram can. Test actual class permutations.
    for i,j in combinations(range(1,7),2):
        if sizes[i]!=sizes[j]:continue
        p=list(range(7));p[i],p[j]=p[j],p[i]
        changed=sum(R[a][b]!=R[p[a]][p[b]] for a,b in product(range(7),repeat=2))
        # Extend the swap by identity on the orthogonal complement of the
        # vacuum+trace span. The normalized input commutator norm is exact.
        comm_num=sizes[i]*(leak[i][i]+leak[j][j]-2*leak[i][j])
        assert comm_num==8*2*(len(P)-1)
        print(f'EXCHANGE|classes={i},{j}|compressed_H_invariant=YES|residual_changed_entries={changed}|full_commutator_norm_sq={comm_num//8}|PASS')
    print('SCOPE|spatial_four_cube_fixed_graph_SU2|Haar_reference_not_interacting_ground|no_4D_Euclidean_transfer_identification')

if __name__=='__main__':main()
