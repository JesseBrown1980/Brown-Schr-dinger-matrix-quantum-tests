"""Exact single-excitation class-register freeze/swap/replay (model, not YM evolution)."""
from itertools import combinations
from math import gcd
from hashlib import sha256
from pathlib import Path

# Mask-zero rational centers, 10^-12 units, from Yang-Mills PR245.
# Original full receipt SHA256: 70ca9a1104ac2a955c6c22f776b77c66bb4262bd9bb4ca4bc5592605a5014607.
M=((93703944518,1798342,0,77880845,0,45888075,856727),
   (1798342,24502356416,2177587426,237677,115578,222598,336720),
   (0,2177587426,46827672009,15071,714866,-4,272851),
   (77880845,237677,15071,24504637620,2177687933,2604333,386961),
   (0,115578,714866,2177687933,46827672009,-54,2554080),
   (45888075,222598,-4,2604333,-54,23414193437,1088851502),
   (856727,336720,272851,386961,2554080,1088851502,12251867347))
assert all(M[i][j]==M[j][i] for i in range(7) for j in range(7))
assert M[0][2]==M[0][4]==0
D=2*max(abs(M[i][j]) for i,j in combinations(range(7),2))
# A chosen exchange-gate parametrization; no physical time calibration.
G=[]
for i,j in combinations(range(7),2):
    n=M[i][j]
    if not n:continue
    g=gcd(abs(n),D);n,d=n//g,D//g
    a,b,c=d*d-n*n,2*n*d,d*d+n*n
    assert a*a+b*b==c*c and c>0
    G.append((i,j,a,b,c))
assert len(G)==19

def norm(v):return sum(a*a+b*b for a,b in v)
def scale(v,c):return [(a*c,b*c) for a,b in v]
def gate(v,g,inv=False):
    i,j,a,b,c=g
    if inv:b=-b
    x,y=v[i];z,w=v[j];u=scale(v,c)
    u[i]=(a*x-b*w,a*y+b*z);u[j]=(a*z-b*y,a*w+b*x)
    assert norm(u)==c*c*norm(v)
    return u

def apply(v,gs,inv=False):
    for g in gs:v=gate(v,g,inv)
    return v

def perm(v,p):
    out=[(0,0)]*7
    for i,j in enumerate(p):out[j]=v[i]
    return out

def pmap(swaps):
    p=list(range(7))
    for i,j in swaps:p[i],p[j]=p[j],p[i]
    assert p[0]==0 and sorted(p)==list(range(7))
    return p

def transported(gs,p):return [(p[i],p[j],a,b,c) for i,j,a,b,c in gs]
def dot(v,w):return (sum(a*c+b*d for (a,b),(c,d) in zip(v,w)),sum(a*d-b*c for (a,b),(c,d) in zip(v,w)))
def fidelity(v,w):
    a,b=dot(v,w);return a*a+b*b,norm(v)*norm(w)
def occ(v,i):a,b=v[i];return a*a+b*b,norm(v)
def ratio(n,d,s=10**9):return n*s//d,-((-n*s)//d)
def overlap(v,w):
    n,d=fidelity(v,w);return n==d

def reduced(v,keep):
    # Unnormalized one-excitation reduced density: vacuum weight + coherences.
    vacuum=sum(a*a+b*b for i,(a,b) in enumerate(v) if i not in keep)
    return vacuum,tuple((v[i][0]*v[j][0]+v[i][1]*v[j][1],v[i][1]*v[j][0]-v[i][0]*v[j][1]) for i in keep for j in keep)

def purity(v,i):
    n,d=occ(v,i);return n*n+(d-n)*(d-n),d*d

def digest(v):return sha256(';'.join(f'{a:x},{b:x}' for a,b in v).encode()).hexdigest()

def main():
    # Five frames; cuts after one frame, in the middle of frame 2, after two frames.
    path=G*5;cuts=(19,28,38)
    pairs=[((i,j),) for i,j in combinations(range(1,7),2)]
    swaps=pairs+[((2,3),(4,5))]
    all_changed=source_changed=0;count=0;maxrow=None
    amps=[]
    for name,start in [('source',[(1,0)]+[(0,0)]*6),('coherent35',[(0,0),(0,0),(0,0),(3,0),(0,0),(0,4),(0,0)])]:
        baseline=apply(start,path)
        for cut in cuts:
            f=apply(start,path[:cut]);suffix=path[cut:]
            assert apply(f,suffix)==baseline
            for ss in swaps:
                p=pmap(ss);moved={i for pair in ss for i in pair};keep=[i for i in range(7) if i not in moved]
                edited=perm(f,p)
                assert norm(edited)==norm(f) and perm(edited,p)==f
                assert reduced(edited,keep)==reduced(f,keep)
                assert occ(edited,0)==occ(f,0)
                out=apply(edited,suffix)
                assert norm(out)==norm(baseline)
                # Passive relabel: permute state AND subsequent gates; exactly covariant.
                passive=apply(edited,transported(suffix,p));assert passive==perm(baseline,p)
                # Replay echo: invert suffix, undo physical exchange, invert prefix.
                rev=apply(out,reversed(suffix),True);assert overlap(rev,edited)
                restored=apply(perm(rev,p),reversed(path[:cut]),True);assert overlap(restored,start)
                fnum,fden=fidelity(out,baseline);changed=fnum!=fden
                sn,sd=occ(out,0);bn,bd=occ(baseline,0)
                change=sn*bd-bn*sd;den=sd*bd
                all_changed+=changed;source_changed+=change!=0;count+=1
                key='+'.join(f'{i}-{j}' for i,j in ss)
                row=f'{name}|cut={cut}|swap={key}|fid_1e9={ratio(fnum,fden)}|source_1e9={ratio(sn,sd)}|control_1e9={ratio(bn,bd)}|delta_1e9={ratio(change,den)}|purity_source_1e9={ratio(*purity(out,0))}'
                print(row)
                if name=='source' and cut==28 and (maxrow is None or abs(change)*maxrow[1]>abs(maxrow[0])*den):maxrow=(change,den,row)
                # Full exact numerator state; common norm recorded for independent replay.
                amps.append(f'{name}|{cut}|{key}|norm={norm(out):x}|'+ ';'.join(f'{a:x},{b:x}' for a,b in out))
    print(f'CHECKS|branches={count}|changed_rays={all_changed}|source_changed_after_resume={source_changed}|remote_density=PASS|passive_relabel=PASS|echo=PASS|norm=PASS')
    print('MAX_SOURCE_CUT28|'+maxrow[2])
    p=Path(__file__).with_name('freeze_swap_amplitudes.hbp');p.write_text('\n'.join(amps)+'\n')
    print('AMPLITUDE_SHA256|'+sha256(p.read_bytes()).hexdigest())
    print('SCOPE|chosen_7_mode_single_excitation_quantum_circuit|no_physical_YM_time_or_spatial_signal_claim')

if __name__=='__main__':main()
