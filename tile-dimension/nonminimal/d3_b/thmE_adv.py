# Adversarial test of Theorem A(a*)-(c) of the note (two-sided regularity) in d=1, L=1, S = rotation by irrational alpha (minimal).
# Gamma = random union of k intervals [c_i,c_{i+1}) + n_i (exact 1-tile); T = Lemma R map on Gamma, RANDOM branches
# outside Gamma (random cut points, random integer shifts). Checks, with tolerance 1e-9:
#  Step 1 of (a): p in dK, y = A_i^{-1}p in K ∩ cl(int Omega_i)  =>  y in E* ∪ dK
#  (a): every p in dK has a backward chain reaching E*∩K within N steps (records max N); chains in dK\E* are finite
#  (b): E*∩K ⊂ dK ∪ U_i A_i^{-1}(dK)
# Control: 2-tile Gamma=[0,2) with random "which copy" set F (1D Prop M): (b) should FAIL; counts detections.
import random, math, time
random.seed(3); t0=time.time(); tol=1e-9
def build_pieces(Gam, alpha, W, outside_rand=True):
    # Gam: list of [lo,hi) intervals (disjoint), an exact 1-tile mod Z. returns sorted list (lo,hi,tau) covering [-W,W]
    ends=sorted(set(e for I in Gam for e in I))
    def rep_shift(x):  # z with x - z in Gamma
        for (lo,hi) in Gam:
            m=math.floor(x-lo)  # try shifts so that x-m in [lo,hi)
            for z in (m-1,m,m+1):
                if lo-tol*0<=x-z<hi: return z
        raise Exception("not a tile")
    pieces=[]
    for (lo,hi) in Gam:
        cuts={lo,hi}
        for e in ends:
            for m in range(-60,61):
                c=e+m-alpha
                if lo<c<hi: cuts.add(c)
        cs=sorted(cuts)
        for u,v in zip(cs,cs[1:]):
            if v-u<1e-12: continue
            z=rep_shift((u+v)/2+alpha); pieces.append((u,v,alpha-z))
    # outside Gamma within [-W,W]
    gaps=[]; cur=-W
    for (lo,hi) in sorted(Gam):
        if lo>cur: gaps.append((cur,lo))
        cur=max(cur,hi)
    if cur<W: gaps.append((cur,W))
    for (u,v) in gaps:
        cs=sorted([u,v]+([random.uniform(u,v) for _ in range(random.randint(0,3))] if outside_rand else []))
        for a,b in zip(cs,cs[1:]): pieces.append((a,b,alpha-random.randint(-2,2)))
    pieces.sort()
    # merge adjacent equal tau
    out=[]
    for p in pieces:
        if out and abs(out[-1][1]-p[0])<tol and abs(out[-1][2]-p[2])<tol: out[-1]=(out[-1][0],p[1],p[2])
        else: out.append(p)
    return out
def analyse(Gam, alpha, pieces, maxdepth=60):
    # K = closure of Gamma; dK = endpoints of merged closed intervals
    Ks=[]
    for lo,hi in sorted(Gam):
        if Ks and lo<=Ks[-1][1]+tol: Ks[-1]=(Ks[-1][0],max(Ks[-1][1],hi))
        else: Ks.append((lo,hi))
    dK=[e for I in Ks for e in I]
    inK=lambda x: any(lo-tol<=x<=hi+tol for lo,hi in Ks)
    indK=lambda x: any(abs(x-e)<tol for e in dK)
    Estar=[pieces[i][1] for i in range(len(pieces)-1) if abs(pieces[i][1]-pieces[i+1][0])<tol and abs(pieces[i][2]-pieces[i+1][2])>tol]
    inE=lambda x: any(abs(x-e)<tol for e in Estar)
    taus=sorted(set(round(p[2],12) for p in pieces))
    def preim(p):  # (y, tau) with y = p - tau in K ∩ closure of a piece with that tau
        res=[]
        for (lo,hi,t) in pieces:
            y=p-t
            if lo-tol<=y<=hi+tol and inK(y): res.append(y)
        return res
    step1_bad=0; maxN=0; a_bad=0
    for p in dK:
        # BFS over chains staying in dK \ E*
        frontier=[p]; depth=0; reached=False
        while frontier and depth<maxdepth:
            nxt=[]
            for q in frontier:
                for y in preim(q):
                    if not (inE(y) or indK(y)): step1_bad+=1
                    if inE(y): reached=True
                    elif indK(y): nxt.append(y)
            depth+=1; frontier=nxt
            if reached and not frontier: break
        if frontier: a_bad+=1   # chain inside dK\E* longer than maxdepth
        if not reached: a_bad+=1
        maxN=max(maxN,depth)
    b_bad=0
    for y in Estar:
        if not inK(y) or indK(y): continue
        if not any(indK(y+t) for t in taus): b_bad+=1
    return step1_bad,a_bad,b_bad,maxN,len(Estar)
alpha=math.sqrt(2)-1
tot=[0,0,0]; worstN=0; n=0
for inst in range(400):
    k=random.randint(1,5); cs=sorted(random.random() for _ in range(k-1)); cs=[0.0]+cs+[1.0]
    Gam=[(cs[i]+s,cs[i+1]+s) for i in range(k) for s in [random.randint(-3,3)]]
    pieces=build_pieces(Gam,alpha,W=12)
    s1,a,b,N,ne=analyse(Gam,alpha,pieces)
    tot[0]+=s1; tot[1]+=a; tot[2]+=b; worstN=max(worstN,N); n+=1
print(f"1-tiles: {n} instances; Step1 violations {tot[0]}, (a) violations {tot[1]}, (b) violations {tot[2]}, max chain depth {worstN}")
# control: 2-tile [0,2), T(v) = frac(v+alpha) + e(v)
det=0
for inst in range(100):
    Fc=sorted(random.random() for _ in range(2*random.randint(1,3)))
    inF=lambda x: sum(c<=x for c in Fc)%2==1
    pieces=[]
    for copy in (0,1):
        cuts=sorted(set([0.0,1.0,1-alpha]+[c for c in Fc]))
        for u,v in zip(cuts,cuts[1:]):
            m=(u+v)/2; r=(m+alpha)%1; e=(0 if inF(m) else 1) if copy==0 else (1 if inF(m) else 0)
            pieces.append((u+copy,v+copy,(r+e)-(m+copy)))
    pieces=[(-12,0,alpha)]+sorted(pieces)+[(2,12,alpha)]
    out=[]
    for p in pieces:
        if out and abs(out[-1][1]-p[0])<tol and abs(out[-1][2]-p[2])<tol: out[-1]=(out[-1][0],p[1],p[2])
        else: out.append(p)
    _,_,b,_,_=analyse([(0.0,2.0)],alpha,out)
    det+= (b>0)
print(f"control 2-tiles: (b) failure detected in {det}/100 instances (expected: most)")
print("runtime %.1fs"%(time.time()-t0))
