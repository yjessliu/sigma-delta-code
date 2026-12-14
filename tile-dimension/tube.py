# Exact check of the tube dynamics used in the proof (x=4/5, gamma=1/2, r = 1/10 + t, |t| <= t1).
# Cycle positions p=0..19 with line j_p and centre c_p; a point of "position p, height y" is (w,u)=(r+j_p/5, c_p+y).
# Claims checked (all maps are affine; branch regions are half-planes in (y,t), so corners suffice):
#  N : for p not in {0,9,19} and y in the stated height range H_p, all |t|<=t1: one fixed branch, image = (p+1, y+t).
#  p=0 : plus iff y >= -2t ; plus image (1, y+t) ; minus image (11, y+t)                       [E1]
#  p=9 : plus iff y >= 0.7-2t ; minus image (10, y+t) ; plus image (0, y+t-2)                    [E2]
#  p=19: plus iff y >= -1.3-2t ; plus image (0, y+t) ; minus image (10, y+t+2)                   [E3]
from fractions import Fraction as F
x=F(4,5); g=F(1,2); d=F(1,5)
cyc=[(-5,F(1,5)),(-6,F(-9,10)),(3,F(-1,5)),(2,F(3,10)),(1,F(3,5)),(0,F(7,10)),(-1,F(3,5)),(-2,F(3,10)),(-3,F(-1,5)),(-4,F(-9,10)),
     (5,F(1,5)),(4,F(11,10)),(3,F(9,5)),(2,F(23,10)),(1,F(13,5)),(0,F(27,10)),(-1,F(13,5)),(-2,F(23,10)),(-3,F(9,5)),(-4,F(11,10))]
t1=F(1,100)
# height ranges: L positions 1..10: [-10 t1, 0.7+10 t1]; H positions 11..19 and p=0: [-1.3-10 t1, 0.7+10 t1]
def rng(p):
    if 1<=p<=10: return (-10*t1, F(7,10)+10*t1)
    return (F(-13,10)-10*t1, F(7,10)+10*t1)
def ell(j,u,t): return (F(1,10)+t+j*d)+g*u+x          # threshold function w + gamma u + x
def image(j,u,t,sgn):
    if sgn>0: j2=j-1
    else: j2=j+9
    return j2, u+(F(1,10)+t+j2*d)
def locate(j2,u2,t):
    # express (j2,u2) as (p, y+t+k) relative to the cycle centres: return list of (p, (u2 - c_p) - t)
    return [(p,(u2-c)-t) for p,(jj,c) in enumerate(cyc) if jj==j2]
ok=True
for p,(j,c) in enumerate(cyc):
    ylo,yhi=rng(p)
    corners=[(y,t) for y in (ylo,yhi) for t in (-t1,t1)]
    signs=[ell(j,c+y,t)>=0 for y,t in corners]
    if p in (0,9,19):
        # exact threshold position in y: ell(j,c+y,t)=0  <=>  y = y0 - 2t
        y0 = -(F(1,10)+j*d+x)/g - c     # at t=0
        print(f"p={p} line {j}: threshold at y = {y0} - 2t")
        for sgn in (1,-1):
            # image of a generic point: compute offset of image relative to target centre
            j2,u2=image(j,c,F(0),sgn)
            print("    branch",'+' if sgn>0 else '-',"-> line",j2," offsets (target p, y-shift beyond y+t):",[(q,str(off)) for q,off in locate(j2,u2,F(0))])
    else:
        if len(set(signs))!=1: ok=False; print("BRANCH NOT CONSTANT at p",p)
        sgn=1 if signs[0] else -1
        j2,u2=image(j,c,F(0),sgn)
        offs=[(q,off) for q,off in locate(j2,u2,F(0)) if q==(p+1)%20]
        good = len(offs)==1 and offs[0][1]==0
        if not good: ok=False
        # margin: min |ell| over the corner box
        marg=min(abs(ell(j,c+y,t)) for y,t in corners)
        print(f"p={p} line {j}: branch {'+' if sgn>0 else '-'} constant on y in [{float(ylo):.3f},{float(yhi):.3f}], |t|<={t1}; image = (p+1, y+t): {good}; min|ell| at corners {float(marg):.3f}")
print("ALL NORMAL-STEP CLAIMS:",ok)
