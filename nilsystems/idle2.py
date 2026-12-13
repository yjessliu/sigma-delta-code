"""Supports: Example "Idle tones, observed" of the note "nilsystems" (floating-point orbit, phases computed exactly):
moduli of (1/N) sum y_n e(-n c~) for y_n = error and y_n = e(w_n/2), tone and chirp inputs, N = 1e4, 1e6, 2e6.
Printed values in the note: tone 0.33/0.32/0.32 and 0.9997; chirp 0.07/0.013/<0.003 and 0.18/0.038/0.005.
Runs about 1-2 minutes."""
import math
from decimal import Decimal, getcontext
getcontext().prec=50
B=(Decimal(5).sqrt()-1)/2
c=(math.sqrt(2)-1)/20; ct=(1+c)/2; a=0.02
def run(kind,N,chk):
    w=u=0.0; Se=0j; Sw=0j; out={}
    for n in range(N):
        if kind=='tone': ph=float((B*n)%1)
        else: ph=float((B*(n*(n-1)//2))%1)
        x=c+a*math.cos(2*math.pi*ph)
        s=w+u+x; q=1.0 if s>=0 else -1.0
        w=w+x-q; u=u+w
        ang=2*math.pi*((n*ct)%1.0)
        z=complex(math.cos(ang),-math.sin(ang))
        Se+=(x-q)*z; Sw+=complex(math.cos(math.pi*w),math.sin(math.pi*w))*z
        if n+1 in chk: out[n+1]=(abs(Se)/(n+1),abs(Sw)/(n+1))
    return out
chk=(10**4,10**6,2*10**6)
for k in ('tone','chirp'):
    for N,v in run(k,2*10**6,chk).items(): print(k,N,'%.5f %.5f'%v,flush=True)
