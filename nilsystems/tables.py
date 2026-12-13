"""Supports, in the note "nilsystems": Example "The headline input" (input range, first five steps from reset), Example
"Torus coordinates along the headline orbit" (h(n theta) and the two torus columns), Example "A chirp from reset"
(input range, first five steps), the Bessel bound 0.2 + 6.18/x <= 0.448 at x >= 25, and 5 + pi^2/6; the
Introduction's orbit of the greedy rule at constant input 1/2 from reset (exact fractions, with a check of
x_n - q_n = u_{n+1} - 2u_n + u_{n-1}); Example "A chirp with a third harmonic" (input range, |w| = 0.015*sqrt(3)).
Uses mpmath at 40 digits."""
from mpmath import mp, mpf, sqrt, cos, pi, exp, floor, besselj, findroot, binomial
mp.dps=40
def sgn(s): return 1 if s>=0 else -1
c=(sqrt(2)-1)/20; ct=(1+c)/2
print("c",mp.nstr(c,8),"ct",mp.nstr(ct,8))
th=[(sqrt(5)-1)/2, sqrt(5)-2, mpf(1)/3]; a=[mpf('0.012'),mpf('0.006'),mpf('0.005')]
print("range",mp.nstr(c-sum(a),8),mp.nstr(c+sum(a),8))
def x_tone(n): return c+sum(a[j]*cos(2*pi*n*th[j]) for j in range(3))
def run(xf,N=5,g=1):
    w=u=mpf(0); rows=[]
    for n in range(N):
        x=xf(n); s=w+g*u+x; q=sgn(s); w=w+x-q; u=u+w
        rows.append((n,x,s,q,w,u))
    return rows
for r in run(x_tone): print("tone",r[0],*[mp.nstr(v,6) if not isinstance(v,int) else v for v in r[1:]])
# h(phi)= sum Re(A_j e(phi_j)), A_j = a_j/(z_j-1)
from mpmath import mpc, expj
def e(t): return expj(2*pi*t)
def h(n): return sum((a[j]/(e(th[j])-1)*e(n*th[j])).real for j in range(3))
w=u=mpf(0)
ws=[mpf(0)]
for r in run(x_tone): ws.append(r[4])
for n in range(5):
    wt=(ws[n]-h(n))%2; pred=(ws[0]-h(0)+2*n*ct)%2
    print("torus",n,mp.nstr(ws[n],6),mp.nstr(h(n),6),mp.nstr(wt,7),mp.nstr(pred,7))
beta=(sqrt(5)-1)/2; ach=mpf(1)/50
def x_chirp(n): return c+ach*cos(2*pi*beta*binomial(n,2))
print("chirp range",mp.nstr(c-ach,6),mp.nstr(c+ach,6))
for r in run(x_chirp): print("chirp",r[0],*[mp.nstr(v,6) if not isinstance(v,int) else v for v in r[1:]])
# Bessel bound
import math
print("bessel",0.2+12/(2*math.pi*math.sin(2*math.pi*0.05)*25), 12/(2*math.pi*math.sin(0.1*math.pi)), math.sin(0.1*math.pi))
print("5+pi^2/6",5+math.pi**2/6)
print("---6dp")
for name,xf in (("tone",x_tone),("chirp",x_chirp)):
    for r in run(xf): print(name,r[0]," ".join(("%+d"%v) if isinstance(v,int) else mp.nstr(v,12,min_fixed=-5,max_fixed=5) for v in r[1:]))
# --- Introduction, "What the converter is": greedy rule, constant input x = 1/2, from reset; exact rationals.
from fractions import Fraction as Fr
w=u=Fr(0); up=Fr(0); bits=[]; x=Fr(1,2)   # up = u_{n-1}, with the convention u_{-1} = u_0 - w_0 = 0
for n in range(8):
    s=w+u+x; q=1 if s>=0 else -1; wn=w+x-q; un=u+wn
    # noise shaping: x_n - q_n = u_{n+1} - 2 u_n + u_{n-1}
    assert x-q==un-2*u+up
    print("intro",n,s,q,wn,un); bits.append(q); up=u; w,u=wn,un
print("intro back at reset:",(w,u)==(0,0)," bits",bits," mean",Fr(sum(bits),8))
# --- Example "A chirp with a third harmonic": input range and the surviving coefficient after the difference by V_{1/3}
cH=(sqrt(2)-1)/20
print("harm range",mp.nstr(cH-mpf('0.02'),6),mp.nstr(cH+mpf('0.02'),6))
print("harm |e(1/3)-1|",mp.nstr(abs(e(mpf(1)/3)-1),8),"|e(3/3)-1|",mp.nstr(abs(e(1)-1),3),
      "|w| = 0.015|e(1/3)-1|",mp.nstr(mpf('0.015')*abs(e(mpf(1)/3)-1),6),"e(1/2)-1 =",mp.nstr((e(mpf(1)/2)-1).real,3),mp.nstr((e(mpf(3)/2)-1).real,3))
