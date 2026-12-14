# Sanity test (exact Fractions) of the lemma "a box containing K": after a transient, orbits stay in B=[-7.5,5.1]x[-140,60]; record tightest extent.
import random
from fractions import Fraction as F
x=F(4,5); g=F(1,2)
random.seed(5)
wmin=umin=10**9; wmax=umax=-10**9; viol=0
for trial in range(200):
    w=F(random.randint(-4000,4000),100); u=F(random.randint(-40000,40000),100)
    for n in range(6000):
        q=1 if w+g*u+x>=0 else -1
        w=w+x-q; u=u+w
        if n>3000:
            wmin=min(wmin,w); wmax=max(wmax,w); umin=min(umin,u); umax=max(umax,u)
            if not (F(-15,2)<=w<=F(51,10) and -140<=u<=60): viol+=1
print("violations",viol,"extent after transient: w",float(wmin),float(wmax),"u",float(umin),float(umax))
