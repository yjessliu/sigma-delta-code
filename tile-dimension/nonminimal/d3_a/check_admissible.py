# Exact check (integer/combinatorial) of the claim in PROOFS P4(ii): for eventually periodic 0-1 sequences
# v = p q^omega (|p|<=6, 1<=|q|<=6), "all tails starting with 1 are lexicographically < (110)^omega"
# iff "no factor 111 and no tail equal to (110)^omega". Exhaustive over this finite family.
from itertools import product
def tails_ok(p,q):
    L=len(p)+len(q)*3+30; s=(p+q*200)[:L+60]
    per=lambda i: [(1,1,0)[(k)%3] for k in range(60)]
    for i in range(len(p)+len(q)+1):
        if s[i]!=1: continue
        t=s[i:i+60]; ref=per(0)
        if t>=ref[:len(t)]:  # compare first 60 symbols; equality on 60 symbols of eventually periodic seq of period<=6 means equal
            return False
    return True
def noll(p,q):
    s=p+q*40
    if any(s[i:i+3]==[1,1,1] for i in range(len(s)-2)): return False
    for i in range(len(p)+len(q)+1):
        if s[i:i+60]==[(1,1,0)[k%3] for k in range(len(s[i:i+60]))] and len(s[i:])>=60: return False
    return True
bad=0;n=0
for lp in range(0,7):
  for lq in range(1,7):
    for p in product([0,1],repeat=lp):
      for q in product([0,1],repeat=lq):
        n+=1
        if tails_ok(list(p),list(q))!=noll(list(p),list(q)): bad+=1
print("cases",n,"mismatches",bad)
