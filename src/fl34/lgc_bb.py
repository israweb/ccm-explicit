# Rigorous (Arb) branch-and-bound for sup over (a,s) of LG constants.  t=1/s.
import heapq, json, sys
from flint import arb, ctx
ctx.prec = 100
AMAX = 0.4501   # dyadic-exact float; a=chi/c^2 <= 0.450017 for all c>=20 (see lgc_eps.py)
def box(lo, hi):
    return arb((lo+hi)/2, (hi-lo)/2)   # exact dyadics -> ball contains [lo,hi]
def up(x):  # rigorous upper bound (float, rounded up with safety margin)
    if not x.is_finite(): return 1e300
    return float(x.upper())*(1+1e-12)+1e-300
def p15(x): return x*x.sqrt()
def p25(x): return x*x*x.sqrt()
# functions of (a,s); s=1/t in (0,s_max]
def U4(a, s):   # t^4 |c m (p m')'|
    s2 = s*s
    num = (6*a-2) + (3-10*a-a*a)*s2 + (2*a+2*a*a)*s2*s2
    den = 4*p25(1-a*s2)*p15(1-s2)
    return (num/den).abs_upper()
def KAP(a, s):  # c*kappa
    s2 = s*s
    return s*(2-(1+a)*s2)/(2*(1-s2).sqrt()*p15(1-a*s2))
def RHO(a, s):  # c^2|rho'|, s=1/t, t>=1
    s2 = s*s
    d=1-a*s2
    return (s2*(1+(3*a-3)*s2-a*s2*s2)).abs_upper()/(d*d*d)
def C0(a, s):   # (t^4 P~(2)/(P~(t)))  (fourth power of  t (P~(2)/P~(t))^{1/4})
    s2 = s*s
    return 3*(4-a)/((1-s2)*(1-a*s2))
def C1(a, s):   # fourth power of t(P~(2)P~(t))^{1/4}/(t^2-1)
    s2 = s*s
    return 3*(4-a)*(1-a*s2)/((1-s2)*(1-s2)*(1-s2))
def bb(f, smin, smax, tol=1e-6, amax=AMAX, maxit=400000):
    A=[0.0, amax]; S=[smin, smax]
    def val(b): return f(box(b[0],b[1]), box(b[2],b[3]))
    boxes=[(A[0],A[1],S[0],S[1])]
    h=[]; lb=0.0
    def push(b):
        v=val(b); u=up(v); heapq.heappush(h,(-u,b))
        return v
    # lower bound from midpoint (rigorous eval on degenerate point -> its lower endpoint)
    def pt(a,s): return float(f(arb(a),arb(s)).lower())
    push(boxes[0]); lb=max(pt(A[0],S[1]),pt(A[0],S[0]) if S[0]>0 else 0,pt(A[1],S[1]))
    it=0
    while it<maxit:
        nu,b=h[0]; u=-nu
        if u-lb<=tol*max(1,abs(lb)): break
        heapq.heappop(h)
        a0,a1,s0,s1=b
        if (a1-a0)*0.3>=(s1-s0): a=(a0+a1)/2; kids=[(a0,a,s0,s1),(a,a1,s0,s1)]
        else: s=(s0+s1)/2; kids=[(a0,a1,s0,s)  ,(a0,a1,s,s1)]
        for k in kids:
            push(k); lb=max(lb,pt((k[0]+k[1])/2,(k[2]+k[3])/2),pt(k[0],k[3]),pt(k[1],k[3]),pt(k[0],k[2]) if k[2]>0 else 0,pt(k[1],k[2]) if k[2]>0 else 0)
        it+=1
    return lb, -h[0][0], it
