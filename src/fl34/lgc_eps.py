from flint import arb, ctx
import math
ctx.prec=200
def eps(n,c):
    c=arb(c); tot=arb(0)
    for k in range(n+1):
        tot+= arb(2)**k*c**(arb(k)-arb(0.5))*(-c).exp()/(math.factorial(k)*arb.pi().sqrt()*(1-arb(2*k-1)/(2*c)))
    return tot
for n in (0,1,4):
    e=eps(n,20); a=arb(2*n+1)/(20*(1-e)); print(n,'eps(20)=',e.str(8),' a_max=(2n+1)/(c(1-eps))=',a.str(8),' upper',float(a.upper()))
