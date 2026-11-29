import mpmath as mp
mp.mp.dps=25
k=(mp.sqrt(10-2*mp.sqrt(5))-2)/(mp.sqrt(5)-1)
A=[0,1,k,-k,-1]
def f(s): return mp.fsum(A[r]*mp.zeta(s,mp.mpf(r)/5) for r in range(1,5))*mp.mpf(5)**(-s)
def Lam(s): return (mp.pi/5)**(-(s+1)/2)*mp.gamma((s+1)/2)*f(s)
print(k)
for s in (mp.mpc(.3,2.1),mp.mpc(.7,5.5)):
    print(Lam(s),Lam(1-s), Lam(s)/Lam(1-s))
print(f(mp.mpc(.808517,85.699348)), f(mp.mpc(.65083,114.163343)))
# direct check of series for Re s=3
s=mp.mpf(3); print(f(s), sum(A[n%5]*mp.mpf(n)**-s for n in range(1,4000) if n%5))
