import mpmath as mp
mp.mp.dps=30
c=mp.mpf(40)
for nu in (0,1,2):
  for om in (mp.mpf(10),mp.mpf(45)):
    f=lambda t: (1-t*t)**(mp.mpf(nu)/2)*mp.besseli(nu,c*mp.sqrt(1-t*t))*mp.cos(om*t)
    lhs=2*mp.quad(f,[0,0.5,1])/c**nu
    rho=mp.sqrt(c*c-om*om+0j)
    rhs=mp.sqrt(2*mp.pi)*rho**(-nu-mp.mpf(1)/2)*mp.besseli(nu+mp.mpf(1)/2,rho)
    print(nu,om,lhs,mp.chop(rhs))
