from flint import arb, ctx
ctx.prec=100
U4=arb(0.5000011); Kp=arb(0.5653935); Rh=arb(6.613980); C0=arb(16.0000157)**arb(0.25); C1=arb(28.444469)**arb(0.25)
Sig=U4/24            # int_2^inf |c m(pm')'| dt <= U4 * int_2^inf t^-4 = U4/24  (times 1/c)
print('C0',C0.str(8),'C1',C1.str(8),'Sigma*c<=',Sig.str(6))
for c in (20,25,30,40,100):
    c=arb(c)
    fac=(1+Rh/2/(c*c)).sqrt()
    G0=C0*(1+Kp/c)*(Sig/(2*c)).exp()*fac
    G1=2*arb.pi()*C1*(1+Kp/c)**2*(Sig/(2*c)).exp()*fac
    G0o=arb(2.07)*(1+arb(0.71)/c)*(arb(0.032)/c).exp()*(1+18/(c*c)).sqrt()
    G1o=2*arb.pi()*arb(2.482)*(1+arb(0.71)/c)**2*(arb(0.032)/c).exp()*(1+18/(c*c)).sqrt()
    print('c=%g'%float(c),'cert G0<=%.4f G1<=%.4f | old-formula G0=%.4f G1=%.4f'%(float(G0.upper()),float(G1.upper()),float(G0o.upper()),float(G1o.upper())))
