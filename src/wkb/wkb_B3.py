import sympy as sp, mpmath as mp
w, e, X = sp.symbols('w epsilon X')
q = sp.sqrt(1+w**2); rp = q - w
Phi1 = sp.log(rp); P2, P3 = sp.diff(Phi1, w), sp.diff(Phi1, w, 2)
A1cf = 1/(4*q) + X/(4*w*q) - 1/(4*w) - w/(2*(1+w**2)); A2 = sp.diff(A1cf, w)
B1s = sp.symbols('B1')
def D(sg): return sg*Phi1 + e*P2/2 + sg*e**2*P3/6 + sg*e*A1cf + e**2*A2/2 + sg*e**2*B1s
E = w*sp.exp(D(1)) + 2*w**2 - e*w - e*X/2 - (w - e/2)*sp.exp(D(-1))
c2 = sp.diff(E, e, 2).subs(e, 0)/2
a = sp.diff(c2, B1s); b = c2.subs(B1s, 0)
print("coef of B' (should be 2w*sqrt(1+w^2)):", sp.N(a.subs(w, 0.37+0.2j)), sp.N((2*w*q).subs(w,0.37+0.2j)))
Bp = sp.lambdify((w, X), -b/a, 'mpmath')
mp.mp.dps = 40
for Xv in (1, 9):
    # Laurent coefficients at 0 from small-w samples
    f = lambda t: Bp(mp.mpf(t), Xv)
    for t in ('1e-6', '1e-4'):
        print(f"X={Xv} w={t}: w^2 B' = {mp.nstr(f(t)*mp.mpf(t)**2, 12)}, w B' = {mp.nstr(f(t)*mp.mpf(t), 12)}")
    for W in (10, 100, 1000):
        print(f"X={Xv} w={W}: w^2 B' = {mp.nstr(Bp(mp.mpf(W), Xv)*W**2, 10)}")
    # singularities on |Im w|<=1/2, Re w >= 0 ? sample
    print("   B'(0.3i+0.01)=", mp.nstr(Bp(mp.mpc(0.01,0.3), Xv), 8), " B'(0.5i)=", mp.nstr(Bp(mp.mpc(0,0.5), Xv), 8))
