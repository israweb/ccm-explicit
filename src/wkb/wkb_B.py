# Formal WKB for  c s y(s+2) + (s(s-1)-chi) y(s) - c(s-1) y(s-2) = 0,  w=s/(2c), eps=1/c, chi = c*X
# y = exp(Phi(w)/eps + A(w) + eps*B(w)).  Divide by 2c^2 y:
#   w e^{D+} + 2w^2 - eps*w - eps*X/2 - (w - eps/2) e^{D-} = 0
import sympy as sp, pickle
w, e, X = sp.symbols('w epsilon X')
q = sp.sqrt(1+w**2)
rp = q - w                                 # r_+ = e^{-asinh w}
Phi1 = sp.log(rp)                          # Phi' = -asinh w
P2, P3 = sp.diff(Phi1, w), sp.diff(Phi1, w, 2)
A1s, A2s, B1s = sp.symbols('A1 A2 B1')
def D(sg):
    return sg*Phi1 + e*P2/2 + sg*e**2*P3/6 + sg*e*A1s + e**2*A2s/2 + sg*e**2*B1s
E = w*sp.exp(D(1)) + 2*w**2 - e*w - e*X/2 - (w - e/2)*sp.exp(D(-1))
ser = sp.expand(sp.series(E, e, 0, 3).removeO())
c0 = sp.simplify(ser.coeff(e, 0)); print("order 0 residual:", c0)
A1 = sp.simplify(sp.solve(ser.coeff(e, 1), A1s)[0])
A1cf = 1/(4*q) + X/(4*w*q) - 1/(4*w) - w/(2*(1+w**2))
print("A' - closed form:", sp.simplify(A1 - A1cf), "| numeric:", sp.N((A1-A1cf).subs({w:0.37+0.21j, X:9})))
B1 = sp.solve(ser.coeff(e, 2).subs({A1s: A1cf, A2s: sp.diff(A1cf, w)}), B1s)[0]
B1 = sp.simplify(B1)
print("B' =", B1)
t = sp.symbols('t', positive=True)
for Xv in (1, 9, 3):
    Bx = sp.simplify(B1.subs(X, Xv))
    print(f"X={Xv}: B' at w->0:", sp.series(Bx, w, 0, 2))
    print(f"X={Xv}: B' at w->oo (t=1/w):", sp.series(sp.simplify(Bx.subs(w, 1/t)), t, 0, 4))
pickle.dump((A1cf, B1), open('wkbB.pkl','wb'))
