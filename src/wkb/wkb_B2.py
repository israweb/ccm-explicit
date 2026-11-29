import sympy as sp, pickle
w, X = sp.symbols('w X'); q = sp.sqrt(1+w**2)
A1cf, B1 = pickle.load(open('wkbB.pkl','rb'))
sub = {sp.exp(sp.asinh(w)): w+q, sp.exp(2*sp.asinh(w)): (w+q)**2}
B1 = sp.simplify(sp.radsimp(B1.subs(sub)))
print("B' =", B1)
for Xv in (1, 9, 3):
    Bx = sp.simplify(B1.subs(X, Xv))
    print(f"X={Xv}: B' at w->0:", sp.series(Bx, w, 0, 2))
    t = sp.symbols('t', positive=True)
    print(f"X={Xv}: B' at w->oo (t=1/w):", sp.series(sp.simplify(Bx.subs(w, 1/t)), t, 0, 4))
    print("   numeric B'(0.3+0.2i)=", sp.N(Bx.subs(w, 0.3+0.2j)))
pickle.dump(B1, open('wkbB1.pkl','wb'))
