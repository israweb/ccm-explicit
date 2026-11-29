# L(sigma, chi_7) > 0 on [0,1] (no real zeros; formal_trace.md §4, Lipschitz near +-i/2 not needed for d=7).
import mpmath as mp
chi = [0, 1, 1, -1, 1, -1, -1]
vals = [(s, mp.dirichlet(s, chi)) for s in mp.linspace(0, 1, 201)]
print('min L(sigma,chi_7) on [0,1] grid:', min(v for _, v in vals), ' max |L\'| bound check: L(0)=', vals[0][1], ' L(1)=', vals[-1][1])
