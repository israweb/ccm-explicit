# high-precision prolate data in normalized setting: Psi_n on [-1,1], int Psi^2=1,
# int_{-1}^1 e^{icxt}Psi(t)dt = mu~ Psi(x), lambda_n = c|mu~|^2/(2pi)
import mpmath as mp
def prolate(c, n, dps=150, M=None):
    mp.mp.dps = dps
    c = mp.mpf(c); par = n % 2
    if M is None: M = int(c/2) + 60
    ks = [2*i+par for i in range(M)]
    A = mp.matrix(M, M)
    for i,k in enumerate(ks):
        A[i,i] = k*(k+1) + c*c*(2*k*(k+1)-1)/mp.mpf((2*k+3)*(2*k-1))
        if i+1 < M:
            o = c*c*(k+1)*(k+2)/((2*k+3)*mp.sqrt(mp.mpf((2*k+1)*(2*k+5))))
            A[i,i+1] = o; A[i+1,i] = o
    E, Q = mp.eigsy(A)
    idx = sorted(range(M), key=lambda j: E[j])
    j = idx[n//2]; chi = E[j]; beta = [Q[i,j] for i in range(M)]
    # Psi(t) = sum beta_i * Pbar_{k_i}(t), Pbar_k = sqrt(k+1/2) P_k
    def Psi(t, d=0):
        t = mp.mpf(t)
        return sum(beta[i]*mp.sqrt(ks[i]+mp.mpf(1)/2)*(mp.legenp(ks[i],0,t) if d==0 else mp.diff(lambda u: mp.legendre(ks[i],u), t)) for i in range(M))
    if par == 0:
        mu = mp.sqrt(2)*beta[0]/Psi(0)
    else:
        dpsi0 = sum(beta[i]*mp.sqrt(ks[i]+mp.mpf(1)/2)*mp.diff(lambda u: mp.legendre(ks[i],u),0) for i in range(M))
        mu = c*mp.sqrt(mp.mpf(2)/3)*beta[0]/dpsi0
    lam = c*mu*mu/(2*mp.pi)
    psi1 = sum(beta[i]*mp.sqrt(ks[i]+mp.mpf(1)/2) for i in range(M))
    return dict(chi=chi, lam=lam, D=1-lam, psi1=abs(psi1), mu=mu, beta=beta, ks=ks)
if __name__ == '__main__':
    import sys
    for c in (40, 60, 80, 120):
        for n in (0,1,4):
            r = prolate(c, n, dps=int(1.0*c)+60)
            fu = 4*mp.sqrt(mp.pi)*mp.mpf(8)**n/mp.factorial(n)*mp.mpf(c)**(n+0.5)*mp.exp(-2*c)
            print(c, n, mp.nstr(r['chi'],10), mp.nstr(r['D'],8), 'D/Fuchs', mp.nstr(r['D']/fu,8), 'Psi(1)^2/(cD)', mp.nstr(r['psi1']**2/(c*r['D']),8), flush=True)
