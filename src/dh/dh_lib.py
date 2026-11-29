import mpmath as mp
mp.mp.dps=20
kap=(mp.sqrt(10-2*mp.sqrt(5))-2)/(mp.sqrt(5)-1)
A=[0,1,kap,-kap,-1]
def fDH(s): return mp.fsum(A[r]*mp.zeta(s,mp.mpf(r)/5) for r in range(1,5))*mp.mpf(5)**(-s)
def LamDH(s): return (mp.pi/5)**(-(s+1)/2)*mp.gamma((s+1)/2)*fDH(s)
def line_zeros(T,step=0.05):
    zs=[];t=0.5;p=mp.re(LamDH(mp.mpc(.5,t)))
    while t<T:
        t2=t+step;c=mp.re(LamDH(mp.mpc(.5,t2)))
        if p*c<0: zs.append(float(mp.findroot(lambda x:mp.re(LamDH(mp.mpc(.5,x))),(t,t2),solver='anderson')))
        t,p=t2,c
    return zs
if __name__=="__main__":
    z=line_zeros(165); print(len(z)); print([round(x,3) for x in z])
    import json;json.dump(z,open('dh_linezeros.json','w'))
