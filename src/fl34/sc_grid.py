import sys, json, time, math
from flint import arb
from run_cert import cert
start, stop, step, part, nparts = map(float, sys.argv[1:6]); part=int(part); nparts=int(nparts)
out = open(f'sc_grid_{part}.jsonl', 'a')
cs = []; c = start
while c <= stop + 1e-9: cs.append(round(c, 4)); c += step
for idx, c in enumerate(cs):
    if idx % nparts != part: continue
    for n in (0, 1, 4):
        t = time.time(); b = cert(c, n)[0]
        ub = b.upper()
        e2 = (2*arb(c)).exp(); fu = 4*arb.pi().sqrt()*arb(8)**n/math.factorial(n)*arb(c)**(n+arb(1)/2)
        rec = dict(c=c, n=n, ub=ub.str(20, radius=False), e2c_ub=(ub*e2).str(15, radius=False), over_fuchs=(ub*e2/fu).str(15, radius=False), sec=round(time.time()-t, 2))
        out.write(json.dumps(rec)+'\n'); out.flush()
