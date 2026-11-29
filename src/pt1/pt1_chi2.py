import sys; sys.argv=['x']
exec(open('./pt1_chi.py').read().split("res = {}")[0])
for (K,c0,ell) in [(1,40,0.5),(1,40,0.8),(1,40,1.0),(3,50,0.8),(3,60,0.8),(3,60,1.0),(3,70,0.9)]:
    try: chi_bound.run(1,K,c0,ell)
    except AssertionError as e:
        import traceback; print("fail",K,c0,ell, traceback.format_exc().splitlines()[-2])
