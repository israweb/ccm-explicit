import json,glob,sys
for fn in sorted(glob.glob("sub5_res_*.json"), key=lambda s:(int(s.split('_')[2]),int(s.split('_')[3][:-5]))):
    o=json.load(open(fn))
    if len(sys.argv)>1 and str(o['lam2']) not in sys.argv[1:]: continue
    print(o['lam2'],o['N'],o['prec'],'eps',o['eps'][:3],'gap',o['gap'],'e0/e1',o['ratio01'],'eta',o['eta'],'res',o['res'],'1-ov',o['one_minus_ov'],'dist',o['dist'],'t',round(o['t_tot']))
    print('    zeros xi-zeta / ktr-zeta / F-zeta:',[(z['xi_minus_zeta'],z['k_trunc_minus_zeta'],z['F_minus_zeta']) for z in o['zeros']], 'h1',o['h1'],'e^-c',o['e_c'])
