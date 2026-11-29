import json
def fmt(x,n=7): return f"{x:.{n}e}".replace('e-0','e-').replace('e+0','e+')
rows=[]; stab=[]
for lam2 in (5,7,10,13,20):
    d=json.load(open(f'cert_w_res_{lam2}.json'))
    for r in d['runs']:
        mu1=f"[{fmt(r['mu1'][0],10)}; {fmt(r['mu1'][1],10)}]"
        mu2=f"[{fmt(r['mu2'][0],6)}; {fmt(r['mu2'][1],6)}]"
        eta=f"{fmt((r['eta'][0]+r['eta'][1])/2,9)} (отн. радиус {r['eta_rad_rel']:.0e})" if r['eta_rad_rel']>0 else f"{fmt(r['eta'][0],9)} (отн. радиус <1e-300)"
        sin2 = fmt(r['ratio_up'],3); sn = fmt(r['sin_theta_up'],3)
        note = " (пусто: >1)" if r['ratio_up']>1 else ""
        rows.append(f"| {lam2} | {r['N']} | {d['prec']} | да (мин. опорный ≥ {r['min_pivot_lower']:.1e}) | {mu1} | {mu2} | {r['mu2_over_mu1']:.2e} | {eta} | {sin2}{note} | {sn} |")
hdr="| λ² | N | prec | QW ≻ 0 | μ₁ ∈ | μ₂ ∈ | μ₂/μ₁ ≥ | η = ⟨k,QWk⟩/⟨k,k⟩ | sin²θ ≤ (η−μ₁)/(μ₂−μ₁) | sinθ ≤ |\n|---|---|---|---|---|---|---|---|---|---|\n"
table=hdr+"\n".join(rows)
txt=open('cert_w_report_template.md').read().replace('@@TABLE@@',table)
open('cert_w_report.md','w').write(txt)
