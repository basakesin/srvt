from __future__ import annotations
import csv, json, sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from srvt_v3.canonical_front import stability_ratio, find_crossover_bi, canonical_gref
from srvt_v3.field_planar import exchange_pi_from_bi


def main():
    outdir = ROOT/'results'
    outdir.mkdir(exist_ok=True)
    t0=time.time()

    # V2: enough points to bracket the frozen probe's crossover near Bi~2.
    bis=np.logspace(-2, 2, 13)
    delta_vs=[0.025,0.05,0.10]
    meshes=[0.05,0.025]
    reps=['strip','gaussian']
    rows=[]; crosses=[]
    for h in meshes:
      for rep in reps:
        for dv in delta_vs:
          ratios=[]
          for bi in bis:
            r=stability_ratio(bi=float(bi),delta_v=dv,h=h,representation=rep,
                              gaussian_sigma=0.6*dv,probe=0.2)
            ratios.append(r)
            rows.append(dict(h=h,representation=rep,delta_v=dv,bi=float(bi),
                             pi=exchange_pi_from_bi(float(bi),dv),R=r))
          bc=find_crossover_bi(bis,np.array(ratios))
          crosses.append(dict(h=h,representation=rep,delta_v=dv,bi_c=bc))

    with open(outdir/'V2_bi_invariance.csv','w',newline='') as f:
      w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
    with open(outdir/'V2_bi_crossovers.csv','w',newline='') as f:
      w=csv.DictWriter(f,fieldnames=crosses[0].keys()); w.writeheader(); w.writerows(crosses)

    bc=np.array([r['bi_c'] for r in crosses if r['bi_c'] is not None],float)
    v2summary={
      'n_crossovers':int(len(bc)),
      'bi_c_min':float(np.min(bc)) if len(bc) else None,
      'bi_c_max':float(np.max(bc)) if len(bc) else None,
      'bi_c_median':float(np.median(bc)) if len(bc) else None,
      'max_relative_deviation_from_median':float(np.max(np.abs(bc/np.median(bc)-1))) if len(bc) else None,
      'pairwise_range_over_median':float((np.max(bc)-np.min(bc))/np.median(bc)) if len(bc) else None,
      'frozen_tolerance_relative':0.15,
      'status':'PLANAR_PRECHECK_PASS' if len(bc)==len(crosses) and (np.max(bc)-np.min(bc))/np.median(bc)<=0.15 else 'PLANAR_PRECHECK_FAIL',
      'note':'Formal V2 still requires the same check on the spherical production/validation grids.'
    }
    (outdir/'V2_summary.json').write_text(json.dumps(v2summary,indent=2))

    # Collapse metric: at each Bi, compare R across deltaV for each h/representation,
    # then report the worst spread; no extra pass threshold is invented here.
    collapse=[]
    for h in meshes:
      for rep in reps:
        for bi in bis:
          vals=[r['R'] for r in rows if r['h']==h and r['representation']==rep and np.isclose(r['bi'],bi)]
          collapse.append(dict(h=h,representation=rep,bi=float(bi),R_min=min(vals),R_max=max(vals),spread=max(vals)-min(vals)))
    with open(outdir/'V2_response_collapse.csv','w',newline='') as f:
      w=csv.DictWriter(f,fieldnames=collapse[0].keys()); w.writeheader(); w.writerows(collapse)

    # V3: frozen >=20 x 8 table.  Use a verification mesh h=0.05; spherical table remains pending.
    # Pi includes 0 exactly plus logarithmic coverage; deltaV covers/supports the ell_D prior.
    pis=np.concatenate(([0.0],np.logspace(-3,4,20)))
    dvs=np.geomspace(0.02,0.16,8)
    grows=[]
    for dv in dvs:
      for pi in pis:
        g=canonical_gref(pi=float(pi),delta_v=float(dv),h=0.05,representation='strip',probe=0.2)
        grows.append(dict(pi=float(pi),delta_v=float(dv),bi=0.5*float(pi)*float(dv),g_ref=g))
    with open(outdir/'V3_gref_table_planar.csv','w',newline='') as f:
      w=csv.DictWriter(f,fieldnames=grows[0].keys()); w.writeheader(); w.writerows(grows)

    # Yoshimura mapping frozen in spec: beta_phys=7.11 mm/day per unit ellD|grad w0|,
    # deltaV_MY = 0.0438/0.438 = 0.1.
    g0=canonical_gref(pi=0.0,delta_v=0.1,h=0.05,representation='strip',probe=0.2)
    beta_phys=7.11
    v0=beta_phys*g0
    v3summary={
      'grid_h_over_ellD':0.05,
      'n_pi':int(len(pis)), 'n_delta_v':int(len(dvs)),
      'my_delta_v':0.1, 'g_ref_my_pi0':float(g0),
      'beta_phys_mm_day_per_unit_grad':beta_phys,
      'v0_mm_day':float(v0),
      'identity_check_beta_recovered':float(v0/g0),
      'status':'PLANAR_TABLE_COMPLETE',
      'note':'Frozen V3 PASS requires the production canonical table and exact MY-fixed mapping after V8 solver equivalence.'
    }
    (outdir/'V3_summary.json').write_text(json.dumps(v3summary,indent=2))
    print(json.dumps({'V2':v2summary,'V3':v3summary,'elapsed_s':time.time()-t0},indent=2))

if __name__=='__main__': main()
