"""Audit every stored zero and response difference with the unprojected equations.

This reads the central pressures in the archived CSV (rounded to 11 significant
figures). It does not use a comparison polynomial or change any coefficients.
"""
import csv
from math import isclose, isfinite
from pathlib import Path
from sequence import direct, F, FINE, MASS, X0

def check():
    if not __debug__:
        raise RuntimeError('Assertions required')
    source=Path(__file__).with_name('sequence.csv')
    with source.open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==len(MASS)*2
    assert {(r['law'],float(r['M_solar'])) for r in rows}=={
        (tag,m) for tag in ('SLy04','SLy22') for m in MASS}
    worst={'mass':0.,'change_ppm':0.,'radius_m':0.}
    for r in rows:
        a=direct('sharp',float(r['pc_sharp_pt'])*X0,FINE)
        b=direct(r['law'], float(r['pc_alt_pt'])*X0,FINE)
        mass=float(r['M_solar'])
        for m in (a[0], b[0]):
            assert isclose(m,mass,rel_tol=0,abs_tol=1e-8), (r['law'], mass, m)
            worst['mass']=max(worst['mass'], abs(mass-m))
        gap=abs(1000*(b[1]-a[1])-float(r['dR_m']))
        assert isfinite(gap) and gap<1e-5, (r,gap)
        worst['radius_m']=max(worst['radius_m'],gap)
        for k,value in zip(F[1:],(b[1:]/a[1:]-1)*1e6):
            gap=abs(value-float(r[k+'_ppm']))
            assert isfinite(gap) and gap<.005,(r,k,gap)
            worst['change_ppm']=max(worst['change_ppm'],float(gap))
    print('PASS. Unprojected check of all',len(rows),'comparisons. Maximum differences',
          {k:float(v) for k,v in worst.items()})

if __name__=='__main__':
    check()
