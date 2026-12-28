"""Reconcile the two integrators and both orders of the interval calculation.
Use --record to archive the checked rows in compressed CSV form.
"""
import argparse
import csv
import gzip
from pathlib import Path
import tables


def read(directory,stem):
    rows={}
    with (directory/(stem+'.csv')).open() as f:
        for r in csv.DictReader(f):
            k=r['eos'],r['target']
            if k in rows:raise ValueError(f'duplicate {k}')
            rows[k]=r
    return rows


def reconcile(directory):
    tbl,raw,cert,finer=[read(directory,n) for n in ('tables','cross','certificates','refined')]
    expected={(name,s):(tag,p) for name,group in tables.grid().items() for tag,s,p in group}
    assert tbl.keys()==raw.keys()==cert.keys()==finer.keys()==expected.keys()
    out=[]
    for k,item in tbl.items():
        a,b,c=raw[k],cert[k],finer[k]
        for r in (item,a,b,c):assert (r['group'],float(r['pc']))==expected[k]
        assert item['status']==item['coarse_status']==item['dense_status']=='ok'
        assert b['law_sha256']==c['law_sha256']
        assert b['profile']==c['profile']==item['screen'] and b['profile'] in ('inside','outside')
        assert item['passBoth']==a['passBoth']==item['dense_pass']==item['coarse_pass']
        assert (item['dense_screen']=='inside')==(b['profile']=='inside')
        assert b['profile']!='inside' or item['passBoth']=='1'
        assert max(abs(float(a['rel_'+v])) for v in ('mass','Rkm','Lambda','Ibar','Qbar'))<1.e-6
        # Always recompute errors and thresholds, even when reusing CSV files.
        i,q=tables.predictor(float(item['Lambda']))
        ei,eq=i/float(item['Ibar'])-1,q/float(item['Qbar'])-1
        assert abs(ei-float(item['eI']))<2.e-13 and abs(eq-float(item['eQ']))<2.e-13
        assert (abs(ei)<.0055 and abs(eq)<.0099)==(item['passBoth']=='1')
        out.append({**item,'profile':b['profile']})
    return out


def count(rows,group):
    r=[a for a in rows if a['group']==group or (group=='ordinary_grid' and a['group']!='endpoint')
       or group=='all' or a['target']==group]
    inside=[a for a in r if a['profile']=='inside']
    misses=[a for a in r if a['passBoth']=='0']
    def highest(g,k):
        return max((abs(float(a[k]))*100 for a in g),default='')
    return dict(group=group,N=len(r),tables=len({a['eos'] for a in r}),inside=len(inside),
                tables_inside=len({a['eos'] for a in inside}),outside=len(r)-len(inside),
                meet_both=len(r)-len(misses),miss_either=len(misses),
                miss_inside=sum(a['passBoth']=='0' for a in inside),
                maxI_pct_in=highest(inside,'eI'),maxQ_pct_in=highest(inside,'eQ'),
                maxI_pct=highest(r,'eI'),maxQ_pct=highest(r,'eQ'))


def main():
    if not __debug__: raise RuntimeError('Assertions required')
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('directory',type=Path)
    arg.add_argument('--record',type=Path)
    args=arg.parse_args()
    t=args.directory
    rows=reconcile(t)
    summary=[]
    for name,pop in [('all',rows),('name_exclusion',[a for a in rows if a['other']=='1']),
                     ('slope_screen',[a for a in rows if a['causal_segments']=='1'])]:
        for group in ('fixed','between','ordinary_grid','endpoint','all','1.0','1.2','1.4','1.6','1.8','2.0'):
            summary.append({'subset':name,**count(pop,group)})
    for r in summary[:5]:
        print(*(r[k] for k in ('group','N','tables','inside','tables_inside','miss_either','miss_inside')))
    print('All interval decisions agree at both orders.')
    print('Largest absolute shift in signed prediction errors on interpolation refinement',
          max(float(a['dense_error_drift']) for a in rows))
    if args.record:
        d=args.record
        d.mkdir(exist_ok=True,parents=True)
        tables.write_csv(d/'coverage.csv',summary)
        fields='eos group target pc mass radius Lambda Ibar Qbar profile reason eI eQ causal_segments'.split()
        tables.write_csv(d/'misses.csv',[{k:r[k] for k in fields} for r in rows if r['passBoth']=='0'])
        for name in ('tables','cross','certificates','refined'):
            data=(t/(name+'.csv')).read_bytes()
            (d/(name+'.csv.gz')).write_bytes(gzip.compress(data,compresslevel=9,mtime=0))


if __name__=='__main__':
    main()
