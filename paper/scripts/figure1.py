"""Build the two-panel figure using example profiles and 1,604 tabulated models.
Run with Python, SciPy, NumPy and ReportLab. The panel B membership labels
come from whole-profile enclosures, never from a sampled density curve.
"""
from pathlib import Path
from math import log10
import csv
import gzip

import numpy as np
from scipy.optimize import brentq
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from star import star, read, floorq, Rlaw, Jlaw, lin, fits

LETTER = Path(__file__).resolve().parents[1]
RESULTS = LETTER.parent / 'validation' / 'results'
BLUE,ORG,GRAY,INK='#125688','#B44212','#74838E','#222C33'
TICKS='#CAD1D5'
FRAMES={'SLy':(.765,1.06),'APR4':(.815,1.045),'ENG':(.69,.91),
        'H4':(.485,.73),'MPA1':(.612,.75),'MS1':(.386,.479),
        'ALF2':(.564,.822),'WFF1':(.976,1.24)}

class LogPressure:
    def __init__(self,E): self.E=E
    def seg(self,x): return self.E.seg(np.exp(x))
    def eos(self,i,x): return self.E.eos(i,x)

def get_rows():
    with gzip.open(RESULTS/'tables.csv.gz','rt') as f:
        rows=list(csv.DictReader(f))
    with gzip.open(RESULTS/'certificates.csv.gz','rt') as f:
        profiles={(r['eos'],r['target']):r['profile'] for r in csv.DictReader(f)}
    assert len(rows)==len(profiles)==1604
    for r in rows:
        r['inside']=profiles[r['eos'],r['target']]=='inside'
    assert sum(r['inside'] for r in rows)==1052
    assert sum(r['passBoth']=='0' for r in rows)==79
    assert all(r['passBoth']=='1' for r in rows if r['inside'])
    return rows

def figure():
    if not __debug__: raise RuntimeError('Assertions required')
    c=Canvas(str(LETTER/'figures'/'fig1.pdf'),pagesize=(250,308),invariant=True)
    c.setTitle('Stellar structure and signed quadrupole errors')
    def text(x,y,s,fs=7.6,color=INK,face='Helvetica',side='l'):
        c.setFillColor(HexColor(color)); c.setFont(face,fs)
        {'l':c.drawString,'c':c.drawCentredString,'r':c.drawRightString}[side](x,y,s)
    def curve(points,color=INK,width=.55,shade=None):
        path=c.beginPath()
        path.moveTo(*points[0])
        for p in points[1:]: path.lineTo(*p)
        c.setStrokeColor(HexColor(color)); c.setLineWidth(width)
        if shade:
            c.setFillColor(HexColor(shade)); path.close()
        c.drawPath(path,stroke=int(shade is None),fill=int(shade is not None))
    X=lambda d:32+208*d
    Y=lambda q:175+108*q
    L=lambda t:32+208*log10(t)/4.2
    H=lambda e:34+19*(e+3)
    for lower,upper,fn,ticks in [(175,286,Y,[0,.25,.5,.75,1]),
                                 (34,139,H,[-3,-2,-1,0,1,2])]:
        curve([(32,upper),(32,lower),(241,lower)],width=.65)
        for t in ticks:
            text(28,fn(t)-2.5,f'{t:g}',7,side='r')
            curve([(30,fn(t)),(32,fn(t))])
    for low,high in ((0,.25),(.25,1.)):
        xx=np.linspace(low,high,280)
        ww=1-np.clip(xx,1e-8,1-1e-8)
        if high==.25: ww[-1]=.75+1e-12
        if low==.25: ww[0]=.75-1e-12
        p=[(X(u),Y(v)) for u,v in zip(xx,floorq(ww))]
        curve([(X(low),Y(0))]+p+[(X(high),Y(0))],shade='#E2E6E8')
        curve(p,INK,.65)
    for u in (0,.25,.5,.75,1):
        text(X(u),165,f'{u:g}',7,side='c')
    for t in [1,10,100,1000,10000]:
        curve([(L(t),34),(L(t),139)],TICKS,.3)
        text(L(t),24,f'{t:g}',7,side='c')
    for t in (-.99,.99):
        c.setDash(2.5,2); curve([(32,H(t)),(240,H(t))],GRAY,.62); c.setDash()
    curve([(32,H(0)),(240,H(0))],TICKS,.4)
    for name,(a,b) in FRAMES.items():
        law=LogPressure(read(name))
        pc=brentq(lambda p: star(law,np.log(p))['M']-1.4,a,b)
        s=star(law,np.log(pc),prof=True,npt=150)
        assert abs(s['M']-1.4)<2e-7
        curve([(X(1-u),Y(v)) for u,v in zip(s['w'],s['q'])],BLUE,.55)
    data=get_rows()
    for r in sorted(data,key=lambda d:d['inside']):
        x,y=L(float(r['Lambda'])),H(100*float(r['eQ']))
        assert 32<=x<=240 and 34<=y<=139
        if r['inside']:
            c.setFillColor(HexColor(BLUE)); c.circle(x,y,.66,fill=1,stroke=0)
        else:
            c.setStrokeColor(HexColor(GRAY)); c.setLineWidth(.38)
            c.circle(x,y,1.,fill=0,stroke=1)
    for name,law,pc,pc2 in [('R',Rlaw(),1.92,.2530798157),('J',Jlaw(),.73,.23736853)]:
        s=star(law,pc,prof=True,npt=100); t=star(lin(),pc2)
        pts=[(X(1-u),Y(v)) for u,v in zip(s['w'],s['q'])]
        if name=='J': c.setDash([3,1.6])
        curve(pts,ORG,1.0);c.setDash()
        markers=[(L(v['L']),H(100*(fits(v['L'])[1]/v['Q']-1))) for v in (s,t)]
        curve(markers,ORG,.82)
        for i,(x,y) in enumerate(markers):
            c.setStrokeColor(HexColor(ORG)); c.setLineWidth(.85)
            c.setFillColor(HexColor(ORG if i==0 else '#FFFFFF'))
            if name=='J':
                c.rect(x-1.75,y-1.75,3.5,3.5,fill=1,stroke=1)
            else: c.circle(x,y,1.85,fill=1,stroke=1)
        x,y=markers[0]
        text(x+(-6 if name=='R' else 6),y-6,name,7.6,ORG,'Helvetica-Bold','c')
    text(32,295,'(a)   Local density / enclosed mean density',8.4,face='Helvetica-Bold')
    text(40,196,'Excluded',7.4,GRAY)
    text(235,206,'R',7.7,ORG,'Helvetica-Bold','r')
    text(235,236,'J',7.7,ORG,'Helvetica-Bold','r')
    text(136,153,'Depth coordinate  1 - w   (center to surface)',7.7,side='c')
    text(32,142,'(b)   Signed quadrupole prediction error (%)',8.4,face='Helvetica-Bold')
    text(136,10,'Dimensionless tidal deformability',7.9,side='c')
    c.showPage(); c.save()

if __name__=='__main__':
    figure()
