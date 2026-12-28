"""Fixed-mass test of the two wide-layer examples in the main text."""
from pathlib import Path
import csv
import sys
import numpy as np
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

PAPER=Path(__file__).resolve().parents[1]
SEQUENCE=PAPER.parent/'validation'/'sequence'
sys.path.insert(0,str(SEQUENCE))
from sequence import X0, MANTLE, LAWS, pieces, sharp
INK,TEAL,CLAY,GREY,LIGHT = '#18313f','#006c76','#b44212','#516878','#ced9dc'

def draw():
    c=Canvas(str(PAPER/'figures'/'fig2.pdf'),pagesize=(250,266),invariant=True)
    c.setTitle('The jump and the layer at fixed mass')
    def txt(x,y,s,fs=7.6,colour=INK,face='Helvetica',side='l'):
        c.setFillColor(HexColor(colour))
        c.setFont(face,fs)
        {'l':c.drawString,'c':c.drawCentredString,'r':c.drawRightString}[side](x,y,s)
    def line(ps,col=INK,width=.55):
        p=c.beginPath()
        p.moveTo(*ps[0])
        for pt in ps[1:]: p.lineTo(*pt)
        c.setStrokeColor(HexColor(col))
        c.setLineWidth(width)
        c.drawPath(p,stroke=1,fill=0)
    def axes(x,y,xticks,yticks,btm,top):
        line([(36,top),(36,btm),(239,btm)])
        for t in xticks:
            line([(x(t),btm),(x(t),btm-2)])
            txt(x(t),btm-10,f'{t:.1f}',7,side='c')
        for t in yticks:
            line([(34,y(t)),(36,y(t))])
            txt(31,y(t)-2,f'{t:g}',7,side='r')
    def title(y,s):
        txt(36,y,s,8.35,face='Helvetica-Bold')
    x=lambda p:36+203*(p-.85)/.55
    y=lambda e:152+78*(e-.93)/.30
    title(247,'(a)   Energy density / outer density at the jump')
    axes(x,y,[.9,1,1.1,1.2,1.3,1.4],[.95,1,1.05,1.1,1.15,1.2],152,232)
    c.setFillColor(HexColor('#eaf3f3'))
    c.rect(x(1),152.5,x(1.22)-x(1),79,stroke=0,fill=1)
    txt(x(1.11),162,'Layer',7.4,TEAL,'Helvetica-Bold','c')
    txt(x(1.11),154,'0.22',6.9,TEAL,side='c')
    law=pieces(LAWS['SLy22'])
    ps=np.linspace(1.,1.4,240)
    alt=lambda p:next(fn for low,fn in reversed(law) if p>=low)(p)
    line([(x(p),y(MANTLE[0][1](p*X0)[0])) for p in np.linspace(.85,1.,31)],INK,1.3)
    line([(x(1),y(1))]+[(x(p),y(sharp(p*X0))) for p in ps],CLAY,1.45)
    line([(x(p),y(alt(p*X0))) for p in ps],TEAL,1.4)
    txt(x(.965),y(1.146),'Jump',7.7,CLAY,'Helvetica-Bold','c')
    txt(x(1.27),y(1.092),'Continuous',7.6,TEAL,'Helvetica-Bold','c')
    txt(137,130,'Pressure / transition pressure',7.7,side='c')
    x=lambda m:36+203*(m-1.36)/.7
    y=lambda e:32+71*(e+.20)/.34
    title(111,'(b)   Change in tidal deformability (%)')
    axes(x,y,[1.4,1.5,1.6,1.7,1.8,1.9,2.0],[-.2,-.1,0,.1],32,104)
    line([(36,y(0)),(239,y(0))],GREY,.55)
    data=[]
    with (SEQUENCE/'sequence.csv').open() as f:
        for r in csv.DictReader(f):
            m=float(r['M_solar'])
            if r['law']=='SLy22' and 1.4<=m<=2.02:
                data.append((x(m),y(float(r['Lambda2_ppm'])*1e-4)))
    endpoints=[(x(m),y(0)) for m in (1.399557989,2.021831935)]
    line([endpoints[0]]+data+[endpoints[1]],TEAL,.95)
    c.setFillColor(HexColor(TEAL))
    for px,py in data: c.circle(px,py,1.05,stroke=0,fill=1)
    for px,py in endpoints:
        c.setStrokeColor(HexColor(CLAY))
        c.setFillColor(HexColor('#ffffff'))
        c.setLineWidth(1.0)
        c.circle(px,py,2.65,stroke=1,fill=1)
    txt(x(1.76),y(-.172),'1.675 solar masses',7.25,TEAL)
    txt(137,8,'Mass in solar units',7.7,side='c')
    c.showPage()
    c.save()

if __name__=='__main__': draw()
