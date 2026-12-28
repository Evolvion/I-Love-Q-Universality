"""Interval verification of 12 additional seven-piece laws using the UNIFIED profile."""
from pathlib import Path
import os, subprocess as sp, sys, tempfile
HERE=Path(__file__).resolve().parent
DEFAULT=HERE.parent/'theory'
# Name, 1000 log10(p1 in dyne/cm²), 1000 Gamma1,2,3.
SPECS=[
    ('AP3',34392,3166,3573,3281), ('WFF2',34233,2888,3475,3517),
    ('WFF3',34283,3329,2952,2589), ('FPS',34283,2985,2863,2600),
    ('PAL6',34380,2227,2189,2159), ('MS1b',34855,3456,3011,1425),
    ('GNH3',34648,2664,2194,2304), ('H3',34646,2787,1951,1901),
    ('BGN1H1',34623,3258,1472,2464), ('GS1',34504,2350,1267,2421),
    ('ALF3',34283,2883,2653,1952), ('ALF4',34314,3009,3438,1803)
]
def source(base,driver):
    pr=base/'mechanism'/'profile'
    header=(pr/'polytropes.hpp').read_text()
    ap=header.index('constexpr int ids')
    bp=header.index('assert(n>=0);',ap)
    table=','.join('{'+','.join(map(str,row[1:]))+'}' for row in SPECS)
    index=''.join('eos=="'+row[0]+'"?'+str(i)+':' for i,row in enumerate(SPECS))
    header=(header[:ap]+'constexpr int ids[][4]={'+table+'};\n        int n='+index+'-1;\n        '+header[bp:])
    header=header.replace('#pragma once\n','')
    code=(pr/'models.cpp').read_text().split('void prove(')[0]
    def sub(a,b,n=1):
        nonlocal code
        if code.count(a)!=n: raise RuntimeError(a)
        code=code.replace(a,b)
    sub('#include "polytropes.hpp"',header)
    sub('constexpr int order=5;', '''constexpr int order=5;
bool profile=true,excludeProfile=false,atSeam=false;
struct NoWitness{};
double initial=.995, maxstep=.03125;
struct Violation{E gap, y;};''')
    sub('void test(E lower,const string& name){','''void test(E lower,const string& name){
        if(!profile)return;''')
    sub('void band(E X,E B,E p,E e,E K,E w){','void band(E X,E B,E p,E e,E K,E w,E dt=0){')
    sub('one.band(a.x,t.e+a.w,t.p,t.e,0,a.w);','one.band(a.x,t.e+a.w,t.p,t.e,0,a.w,h);')
    sub('E Z=z/f,u=p/B,T=1+u,coef=', '''if(!profile && !excludeProfile)return;
        E Z=z/f,u=p/B,T=1+u,coef=''')
    sub('if(y.l<=.25){','''if(excludeProfile){
            // A whole open radial step strictly inside one row must violate
            // the actual density floor. Overlap with the seam never suffices.
            if(dt.l>0 && y.l>0 && y.h<1 && (y.h<.25 || y.l>.25)){
                E floor=y.h<.25?r4*(1+34*y)/(1+40*y):r4*r4*R*(1+9*r4);
                E gap=q-floor;
                if(gap.h < -exactE(1,1000000).h)throw Violation{gap,y};
            }
            if(y.l>(atSeam?.255:.22))throw NoWitness{};
            if(atSeam && y.l<.253 && y.h>.248 && y.width()>.003)throw NoWitness{};
            if(atSeam && dt.h>1./32768 && y.l<.253 && y.h>.248)
                throw StepError("refine seam");
            return;
        }
        if(y.l<=.25){''')
    # Nonincreasing density already gives q <= 1 on every piece.
    sub('test(L-1-R-exactE(2,3)*r2,"bulk upper");','')
    sub('test(3.5-q/r7,"outer upper");','')
    sub('for(int i:{7,9})','for(int i:{9})')
    sub('assert(i==7 ? (1-kappa*g).l>0 : (1-kappa*g).h<0);','assert((1-kappa*g).h<0);')
    sub('if(i==7)st.test(3.5-ratio,"tail high");\n        else st.test','st.test')
    sub('rc.l*.995','rc.l*initial')
    sub('double h0=.03125;','double h0=maxstep;')
    sub('h0=min(0.03125,h0*2)','h0=min(maxstep,h0*2)')
    return code+driver

DRIVER=r'''struct Rejection{
    int cells=0;
    E y;
    double gap=0;
};
Rejection reject(const Law& L,E range,int depth=0){
    try{slab(L,range);}
    catch(const Violation& v){return {1,v.y,v.gap.h};}
    catch(const StepError&){}
    catch(const NoWitness&){}
    if(depth>17||range.width()<1e-8){
        cerr<<" exclusion unresolved at "<<range<<endl;
        throw StepError("profile violation not proved");
    }
    auto s=reject(L,E(range.l,range.mid()),depth+1);
    auto t=reject(L,E(range.mid(),range.h),depth+1);
    return {s.cells+t.cells,join(s.y,t.y),max(s.gap,t.gap)};
}
struct Run{
    string name;
    int low,high;   // canonical central rest density in thousandths
    int ml,mh;      // requested enclosed solar masses in hundredths
    char mode;      // + all conditions, - violates q floor, p physical only
};
const vector<Run> plans={
    {"AP3",680,850,120,160,'+'},
    {"WFF2",840,1080,120,160,'+'},
    {"WFF3",910,1370,120,160,'+'},
    {"FPS",950,1480,120,160,'+'},
    {"MS1b",403,488,120,160,'+'},
    {"ALF4",770,980,120,160,'+'},
    {"H3",510,900,120,160,'p'},
    {"H3",510,660,120,142,'+'},
    {"H3",730,900,150,162,'-'},
    {"ALF3",1067,1852,120,143,'p'},
    {"ALF3",1067,1200,120,124,'+'},
    {"ALF3",1450,1852,136,143,'-'},
    {"PAL6",1120,1950,120,142,'-'},
    {"BGN1H1",590,1990,120,160,'-'},
    {"GS1",1645,3050,120,135,'-'},
    {"GNH3",500,771,120,160,'-'}
};
int lower4(double x){
    int l=floor(10000*x);
    while(exactE(l,10000).h>=x)--l;
    return l;
}
string span(E x){
    ostringstream s;
    s<<fixed<<setprecision(4)<<"["<<lower4(x.l)/1.e4<<","<<-lower4(-x.h)/1.e4<<"]";
    return s.str();
}
void validate(const Run& r){
    Law L(r.name);
    E lo=exactE(r.low,1000), hi=exactE(r.high,1000);
    E range=join(lo,hi);
    profile=(r.mode=='+');excludeProfile=atSeam=false;
    // Enclose the two endpoint masses more tightly than the interior cover.
    initial=.99995;maxstep=1./256;
    E ml=slab(L,lo).masses,mh=slab(L,hi).masses;
    cout<<r.name<<" "<<r.mode<<" "<<r.low<<" "<<r.high<<" "<<span(ml)
        <<" "<<span(mh)<<flush;
    require(ml.h<exactE(r.ml,100).l && mh.l>exactE(r.mh,100).h,"mass bracket");
    // All sweeps check positive sound speed below unity and the radial criterion.
    initial=.995;maxstep=profile?1./32:1./128;
    if(r.name=="GS1"){initial=.9995;maxstep=1./256;}
    auto s=sweep(L,range);
    cout<<" cells "<<s.cells<<" steps "<<s.steps<<" V<"<<-lower4(-s.vmax)/1.e4
        <<" Y<"<<-lower4(-s.Ypeak)/1.e4;
    if(profile)cout<<" A "<<span(s.background);
    if(r.mode=='-'){
        excludeProfile=true;atSeam=r.name=="GNH3";
        if(r.name=="ALF3" || r.name=="H3" || r.name=="BGN1H1"){
            initial=.9995;maxstep=1./512;
        }
        if(atSeam){initial=.99995;maxstep=1./256;}
        auto t=reject(L,range);
        require(t.gap < -exactE(1,1000000).h,"rejection margin");
        require(atSeam?t.y.l>.25:t.y.h<.25,"rejection side");
        cout<<" excluded "<<t.cells<<" "<<(atSeam?"outer":"inner")
            <<" y "<<setprecision(12)<<t.y<<" gap upper "<<t.gap;
    }
    cout<<endl;
}
int main(){
    assert(fegetround()==FE_TONEAREST);
    volatile double a=numeric_limits<double>::denorm_min();
    assert(a>0 && up(0.)==a && a+a>a && down(0.)==-a);
    cout<<setprecision(12);
    try{
        for(auto& run:plans)validate(run);
    }catch(const exception& e){
        cerr<<" UNRESOLVED: "<<e.what()<<endl;return 1;
    }
    cout<<"PASS. All indicated mass brackets, causal and radial comparisons and profile signs."<<endl;
}
'''

def main():
    from argparse import ArgumentParser
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('theory',nargs='?',type=Path,default=DEFAULT,
                        help='Directory containing mechanism/profile and include')
    parser.add_argument('--source',action='store_true',help='Print the C++ translation unit only')
    args=parser.parse_args()
    base=args.theory.resolve()
    text=source(base,DRIVER)
    if args.source:
        sys.stdout.write(text)
        return
    with tempfile.TemporaryDirectory() as folder:
        exe=Path(folder)/'check'
        sp.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-Wall','-Wextra','-Werror',
                '-fno-fast-math','-ffp-contract=off','-I'+str(base/'include'),
                '-x','c++','-','-o',exe],input=text.encode(),check=True,
               env={**os.environ,'TMPDIR':folder})
        sp.run([exe],check=True)
if __name__=='__main__':
    main()
