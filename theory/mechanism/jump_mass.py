"""Optional physical check, independent of the pressure-integral theorem."""
from pathlib import Path
import tempfile, subprocess, os

def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    folder=Path(__file__).resolve().parent
    model=folder/"profile"/"models.cpp"
    before,match,_=model.read_text().partition("Stats slab(")
    assert match
    # Keep every profile test on the 1.4-solar-mass sequence. On each separate
    # high-mass witness require physical checks only. The profile-sign tests in
    # Stats::test do not enter any step, sound, horizon or radial inequalities.
    marker="void test(E lower,const string& name){"
    assert before.count(marker)==1 and before.count(".03125")==2
    before=before.replace(marker,marker+"\n        if(!checkProfile)return;")
    before=before.replace(".03125",".00390625")  # maximum step 1/256
    code="static bool checkProfile=true;\n"+before+DRIVER
    with tempfile.TemporaryDirectory() as t:
        exe=Path(t)/"hybrids"
        flags=["-std=c++17","-O3","-Wall","-Wextra","-Werror","-fno-fast-math",
               "-ffp-contract=off","-I"+str(model.parent),"-I"+str(folder.parent/"include")]
        subprocess.run([os.environ.get("CXX","c++"),*flags,"-x","c++","-","-o",exe],
                       input=code.encode(),check=True)
        subprocess.run([exe],check=True)

DRIVER=r'''
struct Example {
    Law L;
    E ratio,gamma,outside,inside,pressure,density;
    Example(string name,E x,E J,E G):L(name),ratio(J),gamma(G) {
        auto rho=[&](int i,E value){
            return powpos(value*L.a[i]/((1-value/(L.g[i]-1))*L.k[i]),1/(L.g[i]-1));
        };
        outside=rho(4,x);
        assert(outside.l>L.r[4].h && outside.h<L.r[5].l);
        pressure=L.p(4,outside);
        density=L.H(4,outside)-pressure;
        inside=outside*(J+x)/(1+x);
        L.r[6]=2;L.g[5]=G;L.r[5]=inside;
        L.k[5]=pressure/powpos(inside,G);
        L.a[5]=(J*density-pressure/(G-1))/inside;
        assert(L.a[5].positive());
    }
    E centre(E A)const{
        E x=11*A/(25-11*A);
        return powpos(x*L.a[5]/((1-x/(gamma-1))*L.k[5]),1/(gamma-1));
    }
    Stats slab(E rc,bool matched=false)const{
        Stats s;
        E rs((checkProfile?.995:.99995)*rc.l),cut(1.e-11);
        assert(rs.positive() && rs.h<rc.l);
        assert(L.find(rs)==5 && L.find(E(rc.h))==5);
        Star y=start(L,rc,rs,s);
        y=layer(L,5,rs,inside,y,s);
        // B is continuous. Both conversion prescriptions are bounded by rapid.
        E D=(ratio-1)*density,Hin=ratio*density+pressure,Hout=density+pressure;
        E B=y.w+ratio*density, F=1-2*y.x*B/3;
        require(F.positive()&&D.positive(),"jump data");
        E g=y.x*(B/3+pressure)/F;
        require(g.positive(),"jump gravity");
        E Y=(Hout*s.Y+D/g)/Hin;
        require(Y.positive(),"rapid transfer");
        s.Y=matched?max(4.0,Y.h):Y.h;
        s.Ypeak=max(s.Ypeak,s.Y);
        y.w=y.w+D;
        rs=outside;
        for(int i=4;i>=0;--i){
            E end=i?L.r[i]:cut;
            y=layer(L,i,rs,end,y,s);
            rs=end;
        }
        surface(L,cut,y,s);s.cells=1;
        return s;
    }
    Stats family(E range,int depth=0)const{
        try{return slab(range);}
        catch(const StepError& e){
            if(depth>16){cerr<<"unresolved "<<range<<" "<<e.what()<<endl;throw;}
        }
        auto s=family(E(range.l,range.mid()),depth+1);
        s.merge(family(E(range.mid(),range.h),depth+1));
        return s;
    }
};
void example(string name,E x,E low,E high,E bigA){
    checkProfile=true;
    Example star(name,x,exactE(11,10),exactE(19,5));
    cout<<name<<" A "<<join(low,high)<<endl;
    E l=star.centre(low),h=star.centre(high);
    cout<<"rho outer "<<star.outside<<" inner "<<star.inside<<" eps outer "<<star.density
        <<" p_t "<<star.pressure<<" rho_c range "<<l<<" "<<h<<endl;
    E ml=star.slab(l).masses,mh=star.slab(h).masses;
    cout<<"M_low "<<ml<<" M_high "<<mh<<endl;
    auto s=star.family(join(l,h));
    cout<<"cells "<<s.cells<<" steps "<<s.steps<<" trace "<<s.background<<" C "<<s.compact
        <<" sound speed squared <= "<<s.vmax<<" radial ratio through cutoff <= "<<s.Ypeak<<endl;
    assert(ml.h<exactE(7,5).l&&mh.l>exactE(7,5).h);
    auto mid=star.slab(star.centre(name=="SLy"?exactE(312,1000):exactE(222,1000)),true);
    cout<<"matched ordinary M "<<mid.masses<<" C "<<mid.compact<<" radial cutoff bound "<<mid.Y<<" peak "<<mid.Ypeak<<endl;
    checkProfile=false;
    E big=star.centre(bigA);
    auto t=star.slab(big);
    cout<<"M > 2 "<<t.masses<<" peak "<<t.vmax<<" radial ratio "<<t.Ypeak<<endl;
    assert(t.masses.l>2.);
    auto heavy=star.slab(big,true);
    assert(heavy.masses.l>2.);
    // Validate the coarse mantle data used in transition/check.cpp.
    auto enclosed6=[](E v,int lo,int hi){
        assert(v.l>exactE(lo,1000000).h && v.h<exactE(hi,1000000).l);
    };
    if(name=="SLy"){
        enclosed6(star.density,445703,445704);enclosed6(star.outside,429472,429473);
    }else{
        assert(name=="H4");
        enclosed6(star.density,148069,148070);enclosed6(star.outside,144966,144967);
    }
    cout<<"matched heavy M "<<heavy.masses<<" C "<<heavy.compact<<" radial cutoff bound "<<heavy.Y<<" peak "<<heavy.Ypeak<<endl;
}
int main(){
    assert(fegetround()==FE_TONEAREST);
    volatile double a=numeric_limits<double>::denorm_min();
    assert(a>0 && a+a>a && up(0.)==a && down(0.)==-a);
    cout<<setprecision(10);
    example("SLy",exactE(38,1000),exactE(310,1000),exactE(314,1000),exactE(560,1000));
    example("H4",exactE(95,10000),exactE(221,1000),exactE(225,1000),exactE(360,1000));
    cout<<"PASS. Fixed transition mass bracket and radial stability."<<endl;
}
'''
if __name__=='__main__': main()
