#include "profile.hpp"

struct Enclosure {
    Vec<B> error;
    Vec<B> base;
    array<Vec<B>,2*ns> dir;
    B speed,layer,radial,tipRad,edgeRad;
};
Enclosure run(const Law& l,int which,bool ref,const Params&a,B w,int degree){
    int n=ref?0:(which+1)*ns;
    B tc=which?l.hi:l.lo;
    vector<Vec<B>> edge(n+1);
    Enclosure E;
    Profile profile;
    bool first=true,firstLayer=true;
    for(const auto& seg:route(l,which,ref))for(int j=0;j<seg.n;++j){
        try{
            Slice d(l,tc,seg.t0,seg.end,seg.phase,j,seg.n,a);
            Vec<P> y;
            Vec<B> radius{},err{},seam{};
            B re,rde;
            for(int k=0;k<=n;++k){
                auto ak=a;
                if(k>0)ak[k-1]=ak[k-1]+w;
                Slice dk(l,tc,seg.t0,seg.end,seg.phase,j,seg.n,ak);
                if(first)edge[k]=initial(dk);
                auto q=proposal::propose(dk,edge[k],degree);
                if(!k)y=q;
                else{
                    re=re+mag((dk.e-d.e).box());
                    rde=rde+mag((dk.de-d.de).box());
                }
                auto res=cleared(dk,q);
                int weight=k==0?n+1:1;
                for(int i=0;i<nv;++i){
                    seam[i]=seam[i]+weight*mag(q[i][0]-edge[k][i]);
                    edge[k][i]=q[i].val(1);
                    if(k>0)radius[i]=radius[i]+mag((q[i]-y[i]).box());
                    err[i]=err[i]+weight*res[i].norm();
                }
            }
            Slab box(d,y,re,rde,radius,0);
            Slab guard(d,y,re,rde,radius,tube);
            if(!which)profile.visit(d,y,radius,re,rde);
            auto div=box.multipliers();
            Vec<B> second;
            if(n)second=box.curvature(radius,re,rde);
            for(int i=0;i<nv;i++){
                err[i]=(err[i]/div[i]+(n+1)*second[i]/2).upper();
                E.error[i]=(E.error[i]+seam[i]).upper();
                test(tube>E.error[i],"seam");
            }
            E.error=transport(d,E.error,err,guard);
            B speed=guard.dp/guard.de;
            E.speed=first?speed:hull(E.speed,speed);
            E.radial=first?guard.box[nv-1]:hull(E.radial,guard.box[nv-1]);
            if(seg.phase==2){
                if(firstLayer)E.tipRad=root(d.s0*(y[0][0]+rad(radius[0]+E.error[0])),2);
                E.layer=firstLayer?speed:hull(E.layer,speed);
                firstLayer=false;
            }
            first=false;
        }catch(const exception& x){
            cerr<<"star "<<which<<" ref "<<ref<<" phase "<<seg.phase<<" slab "<<j<<"/"<<seg.n<<" "<<x.what()<<endl;
            throw;
        }
    }
    if(!which)cout<<"profile "<<profile.cells<<" pieces, A "<<profile.amin<<" to "<<profile.amax<<" gap >= "<<profile.margin<<endl;
    E.base=edge[0];
    for(int k=0;k<n;++k)for(int i=0;i<nv;++i)E.dir[k][i]=edge[k+1][i]-edge[0][i];
    B Send=E.base[0]+rad(E.error[0]);
    for(int k=0;k<n;++k)Send=Send+rad(mag(E.dir[k][0]));
    E.edgeRad=root((1-1/tc)*Send,2);
    B R=E.base[nv-1]+rad(E.error[nv-1]);
    for(int k=0;k<n;++k)R=R+rad(mag(E.dir[k][nv-1]));
    if(!ref)test(4>R && R>0,"outer transfer");
    auto ends=[](B v){cout<<(-(-v).upper()).str(9)<<" to "<<v.upper().str(9);};
    cout<<(which?"heavy":"ordinary")<<(ref?" reference":" replacement")<<": cs2 ";
    ends(E.speed);
    if(!ref){cout<<", ramp ";ends(E.layer);}
    cout<<"  Yt "<<R<<" max Y "<<E.radial.upper().str(9)<<endl;
    cout<<"error ";for(auto& x:E.error)cout<<setprecision(4)<<x.top()<<" ";cout<<endl;
    return E;
}
int main(int argc,char**argv){
    try{
        test(argc>=2&&(string(argv[1])=="SLy"||string(argv[1])=="H4"),"SLy or H4");
        Law l(string(argv[1])=="SLy",argc>=5&&string(argv[4])=="refined");
        Params a;
        for(auto& x:a){string s;test(bool(cin>>s),"missing amplitude");x=B(s);}
        string extra;
        test(!(cin>>extra)&&cin.eof(),"unexpected trailing data");
        B w(argc>=3?argv[2]:(ns==7?"1e-18":"1e-17"));
        int degree=argc>=4?stoi(argv[3]):32;
        test(w>0&&degree>0&&degree<=proposal::N,"options");
        cout<<argv[1]<<", "<<ns<<" matches per star, pressure fraction "<<l.span<<", half-width "<<w<<" degree "<<degree<<endl;
        Square<2*ns> C;
        Params r,err;
        for(int h=0;h<2;++h){
            auto ref=run(l,h,true,a,w,degree);
            auto alt=run(l,h,false,a,w,degree);
            // e_out in units 10^15 g/cm^3. Bounds checked by ../jump_mass.py.
            B eo=(string(argv[1])=="SLy"?hull(445703,445704):hull(148069,148070))/1000000;
            B pi;arb_const_pi(pi.v,prec);
            B width=(alt.edgeRad-alt.tipRad)*299792458/root(4*pi*66743*1000*eo,2);
            test((ns==7?(width>rat(1,2) && 6>width):(width>10 && 34>width)),"layer thickness in metres");
            cout<<"layer thickness (m) "<<width<<endl;
            for(int i=0;i<ns;++i){
                int k=h*ns+i;
                r[k]=alt.base[i]-ref.base[i];
                err[k]=alt.error[i]+ref.error[i];
                for(int j=0;j<2*ns;++j)C[k][j]=alt.dir[j][i];
            }
        }
        auto Q=invert<2*ns>(C);
        B maxrow;
        for(int i=0;i<2*ns;++i){
            B v,nonlin,linear;
            for(int k=0;k<2*ns;++k){
                v=v+Q[i][k]*r[k];
                nonlin=nonlin+mag(Q[i][k])*err[k];
            }
            for(int j=0;j<2*ns;++j){
                B z(i==j);
                for(int k=0;k<2*ns;++k)z=z-Q[i][k]*C[k][j];
                linear=linear+mag(z);
            }
            B total=mag(v)+linear+nonlin;
            cout<<i<<" offset "<<mag(v).top()<<" linear "<<linear.top()<<" remainder "<<nonlin.top()<<endl;
            maxrow=bigger(maxrow,total);
        }
        test(1>maxrow,"Brouwer test failed");
        cout<<"PASS. One continuous law, two exact matches. Cube image radius <= "<<maxrow<<endl;
    }catch(const exception& e){
        cerr<<"NOT PROVED: "<<e.what()<<endl;return 1;
    }
}
