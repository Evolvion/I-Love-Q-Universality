#include "proposal.hpp"
int main(int argc,char**argv){
    bool sly=argc==1||string(argv[1])=="SLy";
    Law l(sly,false);
    Params a;
    int deg=argc>2?stoi(argv[2]):24;
    for(int j=0;j<2;j++){
        auto goal=solve(l,j,true,a,deg);
        cerr<<j<<" target ";for(auto& x:goal)cerr<<x<<" ";cerr<<endl;
        for(int iter=0;iter<12;iter++){
            auto y=solve(l,j,false,a,deg);
            B norm;
            for(int i=0;i<ns;i++)norm=norm+mag(y[i]-goal[i]);
            cerr<<"step "<<iter<<" err "<<norm<<" radial "<<y[nv-1]<<endl;
            if(B("1e-46")>norm)break;
            test(iter<11,"Newton failed");
            Square<ns> jac;
            B delta("1e-19");
            for(int k=0;k<ns;k++){
                auto b=a;
                b[ns*j+k]=b[ns*j+k]+delta;
                auto q=solve(l,j,false,b,deg);
                for(int i=0;i<ns;i++)jac[i][k]=(q[i]-y[i])/delta;
            }
            auto ai=invert<ns>(jac);
            for(int k=0;k<ns;k++){
                auto& w=a[ns*j+k];
                for(int i=0;i<ns;i++)w=(w-ai[k][i]*(y[i]-goal[i])).mid();
            }
        }
        for(int k=0;k<ns;k++){
            char *number=arb_get_str(a[ns*j+k].v,48,ARB_STR_NO_RADIUS);
            cout<<number<<endl;
            flint_free(number);
        }
    }
}
