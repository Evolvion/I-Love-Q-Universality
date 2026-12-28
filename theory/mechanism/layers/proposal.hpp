#pragma once
#include "bridge.hpp"
// Nonrigorous Taylor proposals. The verification uses the exact midpoint
// polynomial as a candidate and recomputes its residual from scratch.
namespace proposal {
constexpr int N=36;
using Seq=array<B,N+1>;
struct Node{
    Seq q;
    char op;
    int a,b;
};
static vector<Node> tape;
struct Symbol{
    int k;
    Symbol(char op,int a,int b):k(int(tape.size())){tape.push_back({{},op,a,b});}
    Symbol():Symbol(' ',0,0){}
    Symbol(int x):Symbol(){tape[k].q[0]=x;}
    explicit Symbol(const P&p):Symbol(){
        for(int i=0;i<=min(N,p.size());i++)tape[k].q[i]=p[i].mid();
    }
    Seq& get()const{return tape[k].q;}
    friend Symbol operator+(Symbol a,Symbol b){return Symbol('+',a.k,b.k);}
    friend Symbol operator-(Symbol a,Symbol b){return Symbol('-',a.k,b.k);}
    friend Symbol operator-(Symbol a){return 0-a;}
    friend Symbol operator*(Symbol a,Symbol b){return Symbol('*',a.k,b.k);}
    friend Symbol operator/(Symbol a,Symbol b){return Symbol('/',a.k,b.k);}
};
void eval(int n){
    for(auto& node:tape){
        if(node.op==' ')continue;
        auto& a=tape[node.a].q;
        auto& b=tape[node.b].q;
        auto& u=node.q[n];
        if(node.op=='+')u=a[n]+b[n];
        if(node.op=='-')u=a[n]-b[n];
        if(node.op=='*'){
            arb_zero(u.v);
            for(int j=0;j<=n;j++)arb_addmul(u.v,a[j].v,b[n-j].v,prec);
        }
        if(node.op=='/'){
            u=a[n];
            for(int j=1;j<=n;j++)arb_submul(u.v,b[j].v,node.q[n-j].v,prec);
            u=u/b[0];
        }
        u=u.mid();
    }
}
Vec<P> propose(const Slice& d,Vec<B> start,int nmax){
    test(nmax<=N,"degree");
    tape.clear();tape.reserve(220);
    Vec<Symbol> y;
    for(int i=0;i<nv;i++)y[i].get()[0]=start[i].mid();
    auto f=flow(Symbol(d.s),Symbol(d.p),Symbol(d.dp),Symbol(d.e),Symbol(d.de),y);
    bool centre=arb_is_zero(d.s0.v);
    Mat<B> j;
    if(centre)j=jac(0,d.p[0],d.dp[0],d.e[0],d.de[0],start);
    for(int n=0;n<nmax;n++){
        eval(n);
        if(centre){
            const int order[]={1,0,2,3,4,5,6,7};
            int k=n+1;
            eval(k);
            for(int i:order){
                B a=f[i].get()[k];
                for(int l:order){
                    if(i==l)break;
                    a=a+j[i][l]*y[l].get()[k];
                }
                y[i].get()[k]=(a/(k-j[i][i])).mid();
            }
        }else for(int i=0;i<nv;i++)
            y[i].get()[n+1]=(d.ds*(f[i].get()[n]-n*y[i].get()[n])/(d.s0*(n+1))).mid();
    }
    Vec<P> out;
    for(int j=0;j<nv;j++)for(int k=0;k<=nmax;k++){
        test(arb_is_finite(y[j].get()[k].v),"invalid proposal");
        out[j].set(k,y[j].get()[k]);
    }
    return out;
}
}
struct Segment {
    B t0,end;
    int phase,n;
};
vector<Segment> route(const Law& l,int which,bool ref){
    B t=which?l.hi:l.lo;
    if(ref)return {{t,1,-1,l.nlo+(which?l.nhi:0)}};
    vector<Segment> chunks;
    auto band=[&](int j){
        auto& e=l.edge[j];
        for(int k=l.m-1;k>=0;k--){
            B a=e[k],b=e[k+1],length=b-a;
            int n=1;
            B base=(e[l.m]-e[0])/(j?l.nhi:l.nlo);
            while(length>n*base)n++;
            // Maintain a short log-s step after any change of polynomial.
            if(!(j==which&&k==l.m-1))
                while((l.fine?16:11)*length>n*(t-b))n++;
            chunks.push_back({b,a,3+j*l.m+k,n});
        }
    };
    if(which)band(1);
    band(0);
    chunks.push_back({l.tip,1,2,l.nt});
    return chunks;
}
Vec<B> value(const Vec<P>& y){
    Vec<B> z;
    for(int i=0;i<nv;i++)z[i]=y[i].val(1).mid();
    return z;
}
Vec<B> solve(const Law& l,int which,bool ref,const Params&a,int deg){
    B t=which?l.hi:l.lo;
    Vec<B> end;
    bool first=true;
    for(auto seg:route(l,which,ref))for(int j=0;j<seg.n;j++){
        Slice d(l,t,seg.t0,seg.end,seg.phase,j,seg.n,a);
        if(first){end=initial(d);first=false;}
        end=value(proposal::propose(d,end,deg));
    }
    return end;
}
