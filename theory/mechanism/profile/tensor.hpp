#pragma once
#include "interval.hpp"
#include <cstdint>
#include <utility>
#include <cstdlib>
// Three Chebyshev variables. Coefficients are signed dyadic integers with
// a common binary exponent. All rounding/truncation is charged in sup norm.
namespace tensor {
using Wide=__int128_t;
using Small=int64_t;
inline Wide mag(Wide v){return v<0?-v:v;}
#ifdef ONE_SIDED
constexpr bool oneSided=true;
#else
constexpr bool oneSided=false;
#endif
constexpr int cap=oneSided ? 30 : 24,bits=60;
constexpr int stride(int d){return 1<<(6*d);}
constexpr int pack(int j,int k,int l){return j+64*k+4096*l;}
constexpr int idx(int key,int i){return (key>>(6*i))&63;}
inline bool admissible(int k){return idx(k,0)<=cap&&idx(k,1)<=cap&&idx(k,2)<=cap;}
inline double norm(Wide n,int e){
    if(n==0)return 0;
    assert(n>0&&e>=-980&&e<800);
    return up(ldexp(up((double)n),e));
}
inline double addpos(double a,double b){return b==0?a:(a==0?b:up(a+b));}
inline double mulpos(double a,double b){return (a==0||b==0)?0:up(a*b);}
inline int width(Wide a){
    assert(a>0);
    uint64_t h=uint64_t(a>>64);
    return h?128-__builtin_clzll(h):64-__builtin_clzll(uint64_t(a));
}
struct Term {int key;Small val;};
struct P {
    vector<Term> t;
    int e=-900; // scale is 2^e
    Small sum=0; // sum of absolute integer coefficients below 2^60
    double r=0; // omitted uniform error
    P(double a=0) {
        if(a==0)return;
        assert(isfinite(a));
        double m=frexp(a,&e);
        auto v=Small(ldexp(m,bits));e-=bits;
        sum=abs(v);t.push_back({0,v});
        assert(ldexp((double)v,e)==a);
    }
    explicit P(E a):P(a.mid()){r=(a-E(a.mid())).absmax();}
    double bound()const{return norm(sum,e);}
    Small constant()const{for(auto a:t)if(!a.key)return a.val;return 0;}
    bool positive()const{
        Small s=2*constant()-sum;
        return s>0&&down(ldexp(down(double(s)),e))>r;
    }
    P half(int dim,int sign)const;
    P edge(int dim,int sign)const;
};
// No calls to tensor arithmetic inside a work buffer operation.
struct Work {
    static constexpr int N=64*64*64;
    Wide acc[N]{};
    bool marked[N]{};
    vector<int> used;
    void put(int k,Wide u){
        if(!u)return;
        if(!marked[k]){marked[k]=true;used.push_back(k);}
        acc[k]+=u;
    }
    P finish(int e,double rem,bool trim=true){
        Wide s=0;for(int key:used)s+=mag(acc[key]);
        int shift=s?width(s)-bits:0;
        // Exact or rounded towards zero. Each discarded bit charged below.
        int right=max(0,shift),left=max(0,-shift);
        Wide dropped=0;
        P p;p.t.reserve(used.size());p.e=e+shift;
        for(int key:used){
            Wide a=acc[key],b=mag(a),q=(b>>right)<<left;
            if(!admissible(key)||(trim&&q<64))q=0;
            if(q){
                p.sum+=Small(q);
                p.t.push_back({key,Small(a<0?-q:q)});
            }
            dropped+=b-((q>>left)<<right);
            acc[key]=0;marked[key]=false;
        }
        used.clear();
        p.r=addpos(rem,norm(dropped,e));
        assert(p.sum>=0 && p.sum<(Small(1)<<bits));
        if(!p.sum)p.e=-900;
        return p;
    }
};
static Work buf;
inline P operator-(P a){for(auto& x:a.t)x.val=-x.val;return a;}
inline P operator+(const P& a,const P& b){
    int e=max(a.e,b.e);
    double r=addpos(a.r,b.r);
    // Provide 60 guard bits when aligning exponents.
    for(const P* p:{&a,&b}){
        int shift=60+p->e-e;
        if(shift<0){
            r=addpos(r,p->bound());
        }else{
            for(auto x:p->t)buf.put(x.key,Wide(x.val)*(Wide(1)<<shift));
        }
    }
    return buf.finish(e-60,r);
}
inline P operator-(const P& a,const P& b){return a+(-b);}
inline P operator*(const P& a,const P& b){
    double err=addpos(mulpos(a.r,b.bound()),mulpos(b.r,addpos(a.bound(),a.r)));
    // T_i T_j = (T_{i+j}+T_|i-j|)/2 in each coordinate.
    // 8 ||a||_1 ||b||_1 < 2^123 in the common integer units.
    if(a.t.empty()||b.t.empty()){P o;o.r=err;return o;}
    for(auto x:a.t){
        int i=idx(x.key,0),j=idx(x.key,1),k=idx(x.key,2);
        for(auto y:b.t){
            int d=idx(y.key,0),e=idx(y.key,1),f=idx(y.key,2);
            Wide product=Wide(x.val)*y.val;
            int k0=4096*(k+f),k1=4096*abs(k-f);
            int j0=64*(j+e),j1=64*abs(j-e);
            int i0=i+d,i1=abs(i-d);
            buf.put(k0+j0+i0,product);buf.put(k0+j0+i1,product);
            buf.put(k0+j1+i0,product);buf.put(k0+j1+i1,product);
            buf.put(k1+j0+i0,product);buf.put(k1+j0+i1,product);
            buf.put(k1+j1+i0,product);buf.put(k1+j1+i1,product);
        }
    }
    return buf.finish(a.e+b.e-3,err);
}
inline P power(P x,int n){
    if(n==0)return P(1);
    if(n==1)return x;
    P q=power(x*x,n/2);return n%2==0?q:q*x;
}
inline P var(int i){P a(1);a.t[0].key=stride(i);return a;}
inline P rat(int a,int b){return P(exactE(a,b));}
// sub[m][n] is the coefficient of T_n(u) in 2^m T_m((1+u)/2).
struct Half {
    Small sub[cap+1][cap+1]{};
    Half(){
        sub[0][0]=1;sub[1][0]=sub[1][1]=1;
        for(int m=2;m<=cap;m++){
            for(int j=0;j<m;j++){
                Small x=sub[m-1][j];
                sub[m][j]+=2*x-4*sub[m-2][j];
                sub[m][abs(j-1)]+=x;sub[m][j+1]+=x;
            }
            Small sum=0;for(auto u:sub[m])sum+=abs(u);
            assert(sum<(Small(1)<<(oneSided?34:32)));
        }
    }
};
static const Half halves;
inline P P::half(int d,int sign)const{
    for(auto a:t){
        int i=idx(a.key,d),base=a.key-i*stride(d);
        Wide b=Wide(a.val)*(Wide(1)<<(cap-i));
        for(int j=0;j<=i;j++){
            Wide q=halves.sub[i][j]*b;
            buf.put(base+j*stride(d),(sign<0&&(i+j)%2)?-q:q);
        }
    }
    return buf.finish(e-cap,r);
}
inline P P::edge(int d,int sign)const{
    for(auto a:t){
        int i=idx(a.key,d);
        buf.put(a.key-i*stride(d),sign<0&&i%2?-a.val:a.val);
    }
    return buf.finish(e,r);
}
inline P derivative(const P& a,int d){
    // Only differentiate the exact input tensor, before any trimming.
    assert(a.r==0);
    for(auto x:a.t){
        int i=idx(x.key,d),base=x.key-stride(d)*i;
        for(int j=i-1;j>=0;j-=2)
            buf.put(base+j*stride(d),Wide(x.val)*i*(j==0?1:2));
    }
    return buf.finish(a.e,0.);
}
struct Checks{
    size_t nodes=0;int depth=0,passed=0;
    array<double,3> mid{0,0,0},rad{1,1,1};
    bool certify(const P& p,int level=0){
        nodes++;depth=max(level,depth);
        if(p.positive())return true;
        double infl[3]{};
        for(auto a:p.t)for(int j=0;j<3;j++)
            infl[j]+=double(abs(a.val))*idx(a.key,j);
        int d=max_element(infl,infl+3)-infl;
        if(level>=30||!infl[d]||p.constant()<=-p.sum/2){
            cerr<<"  at "<<mid[0]<<" "<<mid[1]<<" "<<mid[2]
                <<" norm "<<p.bound()<<" c0 "<<ldexp(double(p.constant()),p.e)<<" err "<<p.r<<endl;
            return false;
        }
        rad[d]*=.5;mid[d]-=rad[d];
        bool ok=certify(p.half(d,-1),level+1);
        mid[d]+=2*rad[d];
        if(ok)ok=certify(p.half(d,1),level+1);
        mid[d]-=rad[d];rad[d]*=2;
        return ok;
    }
    void require(const P& p,const char *label){
        if(!certify(p))throw runtime_error(string("Unresolved sign in ")+label);
        passed++;
    }
};
} // namespace tensor
