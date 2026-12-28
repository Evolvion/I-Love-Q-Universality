// Sparse polynomials in a tensor Chebyshev basis with integer error accounting.
// All coefficients and the uniform radius have *the same* denominator, 2^80.
#pragma once
#include <gmpxx.h>
#include <vector>
#include <array>
#include <iostream>
#include <algorithm>
#include <stdexcept>
#include <string>
namespace exact {
using namespace std;
using Z=mpz_class;
const int bits=80,degree=31;
const Z unit=Z(1)<<bits;
inline void check(bool b,const char* s){if(!b)throw runtime_error(s);}
int stride(int i){return 1<<(i*6);}
int get(int key,int i){return (key>>(6*i))&63;}
struct Term{int key;Z c;};
struct P{
    vector<Term> terms;
    Z mass,err;
    P()=default;
    P(long n){if(n){Z z=unit*n;terms.push_back({0,z});mass=abs(z);}}
    P(Z num,Z den){
        check(den>0,"denominator");
        Z z=(num*unit)/den;
        if(z!=0){terms.push_back({0,z});mass=abs(z);}
        err=(z*den==num*unit?0:1);
    }
    bool positive()const{
        for(auto& a:terms)if(!a.key)return 2*a.c>mass+err;
        return false;
    }
};
P axis(int i){P a(1);a.terms[0].key=stride(i);return a;}
// Workspace used only for the duration of a single primitive operation.
struct Scratch{
    vector<Z> c;
    vector<unsigned char> mark;
    vector<int> keys;
    Scratch():c(1<<18),mark(1<<18){}
    void add(int k,const Z& z){
        if(!mark[k]){mark[k]=1;keys.push_back(k);}
        c[k]+=z;
    }
    P take(int shift=0,const Z& incoming=0){
        P out;Z lost=incoming;
        for(int k:keys){
            Z& a=c[k];
            if(get(k,0)>degree||get(k,1)>degree||get(k,2)>degree)lost+=abs(a);
            else if(a!=0){
                Z z;
                mpz_tdiv_q_2exp(z.get_mpz_t(),a.get_mpz_t(),shift);
                // Keep products sparse. Lost terms are charged in full,
                // using the same numerator as for ordinary rounding.
                if(shift==bits+3 && abs(z)<32768)z=0;
                lost+=abs(a-(z<<shift));
                if(z!=0){out.mass+=abs(z);out.terms.push_back({k,std::move(z)});}
            }
            mark[k]=0;a=0;
        }
        keys.clear();
        mpz_cdiv_q_2exp(out.err.get_mpz_t(),lost.get_mpz_t(),shift);
        return out;
    }
} tmp;
P operator-(P a){for(auto& x:a.terms)x.c=-x.c;return a;}
P operator+(const P& a,const P& b){
    for(auto& x:a.terms)tmp.add(x.key,x.c);
    for(auto& x:b.terms)tmp.add(x.key,x.c);
    return tmp.take(0,a.err+b.err);
}
P operator-(const P& a,const P& b){return a+(-b);}
P operator*(const P& a,const P& b){
    Z z;
    for(auto& x:a.terms){
        int i=get(x.key,0),j=get(x.key,1),k=get(x.key,2);
        for(auto& y:b.terms){
            int d=get(y.key,0),e=get(y.key,1),f=get(y.key,2);
            z=x.c*y.c;
            for(int t:{k+f,abs(k-f)})for(int r:{j+e,abs(j-e)}){
                int key=4096*t+64*r;
                tmp.add(key+i+d,z);tmp.add(key+abs(i-d),z);
            }
        }
    }
    return tmp.take(bits+3,8*(a.mass*b.err+b.mass*a.err+a.err*b.err));
}
P pow(P a,int n){
    if(n==0)return 1;
    if(n==1)return a;
    auto b=pow(a,n/2);
    return n%2?b*b*a:b*b;
}
P diff(const P& a,int j){
    check(a.err==0,"derivative of an inexact polynomial");
    for(auto& x:a.terms){
        int m=get(x.key,j);
        for(int k=m-1;k>=0;k-=2)
            tmp.add(x.key-(m-k)*stride(j),m*(k?2:1)*x.c);
    }
    return tmp.take();
}
P edge(const P& a,int j,int sign){
    for(auto& x:a.terms){
        int m=get(x.key,j);
        tmp.add(x.key-m*stride(j),(m%2 && sign<0)?-x.c:x.c);
    }
    return tmp.take(0,a.err);
}
// Compute 2^(degree+1) T_n((1+x)/2) in the Chebyshev basis via monomials.
// T_n(t)=(n/2) sum_j (-1)^j binom(n-j,j)/(n-j) (2t)^(n-2j).
Z binom(int n,int j){
    Z a;mpz_bin_uiui(a.get_mpz_t(),n,j);return a;
}
struct Half {
    Z M[degree+1][degree+1];
    Half(){
        M[0][0]=Z(1)<<(degree+1);
        for(int n=1;n<=degree;n++){
            for(int j=0;2*j<=n;j++){
                Z c=n*binom(n-j,j);
                check(c%(n-j)==0,"Chebyshev coefficient");
                c/=n-j;if(j%2)c=-c;
                for(int l=0;l<=n-2*j;l++)
                    for(int t=0;t<=l;t++)
                        M[n][abs(l-2*t)]+=(c*binom(n-2*j,l)*binom(l,t))<<(degree-l);
            }
            Z sum;
            for(int k=0;k<=n;k++)sum+=M[n][k];
            check(sum==M[0][0],"right endpoint");
        }
    }
} transform;
P halve(const P& a,int j,int s){
    for(auto& x:a.terms){
        int n=get(x.key,j);
        for(int k=0;k<=n;k++){
            if(transform.M[n][k]==0)continue;
            Z q=x.c*transform.M[n][k];
            if(s<0 && (k+n)%2)q=-q;
            tmp.add(x.key-(n-k)*stride(j),q);
        }
    }
    return tmp.take(degree+1,a.err<<(degree+1));
}
struct Count{
    int signs=0,nodes=0,depth=0;
    void prove(const P& a,const char* name,int level=0){
        signs+=(level==0);nodes++;depth=max(level,depth);
        if(a.positive())return;
        if(level>32){
            cerr<<name<<" error units "<<a.err<<" norm "<<a.mass<<endl;
            throw runtime_error("unresolved sign");
        }
        Z w[3];
        for(auto& x:a.terms)for(int j=0;j<3;j++)w[j]+=get(x.key,j)*abs(x.c);
        int d=max_element(w,w+3)-w;
        prove(halve(a,d,-1),name,level+1);
        prove(halve(a,d, 1),name,level+1);
    }
} total;
} // namespace exact
