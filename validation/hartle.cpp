// Unprojected Hartle equations. No projected tide or quadrupole ratios are evolved.
// p and e are in units 10^15 g/cm^3 times c_light^2. The length unit is
// c_light / sqrt(4*pi*G*10^15 g/cm^3). Integrate in enthalpy lost from the centre.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using Vector = std::array<double,9>;
constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double cLight = 2.99792458e10, G = 6.67430e-8, solarGrams = 1.98841e33;
const double lengthKm = cLight / std::sqrt(4*pi*G*1.e15) / 1.e5;
const double solarKm = G*solarGrams/(cLight*cLight)/1.e5;

void require(bool ok, const char* msg) {
    if (!ok) throw std::domain_error(msg);
}

struct Layer {
    double p0, e0, k; // k = d epsilon / dp in the open interval
    // At pressure p the enthalpy above p0 is log((e+p)/(e0+p0))/(1+k).
    double width(double p) const {
        return std::log1p((1+k)*(p-p0)/(e0+p0))/(1+k);
    }
    // t is total enthalpy lost from the centre. v remains to the lower knot.
    Vector rhs(double t, double v, const Vector& y) const {
        double dp = (p0+e0)*std::expm1((1+k)*v)/(1+k);
        double p = p0+dp, e = e0+k*dp;
        // X is squared radius in the specified length unit, b=m/(X r).
        // w is the fluid angular velocity relative to local frames, in inverse
        // length units. u=(D w)/X, with D=d/d log r. The raw Hartle fields are
        // h_H=X*a, v_H=X²*d, h_2=X*h, v_2=X²*l. Y is the Hinderer derivative.
        const auto [X,b,w,u,a,d,h,l,Y] = y;
        const double f=1-2*X*b, U=b+p, H=e+p;
        require(X>0 && f>0 && U>0 && H>0, "invalid_interior_geometry");
        const double g=X*U/f;
        // Choose nu_c=0. The surface value of j restores the exterior normalization.
        const double j2=f*std::exp(-2*t);
        const double A=(e+3*p)/U-4-2*g;
        const double mrot=2*H*w*w/(3*f), nrot=X*u*u/6;
        Vector klog = {
            2*X, e-3*b, X*u, -5*u+(H/f)*(4*w+X*u),
            A*a-2*d/U, -2*U*a/f-4*d,
            A*h-2*l/U+j2*(X*g*(mrot+nrot)+(mrot-nrot)/(2*U)),
            -2*U*h/f-4*l+j2*(1+g)*(mrot+nrot),
            -Y*Y-(Y*(1+X*(p-e))+X*(5*e+9*p+k*H)-6)/f+4*g*g
        };
        for (auto& a1:klog) a1 /= g;
        return klog;
    }

    // Fifth-order Cash-Karp step. Every pressure knot is an exact step boundary.
    Vector advance(double t, double v, double step, const Vector& y) const {
        auto shifted = [&](auto... increments) {
            Vector z=y;
            for (std::size_t i=0;i<z.size();++i)
                z[i] += step*((increments.first*(*increments.second)[i])+...);
            return z;
        };
        auto term = [](double a, const Vector& k1) { return std::make_pair(a,&k1); };
        const auto k1 = rhs(t,v,y);
        const auto k2 = rhs(t+step/5,v-step/5,shifted(term(1./5,k1)));
        const auto k3 = rhs(t+3*step/10,v-3*step/10,shifted(term(3./40,k1),term(9./40,k2)));
        const auto k4 = rhs(t+3*step/5,v-3*step/5,shifted(term(3./10,k1),term(-9./10,k2),
                                                       term(6./5,k3)));
        const auto k5 = rhs(t+step,v-step,shifted(term(-11./54,k1),term(5./2,k2),
                                                 term(-70./27,k3),term(35./27,k4)));
        const auto k6 = rhs(t+7*step/8,v-7*step/8,
                            shifted(term(1631./55296,k1),term(175./512,k2),
                                    term(575./13824,k3),term(44275./110592,k4),
                                    term(253./4096,k5)));
        return shifted(term(37./378,k1),term(250./621,k3),term(125./594,k4),
                       term(512./1771,k6));
    }
};

struct Result {
    double mass, radius, lambda, ibar, qbar, lambdaY;
    int steps;
};

Result surface(const Vector& y, double t, double surfaceDensity, int steps) {
    const auto [X,b,w,u,a,d,h,l,Y] = y;
    const double C=X*b, f=1-2*C;
    require(C>0 && C<.5 && w>0 && u>0, "invalid_surface");
    const double radius=lengthKm*std::sqrt(X);
    const double hh=X*a,vh=X*X*d,hp=X*h,vp=X*X*l;
    const double drag=X*u, j2=f*std::exp(-2*t);
    const double spin=X*j2*drag*drag/36; // J_spin²/R⁴
    const double ibar=drag/((6*w+2*drag)*C*C*C);
    // Closed decaying Schwarzschild pair h_K=(s²-1)Q_2''(s), v_K=-2Q_2'(s).
    // For this catalogue C>=0.094. The independent Hinderer readout below
    // checks the cancellation error of the closed exterior expression.
    const double s=1/C-1, D=s*s-1, logRatio=-std::log1p(-2*C);
    const double hk=1.5*D*logRatio-3*s+2*s/D, vk=6+2/D-3*s*logRatio;
    const double det=hh*vk-vh*hk;
    require(det>0 && spin>0 && hk>0 && vk>0, "singular_exterior");
    const double tide=(f*vh/(C*C)+2*(1-C)*hh/C)/det;
    const double rot=(hh*(vp+spin)-vh*(hp-(1+1/C)*spin))/det;
    const double lambda=8*tide/15, qbar=1+8*rot*std::pow(C,4)/(5*spin);
    // At a finite density surface, y_out = y_in - 4*pi*R³*epsilon_s/M.
    const double yy=Y-surfaceDensity/b;
    const double k=2+2*C*(yy-1)-yy;
    const double den=2*C*(6-3*yy+3*C*(5*yy-8))
        +4*C*C*C*(13-11*yy+C*(3*yy-2)+2*C*C*(1+yy))
        -3*f*f*k*logRatio;
    const double lambdaY=(16./15)*f*f*k/den;
    for (double v:{radius,lambda,ibar,qbar,lambdaY})
        require(std::isfinite(v) && v>0,"invalid_observable");
    return {radius*C/solarKm,radius,lambda,ibar,qbar,lambdaY,steps};
}

Result solve(const std::vector<double>& p, const std::vector<double>& e,
             double pc, int refine) {
    require(p.size()>=2 && p.front()==0 && e.front()>0, "bad_low_pressure_extension");
    require(pc>0 && pc<=p.back(),"central_pressure_out_of_range");
    const int top=int(std::lower_bound(p.begin(),p.end(),pc)-p.begin())-1;
    Vector y{};
    int steps=0;
    double t=0;
    for (int i=top;i>=0;--i) {
        const double slope=(e[i+1]-e[i])/(p[i+1]-p[i]);
        require(slope>0 && std::isfinite(slope),"nonincreasing_eps");
        const Layer layer{p[i],e[i],slope};
        const double ceiling=(i==top?pc:p[i+1]);
        double remaining=layer.width(ceiling);
        require(remaining>0 && std::isfinite(remaining),"bad_layer_width");
        if (i==top) {
            // Centre cut is inside the first layer. Its size falls by a factor
            // of four when the maximum integration step is halved.
            t=std::min(.1*remaining,1.e-10/(1+slope))/(refine*refine);
            const double ec=e[i]+slope*(pc-p[i]), H=ec+pc, U=ec/3+pc;
            const double X=2*t/U;
            y = {X,ec/3-slope*H*t/5,1+.4*H*X,.8*H,1,-U/2,0,H/6,2};
            remaining-=t;
        }
        while (remaining>0) {
            // Control logarithmic change near the centre, fractional enthalpy
            // density change throughout the star and the absolute outer step.
            double dt=std::min(remaining,std::min({.085*t,.028/(1+slope),.0045})/refine);
            require(dt>0 && ++steps<1000000,"step_limit");
            y=layer.advance(t,remaining,dt,y);
            t+=dt;
            remaining-=dt;
        }
    }
    return surface(y,t,e.front(),steps);
}
} // namespace

// Each batch on standard input contains a knot count, central-pressure count,
// (p,e) knots in ascending order, then one central pressure per star.
int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::cout << std::setprecision(17);
    const int refine=argc==2?std::stoi(argv[1]):1;
    if (refine<1 || refine>16) return 2;
    std::size_t n,k;
    while (std::cin>>n>>k) {
        std::vector<double> p(n), e(n);
        for (std::size_t i=0;i<n;++i) if (!(std::cin>>p[i]>>e[i])) return 2;
        for (std::size_t i=0;i<k;++i) {
            double pc;
            if (!(std::cin>>pc)) return 2;
            try {
                auto z=solve(p,e,pc,refine);
                std::cout << "ok " << z.mass << ' ' << z.radius << ' ' << z.lambda << ' '
                    << z.ibar << ' ' << z.qbar << ' ' << z.lambdaY << ' ' << z.steps << '\n';
            } catch (const std::exception& ex) {
                std::cout << "failure:" << ex.what() << '\n';
            }
        }
    }
    return std::cin.eof()?0:2;
}
