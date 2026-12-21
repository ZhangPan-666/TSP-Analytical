#pragma once
#include "../../TSP/C++/_TSP_core.h"
#include "../../TSP/C++/_TSP_runtime.h"

#ifndef TSP_MMSI_INCLUDED
#define TSP_MMSI_INCLUDED
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace TSP_MMSI { namespace radial {
inline double Expm1(double x) {return std::expm1(x);}
inline double LogRatio(const double a, const double b) {
    const double r = (a - b) / b;
    if (std::abs(r) < 0.25) {
        return std::log1p(r);
    }
    return std::log(a / b);
}

inline double StablePowerIntegral(const int alpha, const double q1, const double q2) {
    if (q1 <= 0.0 || q2 <= 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    if (q1 == q2) {
        return 0.0;
    }

    const double logRatio = LogRatio(q2, q1);

    if (alpha == -1) {
        return logRatio;
    }

    const int betaInt = alpha + 1;
    const double beta = static_cast<double>(betaInt);
    return std::pow(q1, beta) * std::expm1(beta * logRatio) / beta;
}

inline double BaseMomentSmallB(const double u1, const double u2, const double b, const int n, const int k) {
    if (u1 * u2 <= 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    const double sigma = (u1 > 0.0) ? 1.0 : -1.0;
    const double q1 = std::min(std::abs(u1), std::abs(u2));
    const double q2 = std::max(std::abs(u1), std::abs(u2));

    const double eta=b/q1,logRatio=LogRatio(q2,q1);
    double coefficient=1,sum=0;
    for(int j=0;j<80;++j) {
        const int beta=k-n-2*j+1;
        const double integral=beta?std::expm1(beta*logRatio)/beta:logRatio;
        const double term=coefficient*integral;sum+=term;
        if(j>2&&std::abs(term)<2e-17*std::abs(sum))break;
        coefficient*=-(.5*n+j)/(j+1)*eta*eta;
    }
    return (k%2?sigma:1)*std::pow(q1,k-n+1)*sum;
}

inline double StableSqrtDifference(const double u1, const double u2, const double L1, const double L2) {
    return (u2 - u1) * (u2 + u1) / (L2 + L1);
}

inline double StableUOverPowerDifference(const double u1, const double u2, const double L1, const double L2,
                                         const int power, bool& reliable) {
    if (u1 == 0.0 || u2 == 0.0 || u1 * u2 < 0.0) {
        return u2 / std::pow(L2, power) - u1 / std::pow(L1, power);
    }

    const double logU = LogRatio(std::abs(u2), std::abs(u1));
    const double dL = StableSqrtDifference(u1, u2, L1, L2);
    const double logL = std::abs(dL)<0.25*L1?std::log1p(dL/L1):std::log(L2/L1);
    const double deltaLog = logU - static_cast<double>(power) * logL;
    const double logScale = std::abs(logU) + static_cast<double>(power) * std::abs(logL);
    if (std::abs(deltaLog) <= 1.0e-10 * logScale) {
        reliable = false;
    }

    const double value1 = u1 / std::pow(L1, power);
    return value1 * std::expm1(deltaLog);
}

inline double StableInversePowerDifference(const double u1, const double u2, const double L1, const double L2,
                                           const int power) {
    const double dL = StableSqrtDifference(u1, u2, L1, L2);
    const double logL = std::abs(dL)<0.25*L1?std::log1p(dL/L1):std::log(L2/L1);
    return std::pow(L1, -power) * std::expm1(-static_cast<double>(power) * logL);
}

inline void StableBaseMomentDiffTable(const double u1, const double u2, const double b, const int n, const int maxK,
                                      double* output, bool& reliable) {
    reliable = true;
    const double b2 = b * b;
    const double L1 = std::hypot(u1, b);
    const double L2 = std::hypot(u2, b);
    double D[4][7] = {};

    if (u1 > 0.0 && u2 > 0.0) {
        D[0][0] = LogRatio(u2 + L2, u1 + L1);
    } else if (u1 < 0.0 && u2 < 0.0) {
        D[0][0] = LogRatio(L1 - u1, L2 - u2);
    } else {
        D[0][0] = std::asinh(u2 / b) - std::asinh(u1 / b);
    }

    if (maxK >= 1) {
        D[0][1] = StableSqrtDifference(u1, u2, L1, L2);
    }
    if (maxK >= 2) {
        double deltaUL;
        if (u1 * u2 > 0.0) {
            const double denominator = u2 * L2 + u1 * L1;
            if (denominator == 0.0) {
                reliable = false;
                deltaUL = u2 * L2 - u1 * L1;
            } else {
                deltaUL = (u2 - u1) * (u2 + u1) * (u2 * u2 + u1 * u1 + b2) / denominator;
            }
        } else {
            deltaUL = u2 * L2 - u1 * L1;
        }
        D[0][2] = 0.5 * (deltaUL - b2 * D[0][0]);
    }

    const int targetIndex = (n - 1) / 2;
    for (int index = 1; index <= targetIndex; ++index) {
        const int currentN = 2 * index + 1;
        const int power = currentN - 2;
        const double inv = 1.0 / (static_cast<double>(power) * b2);
        bool endpointReliable = true;
        const double endpoint0 = StableUOverPowerDifference(u1, u2, L1, L2, power, endpointReliable);
        const double term0 = inv * endpoint0;
        const double term1 = static_cast<double>(currentN - 3) * inv * D[index - 1][0];
        D[index][0] = term0 + term1;
        reliable = reliable && endpointReliable;
        if (currentN > 3 && std::abs(D[index][0]) <= 1.0e-10 * (std::abs(term0) + std::abs(term1))) {
            reliable = false;
        }

        if (maxK >= 1) {
            D[index][1] = -StableInversePowerDifference(u1, u2, L1, L2, power) / static_cast<double>(power);
        }

        const int supportedMaxK = currentN == 3 ? 3 : (currentN == 5 ? 4 : 6);
        for (int currentK = 2; currentK <= std::min(maxK, supportedMaxK); ++currentK) {
            const double first = D[index - 1][currentK - 2];
            const double second = b2 * D[index][currentK - 2];
            D[index][currentK] = std::fma(-b2, D[index][currentK - 2], first);
            if (std::abs(D[index][currentK]) <= 1.0e-10 * (std::abs(first) + std::abs(second))) {
                reliable = false;
            }
        }
    }

    for (int currentK = 0; currentK <= maxK; ++currentK) {
        output[currentK] = D[targetIndex][currentK];
        reliable = reliable && std::isfinite(output[currentK]);
    }
}

inline void ExtendedMomentTable(const dd_real&a,const dd_real&b,const dd_real&h,dd_real output[4][7]) {
    for(int endpoint=0;endpoint<2;++endpoint) {
        const dd_real u=endpoint?b:a,h2=h*h,L=sqrt(u*u+h2),z=u/L,z2=z*z,z3=z*z2,z5=z3*z2;
        const dd_real A=u>=0?log(u+L)-log(h):log(h)-log(L-u);
        const dd_real inv=1/L,inv3=inv*inv*inv,inv5=inv3*inv*inv;
        dd_real v[4][7]{};
        v[0][0]=A;v[0][1]=L;v[0][2]=(u*L-h2*A)/2;
        v[1][0]=z/h2;v[1][1]=-inv;v[1][2]=A-z;v[1][3]=L+h2*inv;
        v[2][0]=(z-z3/3)/(h2*h2);v[2][1]=-inv3/3;v[2][2]=z3/(3*h2);
        v[2][3]=-inv+h2*inv3/3;v[2][4]=A-z-z3/3;
        v[3][0]=(z-2*z3/3+z5/5)/(h2*h2*h2);v[3][1]=-inv5/5;
        v[3][2]=(z3/3-z5/5)/(h2*h2);v[3][3]=-inv3/3+h2*inv5/5;
        v[3][4]=z5/(5*h2);v[3][5]=-inv+2*h2*inv3/3-h2*h2*inv5/5;
        v[3][6]=A-z-z3/3-z5/5;
        for(int n=0;n<4;++n)for(int k=0;k<7;++k)output[n][k]+=endpoint?v[n][k]:-v[n][k];
    }
}
inline dd_real LogRatio(const dd_real&a,const dd_real&b) {
    const dd_real r=(a-b)/b;
    if(abs(r)>=.25)return log(a/b);
    const dd_real t=r/(2+r),t2=t*t;dd_real sum=dd_real(1)/41;
    for(int k=19;k>=0;--k)sum=dd_real(1)/(2*k+1)+t2*sum;
    return 2*t*sum;
}
inline dd_real Expm1(const dd_real&x) {
    if(abs(x)>=.001)return exp(x)-1;
    dd_real sum=1,term=1;
    for(int k=2;k<=14;++k){term*=x/k;sum+=term;}
    return x*sum;
}
inline dd_real StablePowerIntegral(int alpha,const dd_real&a,const dd_real&b) {
    const dd_real logarithm=LogRatio(b,a);
    if(alpha==-1)return logarithm;
    return pow(a,alpha+1)*Expm1((alpha+1)*logarithm)/(alpha+1);
}
inline void BaseMomentDiffTable(const dd_real&a,const dd_real&b,const dd_real&h,int n,int maxK,dd_real*output) {
    if(a==b){std::fill(output,output+maxK+1,dd_real(0));return;}
    if(a*b>0) {
        const dd_real low=std::min(abs(a),abs(b)),high=std::max(abs(a),abs(b)),ratio=h/low;
        if(ratio<.5) {
            const dd_real logarithm=LogRatio(high,low);
            for(int k=0;k<=maxK;++k) {
                dd_real coefficient=1,sum=0;
                for(int j=0;j<80;++j) {
                    const int beta=k-n-2*j+1;
                    const dd_real term=coefficient*(beta?Expm1(beta*logarithm)/beta:logarithm);sum+=term;
                    if(j>2&&abs(term)<dd_real("1e-31")*abs(sum))break;
                    coefficient*=-(dd_real(n)/2+j)/(j+1)*ratio*ratio;
                }
                output[k]=(b>a?1:-1)*(k%2&&a<0?-1:1)*pow(low,k-n+1)*sum;
            }
            return;
        }
    }
    struct Cache {bool valid=false;dd_real a,b,h,values[4][7]{};};
    static thread_local Cache cache;
    if(!cache.valid||cache.a!=a||cache.b!=b||cache.h!=h) {
        cache=Cache{};cache.valid=true;cache.a=a;cache.b=b;cache.h=h;
        ExtendedMomentTable(a,b,h,cache.values);
    }
    std::copy_n(cache.values[(n-1)/2],maxK+1,output);
}

inline void BaseMomentDiffTable(const double u1, const double u2, const double bIn, const int n, const int maxK,
                                double* output) {
    if (u1 == u2) {
        std::fill(output, output + maxK + 1, 0.0);
        return;
    }

    double a = u1;
    double bnd = u2;
    double orderSign = 1.0;
    if (bnd < a) {
        std::swap(a, bnd);
        orderSign = -1.0;
    }

    double b = std::abs(bIn);
    if (b == 0.0) {
        b = std::numeric_limits<double>::min();
    }

    const bool sameSide = (a * bnd > 0.0);
    if (sameSide) {
        const double qmin = std::min(std::abs(a), std::abs(bnd));
        const double eta = b / std::max(qmin, std::numeric_limits<double>::min());
        if (eta < 0.5) {
            for (int k = 0; k <= maxK; ++k) {
                output[k] = orderSign * BaseMomentSmallB(a, bnd, b, n, k);
            }
            return;
        }
    }

    bool reliable = true;
    StableBaseMomentDiffTable(a, bnd, b, n, maxK, output, reliable);
    if (reliable) {
        for (int k = 0; k <= maxK; ++k) {
            output[k] *= orderSign;
        }
        return;
    }

    dd_real extended[7]{};
    BaseMomentDiffTable(dd_real(a),dd_real(bnd),dd_real(b),n,maxK,extended);
    for(int k=0;k<=maxK;++k)output[k]=orderSign*::to_double(extended[k]);
}

}}
#include <array>
#include <cstdint>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace TSP_MMSI {
constexpr double PI = 3.141592653589793238462643383279502884;
using Vec = std::array<double, 3>;
using Gravity = std::array<double, 20>;
using Magnetic = std::array<double, 10>;
namespace detail {
constexpr int Axes[20][3] = {
    {0,0,0},{1,0,0},{0,1,0},{0,0,1},{2,0,0},{1,1,0},{1,0,1},{0,2,0},{0,1,1},{0,0,2},
    {3,0,0},{2,1,0},{2,0,1},{1,2,0},{1,1,1},{1,0,2},{0,3,0},{0,2,1},{0,1,2},{0,0,3}};
constexpr int GravityOrder[20] = {0,1,2,3,4,5,7,6,8,9,10,11,12,14,13,16,17,15,18,19};
inline int Components(int order){return order==3?20:order==2?10:order==1?4:1;}
inline int Degree(int k) { return Axes[k][0]+Axes[k][1]+Axes[k][2]; }
inline int Component(int x,int y,int z) {
    static constexpr signed char index[4][4][4]={
        {{0,3,9,19},{2,8,18,-1},{7,17,-1,-1},{16,-1,-1,-1}},
        {{1,6,15,-1},{5,14,-1,-1},{13,-1,-1,-1},{-1,-1,-1,-1}},
        {{4,12,-1,-1},{11,-1,-1,-1},{-1,-1,-1,-1},{-1,-1,-1,-1}},
        {{10,-1,-1,-1},{-1,-1,-1,-1},{-1,-1,-1,-1},{-1,-1,-1,-1}}};
    if(unsigned(x)>3||unsigned(y)>3||unsigned(z)>3||index[x][y][z]<0)
        throw std::logic_error("invalid tensor component");
    return index[x][y][z];
}
template<class T> inline T Dot(const std::array<T,3>&a,const std::array<T,3>&b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
template<class T> inline std::array<T,3> Cross(const std::array<T,3>&a,const std::array<T,3>&b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
inline Vec Add(Vec a,const Vec&b) { for(int i=0;i<3;++i)a[i]+=b[i];return a; }
inline Vec Subtract(Vec a,const Vec&b) { for(int i=0;i<3;++i)a[i]-=b[i];return a; }
inline Vec Scale(Vec a,double s) { for(auto&v:a)v*=s;return a; }
inline double Norm(const Vec&a) { const double scale=std::max({std::abs(a[0]),std::abs(a[1]),std::abs(a[2])});
    if(scale==0)return 0;
    const double x=a[0]/scale,y=a[1]/scale,z=a[2]/scale;
    return scale*std::sqrt(x*x+y*y+z*z); }
inline Vec Unit(const Vec&a) {
    const double r=Norm(a);if(!(r>0)||!std::isfinite(r))throw std::invalid_argument("invalid direction");return Scale(a,1/r);
}
inline Vec Direction(double lat,double lon) {
    if(!std::isfinite(lat)||!std::isfinite(lon)||std::abs(lat)>90)throw std::invalid_argument("invalid coordinates");
    const double p=lat*PI/180,l=lon*PI/180;
    return {std::cos(p)*std::cos(l),std::cos(p)*std::sin(l),std::sin(p)};
}
inline std::array<Vec,3> LocalAxes(double lat,double lon) {
    const double p=lat*PI/180,l=lon*PI/180;
    return {{{-std::sin(p)*std::cos(l),-std::sin(p)*std::sin(l),std::cos(p)},
             {-std::sin(l),std::cos(l),0},Direction(lat,lon)}};
}
inline void Accumulate(double value,double&sum,double&correction) {
    const double next=sum+value;
    correction+=std::abs(sum)>=std::abs(value)?(sum-next)+value:(value-next)+sum;sum=next;
}
inline double Area(const std::array<Vec,3>&v) {
    return 2*std::atan2(std::abs(Dot(v[0],Cross(v[1],v[2]))),
                       1+Dot(v[0],v[1])+Dot(v[1],v[2])+Dot(v[2],v[0]));
}
template<class T=double> struct Rule {
    std::vector<T> x,w;
    explicit Rule(int n):x(n),w(n) {
        using std::abs;
        for(int i=0;i<(n+1)/2;++i) {
            T z=std::cos(PI*(i+.75)/(n+.5)),dp=0;
            for(int j=0;j<12;++j) {
                T p0=1,p1=z;
                for(int k=2;k<=n;++k){const T next=((2*k-1)*z*p1-(k-1)*p0)/k;p0=p1;p1=next;}
                dp=n*(z*p1-p0)/(z*z-1);const T dz=p1/dp;z-=dz;
                if constexpr(std::is_same<T,double>::value){if(abs(dz)<3e-16)break;}
                else if(abs(dz)<T("1e-31"))break;
            }
            x[i]=(1-z)/2;x[n-1-i]=(1+z)/2;
            w[i]=w[n-1-i]=1/((1-z*z)*dp*dp);
        }
    }
};
template<class T> inline std::array<T,20> Rotate(const std::array<T,20>&a,const std::array<std::array<T,3>,3>&rotation,int components=20) {
    std::array<T,20>out{};out[0]=a[0];
    for(int k=1;k<components;++k) {
        int target[3],degree=0;
        for(int i=0;i<3;++i)for(int j=0;j<Axes[k][i];++j)target[degree++]=i;
        for(int i=0;i<3;++i)for(int j=0;j<(degree>1?3:1);++j)for(int h=0;h<(degree>2?3:1);++h) {
            int ex[3]={0,0,0};++ex[i];T weight=rotation[target[0]][i];
            if(degree>1){++ex[j];weight*=rotation[target[1]][j];}
            if(degree>2){++ex[h];weight*=rotation[target[2]][h];}
            out[k]+=weight*a[Component(ex[0],ex[1],ex[2])];
        }
    }
    return out;
}
inline Magnetic Rotate(const Magnetic&a,const std::array<Vec,3>&r,int components=10) {
    Magnetic out{};out[0]=a[0];
    if(components>1)for(int i=0;i<3;++i)out[i+1]=Dot(r[i],{a[1],a[2],a[3]});
    constexpr int ij[6][2]={{0,0},{0,1},{1,1},{2,0},{2,1},{2,2}};
    const double h[3][3]={{a[4],a[5],a[7]},{a[5],a[6],a[8]},{a[7],a[8],a[9]}};
    for(int k=0;k<components-4;++k)for(int i=0;i<3;++i)for(int j=0;j<3;++j)out[k+4]+=r[ij[k][0]][i]*r[ij[k][1]][j]*h[i][j];
    return out;
}

template<class T> inline std::array<T,20> RadialValues(T a,T b,const std::array<T,3>&u,const T&r,int power,int degree) {
    using std::pow;
    std::array<T,20> out{};if(a==b)return out;
    using std::sqrt;
    if(r==0) {
        if(a==0)throw std::domain_error("observer is inside the source");
        for(int k=0;k<20;++k) {
            const int d=Degree(k);if(d>degree)continue;
            int ax[3],at=0;for(int i=0;i<3;++i)for(int j=0;j<Axes[k][i];++j)ax[at++]=i;
            const T radial=radial::StablePowerIntegral(1+power-d,a,b);
            if(d==0)out[k]=radial;
            if(d==1)out[k]=u[ax[0]]*radial;
            if(d==2)out[k]=(3*u[ax[0]]*u[ax[1]]-(ax[0]==ax[1]))*radial;
            if(d==3){const int i=ax[0],j=ax[1],h=ax[2];out[k]=(15*u[i]*u[j]*u[h]
                -3*((i==j)*u[h]+(i==h)*u[j]+(j==h)*u[i]))*radial;}
        }
        return out;
    }
    const T c=std::min(std::max(u[2],T(-1)),T(1)),sine=sqrt(u[0]*u[0]+u[1]*u[1]);
    if(power==0||power==-3) {
        T base[4][7]{};constexpr int dn[4]={1,3,5,7};
        const T omc=c>=0?sine*sine/(1+c):1-c;
        const T zlo=power==0?(a-r)/r+omc:(r-b)/b+omc;
        const T zhi=zlo+(power==0?(b-a)/r:r*(b-a)/(a*b));
        for(int h=0;h<=degree;++h)radial::BaseMomentDiffTable(zlo,zhi,sine,dn[h],power==0?h+2:2*h,base[h]);
        constexpr double choose[6][6]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1},{1,5,10,10,5,1}};
        T cp[7]={1},sp[4]={1};for(int i=1;i<7;++i)cp[i]=cp[i-1]*c;
        for(int i=1;i<4;++i)sp[i]=sp[i-1]*(-sine*sine);
        const auto m=[&](int h,int s,int q) {
            T result=0;
            if(power==-3) {
                const int exponent=dn[h]+1-s-q;
                for(int j=0;j<=exponent;++j)result+=choose[exponent][j]*cp[exponent-j]*base[h][j+q];
                return q%2?-result:result;
            }
            for(int j=0;j<=s;++j)for(int k=0;k<=q;++k)
                result+=choose[s][j]*choose[q][k]*cp[s-j+k]*sp[q-k]*base[h][j+k];
            return result;
        };
        out[0]=r*r*m(0,2,0);
        const T i32=degree>=1?m(1,2,0):0,i33=degree>=1?m(1,3,0):0,z321=degree>=1?m(1,2,1):0;
        const T i54=degree>=2?m(2,4,0):0,z531=degree>=2?m(2,3,1):0,z522=degree>=2?m(2,2,2):0;
        const T i53=degree>=3?m(2,3,0):0,z521=degree>=3?m(2,2,1):0;
        const T i75=degree>=3?m(3,5,0):0,z741=degree>=3?m(3,4,1):0;
        const T z732=degree>=3?m(3,3,2):0,z723=degree>=3?m(3,2,3):0;
        const T x=u[0],y=u[1],xx=x*x,xy=x*y,yy=y*y;
        if(degree>=1){out[1]=r*x*i33;out[2]=r*y*i33;out[3]=r*z321;}
        if(degree>=2){out[4]=3*xx*i54-i32;out[5]=3*xy*i54;out[6]=3*x*z531;
            out[7]=3*yy*i54-i32;out[8]=3*y*z531;out[9]=3*z522-i32;}
        if(degree>=3){out[10]=(15*xx*i75-9*i53)*x/r;out[11]=(15*xx*i75-3*i53)*y/r;
            out[12]=(15*xx*z741-3*z521)/r;out[13]=(15*yy*i75-3*i53)*x/r;out[14]=15*xy*z741/r;
            out[15]=(15*z732-3*i53)*x/r;out[16]=(15*yy*i75-9*i53)*y/r;out[17]=(15*yy*z741-3*z521)/r;
            out[18]=(15*z732-3*i53)*y/r;out[19]=(15*z723-9*z521)/r;}
        if(power==-3)for(auto&v:out)v/=r*r*r;
        return out;
    }
    throw std::invalid_argument("unsupported radial profile");
}
}
}
#include <numeric>
#include <queue>
#include <utility>

namespace TSP_MMSI {
struct SourceValue {
    double R1=0,R2=0;
    std::array<double,3> q{};
};
struct Triangle {
    std::array<Vec,3> vertex;
    std::array<SourceValue,3> value;
};
struct Options {
    double AbsoluteTolerance=1e-16,RelativeTolerance=1e-16;
    int LeafFaces=16;
    std::uint64_t MaxNodes=100000000;
    int DerivativeOrder=3;
};
struct Model {
    std::vector<Triangle> triangles;
    std::vector<Vec> vertices;
    std::vector<std::array<int,3>> faces;
    std::vector<double> data;
    int Fields=1;
    bool FullSphere=true;
    double MinimumRadius=0,MaximumRadius=0;
    std::size_t FaceCount()const{return faces.empty()?triangles.size():faces.size();}
    SourceValue State(std::size_t vertex)const {
        const auto at=vertex*(2+Fields);SourceValue value{data[at],data[at+1],{}};
        for(int f=0;f<Fields;++f)value.q[f]=data[at+2+f];return value;
    }
    void SetState(std::size_t vertex,const SourceValue&value) {
        const auto at=vertex*(2+Fields);data[at]=value.R1;data[at+1]=value.R2;
        for(int f=0;f<Fields;++f)data[at+2+f]=value.q[f];
    }
    Triangle GetTriangle(std::size_t face)const {
        if(faces.empty())return triangles[face];Triangle t;
        for(int k=0;k<3;++k){const auto id=faces[face][k];t.vertex[k]=vertices[id];t.value[k]=State(id);}return t;
    }
};
namespace detail {
using Values=std::array<double,60>;

}

class FastShellIntegrator;
}
#include <cstring>
#include <memory>
#include <unordered_map>
#ifdef TSP_MPI
#include <mpi.h>
#endif

namespace TSP_MMSI { namespace detail {
class IndexedSource {
    friend class ::TSP_MMSI::FastShellIntegrator;
    struct Node {Vec axis{};double cosine=-1;int begin=0,end=0,left=-1,right=-1;};
    struct Info {
        Options options;Vec maximum{};
        double length=0,inner=0,outer=0;int fields=1;bool constant=false;
        std::size_t vertices=0,faces=0,nodes=0;
    } info_;
    struct Storage {
        std::vector<Vec>vertices;std::vector<double>data;
        std::vector<std::array<int,3>>faces;std::vector<int>ids;std::vector<Node>nodes;
    };
    std::shared_ptr<Storage>owned_;
    Vec*vertices_=nullptr;double*data_=nullptr;std::array<int,3>*faces_=nullptr;int*ids_=nullptr;Node*nodes_=nullptr;
#ifdef TSP_MPI
    struct Shared {
        MPI_Comm local=MPI_COMM_NULL;MPI_Win window=MPI_WIN_NULL;unsigned char*base=nullptr;int ranks=1;
        Shared(MPI_Comm comm,std::size_t bytes):local(comm) {
            int rank;MPI_Comm_rank(local,&rank);MPI_Comm_size(local,&ranks);void*pointer=nullptr;
            MPI_Win_allocate_shared(rank==0?MPI_Aint(bytes):0,1,MPI_INFO_NULL,local,&pointer,&window);
            MPI_Aint size;int unit;MPI_Win_shared_query(window,0,&size,&unit,&pointer);
            base=static_cast<unsigned char*>(pointer);MPI_Win_lock_all(0,window);
        }
        ~Shared(){MPI_Win_unlock_all(window);MPI_Win_free(&window);MPI_Comm_free(&local);}
    };
    std::shared_ptr<Shared>shared_;
#endif
    struct Hash {
        std::size_t operator()(const std::array<double,8>&v)const {
            std::size_t h=0;for(double x:v)h^=std::hash<double>{}(x)+0x9e3779b9+(h<<6)+(h>>2);return h;
        }
    };
    static void Pack(Model&model) {
        if(model.triangles.empty())return;
        if(!model.faces.empty()||!model.vertices.empty()||!model.data.empty())throw std::invalid_argument("mixed source layouts");
        std::unordered_map<std::array<double,8>,int,Hash>vertices;
        model.faces.reserve(model.triangles.size());
        for(const auto&t:model.triangles){std::array<int,3>face;
            for(int k=0;k<3;++k){const auto&v=t.vertex[k];const auto&s=t.value[k];
                const std::array<double,8>key{v[0],v[1],v[2],s.R1,s.R2,s.q[0],model.Fields==3?s.q[1]:0,model.Fields==3?s.q[2]:0};
                auto found=vertices.find(key);
                if(found==vertices.end()){const int id=int(model.vertices.size());vertices.emplace(key,id);face[k]=id;model.vertices.push_back(v);
                    model.data.push_back(s.R1);model.data.push_back(s.R2);for(int f=0;f<model.Fields;++f)model.data.push_back(s.q[f]);}
                else face[k]=found->second;}
            model.faces.push_back(face);}
        std::vector<Triangle>().swap(model.triangles);
    }
    void BindOwned() {
        vertices_=owned_->vertices.data();data_=owned_->data.data();faces_=owned_->faces.data();ids_=owned_->ids.data();nodes_=owned_->nodes.data();
    }
    Vec Center(int face)const {
        const auto&v=faces_[face];return Scale(Add(Add(vertices_[v[0]],vertices_[v[1]]),vertices_[v[2]]),1.0/3);
    }
    int Build(int begin,int end,const std::vector<Vec>&centers) {
        Node node;node.begin=begin;node.end=end;Vec average{},lo{2,2,2},hi{-2,-2,-2};
        for(int j=begin;j<end;++j){const auto&c=centers[ids_[j]];average=Add(average,c);
            for(int k=0;k<3;++k){lo[k]=std::min(lo[k],c[k]);hi[k]=std::max(hi[k],c[k]);}}
        if(Norm(average)>1e-12){node.axis=Unit(average);node.cosine=1;
            for(int j=begin;j<end;++j)for(const auto&v:Vertices(ids_[j]))node.cosine=std::min(node.cosine,Dot(v,node.axis));
            if(node.cosine<0)node.cosine=-1;}
        const int id=int(owned_->nodes.size());owned_->nodes.push_back(node);
        if(end-begin>info_.options.LeafFaces){int axis=0;for(int k=1;k<3;++k)if(hi[k]-lo[k]>hi[axis]-lo[axis])axis=k;
            const int mid=(begin+end)/2;std::nth_element(ids_+begin,ids_+mid,ids_+end,[&](int a,int b){return centers[a][axis]<centers[b][axis];});
            const int left=Build(begin,mid,centers),right=Build(mid,end,centers);owned_->nodes[id].left=left;owned_->nodes[id].right=right;}
        return id;
    }
    template<class T>static T*Slice(unsigned char*base,std::size_t&offset,std::size_t count) {
        offset=(offset+alignof(T)-1)&~(alignof(T)-1);const auto at=offset;offset+=count*sizeof(T);return base?reinterpret_cast<T*>(base+at):nullptr;
    }
    std::size_t BindShared(unsigned char*base) {
        std::size_t at=0;vertices_=Slice<Vec>(base,at,info_.vertices);data_=Slice<double>(base,at,info_.vertices*(2+info_.fields));
        faces_=Slice<std::array<int,3>>(base,at,info_.faces);ids_=Slice<int>(base,at,info_.faces);nodes_=Slice<Node>(base,at,info_.nodes);return at;
    }
    IndexedSource()=default;
  public:
    explicit IndexedSource(Model model,Options options):owned_(std::make_shared<Storage>()) {
        if(!model.FullSphere)throw std::invalid_argument("fast MMSI requires a full-sphere model");
        if(model.Fields!=1&&model.Fields!=3)throw std::invalid_argument("source fields must be one or three");
        if(!(options.AbsoluteTolerance>0&&options.RelativeTolerance>0)||!std::isfinite(options.AbsoluteTolerance)||!std::isfinite(options.RelativeTolerance)||
           options.MaxNodes<80||options.LeafFaces<1||options.DerivativeOrder<0||options.DerivativeOrder>3)
            throw std::invalid_argument("invalid fast integration options");
        if(!(model.MinimumRadius>=0&&model.MaximumRadius>=0)||!std::isfinite(model.MinimumRadius)||!std::isfinite(model.MaximumRadius))
            throw std::invalid_argument("invalid radial bounds");
        Pack(model);if(model.faces.empty()||model.vertices.empty()||model.data.size()!=model.vertices.size()*(2+model.Fields))throw std::invalid_argument("invalid indexed source");
        info_.options=options;info_.fields=model.Fields;info_.constant=model.FullSphere;info_.inner=std::numeric_limits<double>::infinity();
        info_.vertices=model.vertices.size();info_.faces=model.faces.size();
        owned_->vertices=std::move(model.vertices);owned_->data=std::move(model.data);owned_->faces=std::move(model.faces);
        owned_->ids.resize(info_.faces);std::iota(owned_->ids.begin(),owned_->ids.end(),0);BindOwned();
        for(auto&v:owned_->vertices){const double length=Norm(v);if(!(length>0)||!std::isfinite(length))throw std::invalid_argument("invalid direction");
            if(std::abs(length-1)>8*std::numeric_limits<double>::epsilon())v=Scale(v,1/length);}
        for(const auto&face:owned_->faces)for(int id:face)if(id<0||std::size_t(id)>=info_.vertices)throw std::invalid_argument("triangle index out of range");
        const auto first=State(faces_[0][0]);double area=0;
        for(std::size_t i=0;i<info_.faces;++i){auto v=Vertices(int(i));double det=Dot(v[0],Cross(v[1],v[2]));
            if(det<0){std::swap(faces_[i][1],faces_[i][2]);v=Vertices(int(i));det=-det;}
            if(det<1e-15)throw std::invalid_argument("degenerate source triangle");area+=Area(v);
            for(int id:faces_[i]){const auto s=State(id);if(!(s.R1>=0&&s.R2>s.R1)||!std::isfinite(s.R2))throw std::invalid_argument("invalid source radii");
                info_.inner=std::min(info_.inner,s.R1);info_.length=std::max(info_.length,s.R2);info_.constant=info_.constant&&s.R1==first.R1&&s.R2==first.R2;
                for(int f=0;f<info_.fields;++f){if(!std::isfinite(s.q[f]))throw std::invalid_argument("nonfinite source");
                    info_.maximum[f]=std::max(info_.maximum[f],std::abs(s.q[f]));info_.constant=info_.constant&&s.q[f]==first.q[f];}}}
        if(model.FullSphere&&std::abs(area-4*PI)>1e-8)throw std::invalid_argument("source triangles do not cover the sphere");
        if(model.MinimumRadius>0)info_.inner=std::min(info_.inner,model.MinimumRadius);
        info_.length=std::max(info_.length,model.MaximumRadius);info_.outer=info_.length;
        int exponent;std::frexp(info_.length,&exponent);info_.length=std::ldexp(1.,exponent-1);
        info_.inner/=info_.length;info_.outer/=info_.length;
        if(!(info_.inner>0))throw std::invalid_argument("analytical near TSP requires positive inner radius");
        for(std::size_t i=0;i<info_.vertices;++i){data_[i*(2+info_.fields)]/=info_.length;data_[i*(2+info_.fields)+1]/=info_.length;}
        std::size_t leaves=1;while(info_.faces>std::size_t(options.LeafFaces)*leaves)leaves*=2;
        std::vector<Vec>centers(info_.faces);for(std::size_t i=0;i<info_.faces;++i)centers[i]=Center(int(i));
        owned_->nodes.reserve(2*leaves-1);Build(0,int(info_.faces),centers);info_.nodes=owned_->nodes.size();BindOwned();
    }
    std::array<Vec,3>Vertices(int face)const {const auto&v=faces_[face];return {vertices_[v[0]],vertices_[v[1]],vertices_[v[2]]};}
    SourceValue State(std::size_t id)const {
        const auto at=id*(2+info_.fields);SourceValue s{data_[at],data_[at+1],{}};
        for(int f=0;f<info_.fields;++f)s.q[f]=data_[at+2+f];return s;
    }
    Triangle GetTriangle(int face)const {
        Triangle t;t.vertex=Vertices(face);for(int k=0;k<3;++k)t.value[k]=State(faces_[face][k]);return t;
    }
    struct FaceGeometry {std::array<Vec,3>edge;Vec center,edgeNorm;};
    static FaceGeometry Geometry(const std::array<Vec,3>&v) {
        FaceGeometry g;g.center=Scale(Add(Add(v[0],v[1]),v[2]),1.0/3);
        for(int k=0;k<3;++k){g.edge[k]=Cross(v[(k+1)%3],v[(k+2)%3]);g.edgeNorm[k]=Norm(g.edge[k]);}return g;
    }
    bool Contains(int face,const Vec&u)const {
        const auto v=Vertices(face);for(int k=0;k<3;++k){const auto edge=Cross(v[(k+1)%3],v[(k+2)%3]);
            if(Dot(edge,u)<-32*std::numeric_limits<double>::epsilon()*Norm(edge))return false;}return true;
    }
    int Find(const Vec&u)const {
        int stack[64],size=1;stack[0]=0;
        while(size){const auto&node=nodes_[stack[--size]];
            if(node.cosine>-1&&Dot(node.axis,u)<node.cosine-4e-14)continue;
            if(node.left>=0){stack[size++]=node.left;stack[size++]=node.right;}
            else for(int j=node.begin;j<node.end;++j)if(Contains(ids_[j],u))return ids_[j];}
        // A direction coinciding with a mesh vertex falls through the gap between the incident
        // triangles; take the face that leaves it least outside. Keep failing if it is really outside.
        int best=-1;double bestMargin=-std::numeric_limits<double>::infinity();
        for(int id:Candidates(u,1e-6)) {const auto v=Vertices(id);double margin=std::numeric_limits<double>::infinity();
            for(int k=0;k<3;++k) {const auto edge=Cross(v[(k+1)%3],v[(k+2)%3]);margin=std::min(margin,Dot(edge,u)/Norm(edge));}
            if(margin>bestMargin){bestMargin=margin;best=id;}}
        return bestMargin<-1e-9?-1:best;
    }
    std::vector<int>Candidates(const Vec&u,double angle)const {
        std::vector<int>faces;int stack[64],size=1;stack[0]=0;
        while(size){const auto&node=nodes_[stack[--size]];
            if(node.cosine>-1&&Dot(node.axis,u)<std::cos(std::min(PI,angle+std::acos(std::min(std::max(node.cosine,-1.),1.))))-4e-14)continue;
            if(node.left>=0){stack[size++]=node.left;stack[size++]=node.right;}
            else for(int j=node.begin;j<node.end;++j)faces.push_back(ids_[j]);}
        std::sort(faces.begin(),faces.end());return faces;
    }
    Values Target(const Vec&point)const {
        const auto&o=info_.options;Values target{};const double r=Norm(point),mass=4*PI*((info_.outer-info_.inner)*
            (info_.outer*info_.outer+info_.outer*info_.inner+info_.inner*info_.inner)/3);
        for(int f=0;f<info_.fields;++f)for(int k=0;k<20;++k)if(Degree(k)<=o.DerivativeOrder)
            target[f*20+k]=o.AbsoluteTolerance*std::pow(info_.length,Degree(k)-2)/info_.fields+
                o.RelativeTolerance*mass*info_.maximum[f]/std::pow(std::max(r,info_.outer/2),Degree(k)+1);
        return target;
    }
    std::size_t Bytes()const {
        std::size_t at=0;Slice<Vec>(nullptr,at,info_.vertices);Slice<double>(nullptr,at,info_.vertices*(2+info_.fields));
        Slice<std::array<int,3>>(nullptr,at,info_.faces);Slice<int>(nullptr,at,info_.faces);Slice<Node>(nullptr,at,info_.nodes);return at;
    }
    int SharedRanks()const {
#ifdef TSP_MPI
        if(shared_)return shared_->ranks;
#endif
        return 1;
    }
#ifdef TSP_MPI
    static std::shared_ptr<const IndexedSource>PrepareMPI(Model model,Options options,MPI_Comm world) {
        int rank;MPI_Comm_rank(world,&rank);std::shared_ptr<IndexedSource>source;std::string error;
        if(rank==0)try{source=std::make_shared<IndexedSource>(std::move(model),options);}catch(const std::exception&e){error=e.what();}
        int length=int(error.size());MPI_Bcast(&length,1,MPI_INT,0,world);
        if(length){error.resize(length);MPI_Bcast(&error[0],length,MPI_CHAR,0,world);throw std::runtime_error(error);}
        Info info{};if(rank==0)info=source->info_;MPI_Bcast(&info,sizeof(info),MPI_BYTE,0,world);
        MPI_Comm local;MPI_Comm_split_type(world,MPI_COMM_TYPE_SHARED,rank,MPI_INFO_NULL,&local);int localRank;MPI_Comm_rank(local,&localRank);
        auto result=std::shared_ptr<IndexedSource>(new IndexedSource);result->info_=info;
        result->shared_=std::make_shared<Shared>(local,result->Bytes());result->BindShared(result->shared_->base);
        if(rank==0){const auto&s=*source->owned_;
            std::memcpy(result->vertices_,s.vertices.data(),s.vertices.size()*sizeof(Vec));
            std::memcpy(result->data_,s.data.data(),s.data.size()*sizeof(double));
            std::memcpy(result->faces_,s.faces.data(),s.faces.size()*sizeof(std::array<int,3>));
            std::memcpy(result->ids_,s.ids.data(),s.ids.size()*sizeof(int));std::memcpy(result->nodes_,s.nodes.data(),s.nodes.size()*sizeof(Node));source.reset();}
        MPI_Comm leaders;MPI_Comm_split(world,localRank==0?0:MPI_UNDEFINED,rank,&leaders);
        if(localRank==0){std::size_t remaining=result->Bytes();auto*data=result->shared_->base;
            while(remaining){const int count=int(std::min<std::size_t>(remaining,1u<<28));MPI_Bcast(data,count,MPI_BYTE,0,leaders);data+=count;remaining-=count;}}
        MPI_Win_sync(result->shared_->window);MPI_Barrier(local);MPI_Win_sync(result->shared_->window);
        if(leaders!=MPI_COMM_NULL)MPI_Comm_free(&leaders);return result;
    }
#endif
};
}}
#include <map>

namespace TSP_MMSI { namespace detail {
class NearBoundary {
    using WideVec=std::array<dd_real,3>;
    template<class R>using Frame=std::array<std::array<R,3>,3>;
    struct Arc {std::array<Vec,2>vertex;Vec normal;WideVec wideNormal;double c;dd_real wideC;};
    struct Sector {std::vector<int>ordinary,wide;};
    std::vector<Arc>arcs_;
    std::vector<Sector>sectors_;
    Frame<double>axes_;Frame<dd_real>wideAxes_;
    const dd_real pi_{"3.1415926535897932384626433832795028841971693993751"};
    template<class R>static std::array<R,3>Column(const Frame<R>&a,int k){return {a[0][k],a[1][k],a[2][k]};}
    template<class R>static std::array<R,3>Convert(const Vec&v){return {R(v[0]),R(v[1]),R(v[2])};}
    template<class R>const Frame<R>&Axes()const {if constexpr(std::is_same<R,double>::value)return axes_;else return wideAxes_;}
    template<class R>const std::array<R,3>&Normal(const Arc&a)const {if constexpr(std::is_same<R,double>::value)return a.normal;else return a.wideNormal;}
    template<class R>R C(const Arc&a)const {if constexpr(std::is_same<R,double>::value)return a.c;else return a.wideC;}
    template<class R>std::array<R,3>Direction(R cp,R sp)const {
        const auto&a=Axes<R>();std::array<R,3>d;for(int k=0;k<3;++k)d[k]=a[k][0]*cp+a[k][1]*sp;return d;
    }
    template<class R>std::vector<int>Active(R phi)const {
        using std::cos;using std::sin;const auto d=Direction<R>(cos(phi),sin(phi)),n=Column(Axes<R>(),2);std::vector<int>out;
        for(std::size_t i=0;i<arcs_.size();++i){const auto&a=arcs_[i];const R c=C<R>(a);if(c==0)continue;
            const R s=Dot(Normal<R>(a),d);std::array<R,3>u;
            for(int k=0;k<3;++k)u[k]=(c>0?-s:s)*n[k]+(c>0?c:-c)*d[k];
            if(Dot(Cross(Convert<R>(a.vertex[0]),u),Normal<R>(a))>=0&&
               Dot(Cross(u,Convert<R>(a.vertex[1])),Normal<R>(a))>=0)out.push_back(int(i));}
        return out;
    }
  public:
    std::vector<dd_real>breaks;
    NearBoundary(const std::map<std::array<Vec,2>,int>&edges,const Frame<double>&axes,const Frame<dd_real>&wideAxes):axes_(axes),wideAxes_(wideAxes) {
        breaks={dd_real(0),2*pi_};
        for(const auto&edge:edges)if(edge.second){
            if(std::abs(edge.second)!=1)throw std::runtime_error("nonmanifold near boundary");
            Arc a;a.vertex=edge.first;if(edge.second<0)std::swap_ranges(a.vertex[0].begin(),a.vertex[0].end(),a.vertex[1].begin());
            a.normal=Cross(a.vertex[0],a.vertex[1]);a.wideNormal=Cross(Convert<dd_real>(a.vertex[0]),Convert<dd_real>(a.vertex[1]));
            a.c=Dot(a.normal,Column(axes_,2));a.wideC=Dot(a.wideNormal,Column(wideAxes_,2));arcs_.push_back(a);
            for(const auto&v:edge.first){const auto w=Convert<dd_real>(v);dd_real p=atan2(Dot(w,Column(wideAxes_,1)),Dot(w,Column(wideAxes_,0)));
                if(p<0)p+=2*pi_;breaks.push_back(p);}}
        std::sort(breaks.begin(),breaks.end());breaks.erase(std::unique(breaks.begin(),breaks.end()),breaks.end());
        for(std::size_t i=1;i<breaks.size();++i){const dd_real mid=(breaks[i-1]+breaks[i])/2;
            sectors_.push_back({Active(::to_double(mid)),Active(mid)});}
    }
    template<class R>std::vector<std::pair<R,R>>Intervals(int sector,R cp,R sp)const {
        using std::atan2;const auto direction=Direction<R>(cp,sp);const auto&list=[&]()->const std::vector<int>&{
            if constexpr(std::is_same<R,double>::value)return sectors_[sector].ordinary;else return sectors_[sector].wide;}();
        struct Crossing{R first;int second;};std::vector<Crossing>crossings;crossings.reserve(list.size());
        for(int id:list){const auto&a=arcs_[id];const R c=C<R>(a),s=Dot(Normal<R>(a),direction);
            crossings.push_back({c>0?atan2(c,-s):atan2(-c,s),c>0?-1:1});}
        std::sort(crossings.begin(),crossings.end(),[](const Crossing&a,const Crossing&b){
            return a.first<b.first||(!(b.first<a.first)&&a.second<b.second);});
        std::vector<std::pair<R,R>>out;int inside=1;R begin=0;
        for(std::size_t i=0;i<crossings.size();){const R theta=crossings[i].first;int change=0;
            do{change+=crossings[i++].second;}while(i<crossings.size()&&crossings[i].first==theta);
            const int next=inside+change;if(inside>0&&next<=0)begin=theta;
            if(inside<=0&&next>0&&theta>begin)out.push_back({begin,theta});inside=next;}
        if(inside<=0){R pi;if constexpr(std::is_same<R,double>::value)pi=PI;else pi=pi_;out.push_back({begin,pi});}return out;
    }
};
}}
#include <map>

namespace TSP_MMSI { namespace detail {
class AnalyticalNear {
    using WideValues=std::array<dd_real,60>;
    using Weight=std::array<dd_real,3>;
    struct Group {Weight area{},density{};std::map<std::array<Vec,2>,Weight>edges;};
    std::map<std::array<double,2>,Group>groups_;
    TSP::detail::RV point_;TSP::Options options_;int fields_,components_;WideValues value_{};
  public:
    AnalyticalNear(const TSP::detail::RV&point,const Options&options,int fields,int components):point_(point),fields_(fields),components_(components) {
        options_.absolute_tolerance=options.AbsoluteTolerance;options_.relative_tolerance=options.RelativeTolerance;
    }
    bool Add(const std::array<Vec,3>&vertices,const SourceValue&state) {
        if(state.q==Vec{})return false;
        using namespace TSP::detail;
        const auto radius=Real(state.R2),inner=Real(state.R1)/radius;
        const auto p=rscale(point_,1/radius);const Real R=rnorm(p);const double r=static_cast<double>(R);
        const Geometry geometry(TSP::Prism{vertices,state.R1,state.R2,1});
        if(r<.03*static_cast<double>(inner)||r>20){
            const auto field=elliptic_tensor(geometry,inner,p);
            if(!harmonic_check(field,false,options_))throw std::runtime_error("elliptic harmonic residual failed");
            for(int k=0;k<components_;++k){
                const auto term=(field[k]*tsp_native_math::pow(radius,2-Degree(k))).value;
                for(int f=0;f<fields_;++f)value_[f*20+k]+=state.q[f]*term;
            }
            return true;
        }
        Real fraction=0;const Real eps("2e-14");
        if(R>=inner-eps&&R<=1+eps){
            const RV n=rscale(p,1/R);int sides[3],count=0;fraction=1;
            for(int k=0;k<3;++k){const Real d=rdot(geometry.edges[k].N,n);
                if(d<-eps){fraction=0;break;}if(tsp_native_math::abs(d)<=eps)sides[count++]=k;}
            if(fraction!=0){
                if(tsp_native_math::abs(R-inner)<=eps||tsp_native_math::abs(R-1)<=eps)
                    throw std::domain_error("full third-order tensors are undefined on a source interface (2e-14 relative guard)");
                if(count==1)fraction=Real(.5);
                else if(count==2){const auto&a=geometry.edges[sides[0]].N;const auto&b=geometry.edges[sides[1]].N;
                    fraction=tsp_native_math::atan2(rnorm(rcross(a,b)),-rdot(a,b))/(2*tsp_math::PI);}
                else if(count>2)throw std::domain_error("unresolved source vertex");
            }
        }
        auto&group=groups_[{state.R1,state.R2}];const auto area=solid_angle(geometry);
        for(int f=0;f<fields_;++f){group.area[f]+=state.q[f]*area.value;group.density[f]+=state.q[f]*fraction.value;}
        for(int k=0;k<3;++k){auto a=vertices[k],b=vertices[(k+1)%3];const bool forward=a<b;if(!forward)std::swap_ranges(a.begin(),a.end(),b.begin());
            auto&weight=group.edges[{a,b}];for(int f=0;f<fields_;++f)weight[f]+=(forward?1:-1)*state.q[f];}
        return true;
    }
    WideValues Evaluate(std::size_t&edgeEvaluations) {
        using namespace TSP::detail;
        for(const auto&entry:groups_){const Real radius(entry.first[1]);
            const EllipticKernel kernel(Real(entry.first[0])/radius,rscale(point_,1/radius));std::array<tsp_math::J,3>total;
            std::array<Real,4>scale;
            const int degree=components_==20?3:components_==10?2:components_==4?1:0;
            for(int d=0;d<=degree;++d)scale[d]=tsp_native_math::pow(radius,2-d);
            for(int f=0;f<fields_;++f)total[f]=Real(entry.second.area[f])*kernel.poleHalfDiff;
            const RV n{kernel.n[0].a[0],kernel.n[1].a[0],kernel.n[2].a[0]};
            for(const auto&arc:entry.second.edges){if(arc.second==Weight{})continue;
                const Edge edge(runit(convert(arc.first[0])),runit(convert(arc.first[1])));
                if(kernel.crosses&&tsp_native_math::abs(rdot(edge.N,n))<Real("2e-14")){
                    const Real t=tsp_native_math::atan2(rdot(n,edge.b),rdot(n,edge.a));
                    if(t>=Real("-2e-14")&&t<=edge.gamma+Real("2e-14"))
                        throw std::domain_error("full third-order tensors are undefined on a noncancelled near-source boundary");}
                tsp_math::J field;kernel.AddEdge(field,edge);++edgeEvaluations;
                for(int f=0;f<fields_;++f)if(arc.second[f]!=0)total[f]+=Real(arc.second[f])*field;}
            for(int f=0;f<fields_;++f){const auto tensor=tensor_derivatives(total[f]*kernel.inverseR);
                auto check=[&](int i,int j,int k,const Real&target){
                    const Real budget=3*Real(options_.absolute_tolerance)+Real(options_.relative_tolerance)*
                        (tsp_native_math::abs(tensor[i])+tsp_native_math::abs(tensor[j])+tsp_native_math::abs(tensor[k]));
                    return tsp_native_math::abs(tensor[i]+tensor[j]+tensor[k]-target)<=budget;};
                if(((tsp_math::active_jet_mask&1023)==1023&&!check(4,7,9,-4*tsp_math::PI*Real(entry.second.density[f])))||
                   (tsp_math::active_jet_mask==tsp_math::JET_FULL_MASK&&(!check(10,13,15,Real(0))||!check(11,16,18,Real(0))||!check(12,17,19,Real(0)))))
                    throw std::runtime_error("near-source Poisson residual failed");
                for(int k=0;k<components_;++k)value_[f*20+k]+=(tensor[k]*scale[Degree(k)]).value;}}
        return value_;
    }
};
}}
#include <cstdlib>
#include <map>
#include <memory>
#include <string>

namespace TSP_MMSI {
struct FastDiagnostics {
    std::size_t AnalyticalTriangles=0,AnalyticalEvaluations=0,AnalyticalEdges=0,InitialPanels=0,Refinements=0;
    std::uint64_t KernelNodes=0;
    double ErrorRatio=0;
    bool QuadratureConverged=false,LimitReached=false,NearApproximation=false;
    std::size_t SelectedTriangles=0;
    std::uint64_t NearNodes=0;
};
namespace detail {
using FrozenFaces=std::vector<std::pair<int,SourceValue>>;
struct Selection {
    FrozenFaces faces;
    int containing;
    bool exterior,varying=false;
};
}
enum class Method { Classic, Shared, P1 };
inline Method RequestedMethod(bool distributed=false){
    const char* text=std::getenv("TSP_MMSI_METHOD");
    int id=!text||!std::strcmp(text,"classic")?0:!std::strcmp(text,"shared")?1:!std::strcmp(text,"p1")?2:-1;
#ifdef TSP_MPI
    if(distributed)tsp_detail::MPICheck(MPI_Bcast(&id,1,MPI_INT,0,MPI_COMM_WORLD),"MMSI method broadcast");
#else
    (void)distributed;
#endif
    if(id<0)throw std::invalid_argument("TSP_MMSI_METHOD must be classic, shared or p1");
    return static_cast<Method>(id);
}
inline const char* MethodName(Method method){
    return method==Method::P1?"p1":method==Method::Shared?"shared":"classic";
}
inline const char* QuadratureStatus(Method method,std::uint64_t unresolved){
    if(method!=Method::Classic)return "QUAD_UNCERTIFIED";
    return unresolved?"QUAD_LIMIT_REACHED":"QUAD_CONVERGED";
}
struct Observation {double latitude,longitude,radius;};
struct LocalField {Gravity values{};FastDiagnostics diagnostic;};

class FastShellIntegrator {
    std::shared_ptr<const detail::IndexedSource>source_;
    double angle_;
    using Values=detail::Values;
    using WideValues=std::array<dd_real,60>;
    struct Panel {
        double x0=0,x1=1,priority=0;int sector=0;
        dd_real p0=0,p1=0;
        WideValues value{};Values error{};
        bool operator<(const Panel&b)const{return priority<b.priority;}
    };
  public:
    using Settings=Options;
    using Diagnostic=FastDiagnostics;
    static constexpr std::size_t MaxRefinements=1000;
    explicit FastShellIntegrator(Model model,Options options={}):FastShellIntegrator(std::move(model),options,
        std::getenv("TSP_MMSI_NEAR_DEGREES")?std::stod(std::getenv("TSP_MMSI_NEAR_DEGREES")):1){}
    FastShellIntegrator(Model model,Options options,double nearDegrees):angle_(nearDegrees*PI/180) {
        if(!(nearDegrees>0&&nearDegrees<90))throw std::invalid_argument("fast MMSI requires 0 < near angle < 90");
        source_=std::make_shared<detail::IndexedSource>(std::move(model),options);
    }
    Method EffectiveMethod(Method method)const{return source_->info_.constant?Method::Classic:method;}
    std::vector<LocalField> LocalBlock(const std::vector<Observation>&points,int height,Method method,int group=-1)const;
    std::size_t FaceCount()const{return source_->info_.faces;}
    std::size_t SourceBytes()const{return source_->Bytes();}
    int SharedRanks()const{return source_->SharedRanks();}
#ifdef TSP_MPI
    static std::unique_ptr<FastShellIntegrator>PrepareMPI(Model model,Options options,MPI_Comm world) {
        int rank;MPI_Comm_rank(world,&rank);double angle=1;std::string error;
        if(rank==0)try {if(const char*p=std::getenv("TSP_MMSI_NEAR_DEGREES"))angle=std::stod(p);
            if(!(angle>0&&angle<90))throw std::invalid_argument("invalid near angle");
        }catch(const std::exception&e){error=e.what();}
        int length=int(error.size());MPI_Bcast(&length,1,MPI_INT,0,world);
        if(length){error.resize(length);MPI_Bcast(&error[0],length,MPI_CHAR,0,world);throw std::runtime_error(error);}
        MPI_Bcast(&angle,1,MPI_DOUBLE,0,world);
        auto source=detail::IndexedSource::PrepareMPI(std::move(model),options,world);
        return std::unique_ptr<FastShellIntegrator>(new FastShellIntegrator(std::move(source),angle));
    }
#endif
    Values Fields(const Vec&physicalPoint,FastDiagnostics*diagnostics=nullptr)const {
        for(double v:physicalPoint)if(!std::isfinite(v))throw std::invalid_argument("nonfinite observation");
        const auto&info=source_->info_;
        const auto wp=TSP::detail::convert(detail::Scale(physicalPoint,1/info.length));
        FastDiagnostics diag;
        const auto field=Integrate(wp,TSP::detail::rnorm(wp),diag);
        Values value{};
        for(int f=0;f<info.fields;++f)for(int k=0;k<detail::Components(info.options.DerivativeOrder);++k)
            value[20*f+k]=::to_double(field[20*f+k]*std::pow(info.length,2-detail::Degree(k)));
        for(double v:value)if(!std::isfinite(v))throw std::runtime_error("nonfinite MMSI result");
        if(diagnostics)*diagnostics=diag;
        return value;
    }
  private:
    WideValues Integrate(const TSP::detail::RV&wp,const tsp_math::Real&wr,FastDiagnostics&diag)const {
        using namespace detail;
        const auto&source=*source_;const auto&options=source.info_.options;
        if(!(wr.value>0))throw std::invalid_argument("fast MMSI requires a noncentral observation");
        const auto wn=TSP::detail::runit(wp);
        const auto we1=TSP::detail::runit(TSP::detail::rcross(wn,TSP::detail::convert(std::abs(static_cast<double>(wn[2]))<.9?Vec{0,0,1}:Vec{0,1,0})));
        const auto we2=TSP::detail::rcross(wn,we1);Vec n;
        for(int k=0;k<3;++k)n[k]=static_cast<double>(wn[k]);
        auto axes=[&](auto tag){using R=decltype(tag);std::array<std::array<R,3>,3>a;
            for(int k=0;k<3;++k){if constexpr(std::is_same<R,double>::value)a[k]={static_cast<double>(we1[k]),static_cast<double>(we2[k]),n[k]};
                else a[k]={we1[k].value,we2[k].value,wn[k].value};}return a;};
        auto convert=[](const Vec&v,auto tag){using R=decltype(tag);return std::array<R,3>{R(v[0]),R(v[1]),R(v[2])};};
        auto scalar=[](const auto&v){if constexpr(std::is_same<typename std::decay<decltype(v)>::type,double>::value)return v;else return ::to_double(v);};
        const dd_real pi("3.1415926535897932384626433832795028841971693993751");
        const int components=Components(options.DerivativeOrder);
        const tsp_math::JetScope scope((std::uint32_t(1)<<components)-1);
        const auto selection=Select(n,wr.value);
        const auto containingTriangle=source.GetTriangle(selection.containing);
        diag.SelectedTriangles=diag.AnalyticalTriangles=selection.faces.size();
        diag.NearApproximation=selection.varying;
        const auto target=source.Target(TSP::detail::rounded(wp));
        std::map<std::array<Vec,2>,int>edges;
        AnalyticalNear analyticalNear(wp,options,source.info_.fields,components);
        for(const auto& entry:selection.faces){
            const auto v=source.Vertices(entry.first);
            diag.AnalyticalEvaluations+=analyticalNear.Add(v,entry.second);
            for(int k=0;k<3;++k){
                auto a=v[k],b=v[(k+1)%3];const bool forward=a<b;
                if(!forward)std::swap(a,b);
                edges[{a,b}]+=forward?1:-1;
            }
        }
        auto value=analyticalNear.Evaluate(diag.AnalyticalEdges);
        auto farTarget=target;for(auto&x:farTarget)x*=.25;
        const auto wideAxes=axes(dd_real(0));
        const NearBoundary boundary(edges,axes(0.),wideAxes);const auto&breaks=boundary.breaks;
        auto quadTyped=[&](const Panel&panel,int nx,int ny,auto tag){using R=decltype(tag);using std::sin;using std::cos;using std::sqrt;using std::log;using std::exp;
            static const Rule<R>r8(8),r12(12);const auto&rx=nx==8?r8:r12;const auto&ry=ny==8?r8:r12;
            std::array<R,60>value{},correction{};const auto a=axes(R(0));R p0,dp,radius,p;
            if constexpr(std::is_same<R,double>::value){p0=scalar(panel.p0);dp=scalar(panel.p1-panel.p0);radius=scalar(wr.value);p=PI;}
            else {p0=panel.p0;dp=panel.p1-panel.p0;radius=wr.value;p=pi;}
            for(int j=0;j<ny;++j){const R phi=p0+dp*ry.x[j],cp=cos(phi),sp=sin(phi);
                for(auto range:boundary.Intervals(panel.sector,cp,sp)){const R sl=sin(range.first/2),su=sin(range.second/2),lower=2*sl*sl,upper=2*su*su;
                    if(!(lower>0))throw std::runtime_error("near union does not cover projection");const R span=log(upper/lower);const bool antipodal=range.second==p;int previous=-1;
                    for(int i=0;i<nx;++i){if(diag.KernelNodes>=options.MaxNodes)throw std::runtime_error("fast MMSI node budget exhausted");
                        const R x=panel.x0+(panel.x1-panel.x0)*rx.x[i];R d,jacobian=span,complement;
                        if(antipodal){const R tail=1-x,z=span*tail*tail;d=upper*exp(-z);complement=-2*radial::Expm1(-z);jacobian*=2*tail;}
                        else {d=lower*exp(span*x);complement=2-d;}
                        const R mu=std::min(std::max(R(1)-d,R(-1)),R(1)),sine=sqrt(std::max(R(0),d*complement));const std::array<R,3>local{sine*cp,sine*sp,mu};
                        auto t=containingTriangle;std::array<R,3>w{};
                        if(!source.info_.constant){std::array<R,3>u;Vec lookup;for(int k=0;k<3;++k){u[k]=a[k][0]*local[0]+a[k][1]*local[1]+a[k][2]*local[2];lookup[k]=scalar(u[k]);}
                            const int face=previous>=0&&source.Contains(previous,lookup)?previous:source.Find(lookup);previous=face;
                            if(face<0)throw std::runtime_error("source lookup failed");t=source.GetTriangle(face);R sum=0;
                            for(int k=0;k<3;++k){w[k]=Dot(Cross(convert(t.vertex[(k+1)%3],R(0)),convert(t.vertex[(k+2)%3],R(0))),u);sum+=w[k];}for(auto&v:w)v/=sum;}
                        R bottom=t.value[0].R1,top=t.value[0].R2;for(int k=1;k<3;++k){bottom+=w[k]*(t.value[k].R1-t.value[0].R1);top+=w[k]*(t.value[k].R2-t.value[0].R2);}
                        const auto kernel=RadialValues<R>(bottom,top,local,radius,0,options.DerivativeOrder);
                        const R weight=d*jacobian*(panel.x1-panel.x0)*dp*rx.w[i]*ry.w[j];
                        for(int f=0;f<source.info_.fields;++f){R density=t.value[0].q[f];for(int k=1;k<3;++k)density+=w[k]*(t.value[k].q[f]-t.value[0].q[f]);
                            for(int k=0;k<components;++k){const R term=weight*(density*kernel[k]);
                                if constexpr(std::is_same<R,double>::value)Accumulate(term,value[f*20+k],correction[f*20+k]);else value[f*20+k]+=term;}}
                        ++diag.KernelNodes;}}}
            WideValues out;for(int k=0;k<60;++k)out[k]=value[k]+correction[k];return out;};
        auto quad=[&](const Panel&p,int nx,int ny){return source.info_.constant?quadTyped(p,nx,ny,dd_real(0)):quadTyped(p,nx,ny,0.);};
        auto assess=[&](Panel&p){const auto low=quad(p,8,8);p.value=quad(p,12,12);p.priority=0;
            for(int f=0;f<source.info_.fields;++f)for(int k=0;k<components;++k){const int at=f*20+k;p.error[at]=2*::to_double(abs(p.value[at]-low[at]));p.priority=std::max(p.priority,p.error[at]/farTarget[at]);}};
        std::priority_queue<Panel>queue;WideValues total{},error{};
        auto update=[&](const Panel&p,double sign){for(int k=0;k<60;++k){total[k]+=sign*p.value[k];error[k]+=sign*p.error[k];}};
        for(std::size_t k=1;k<breaks.size();++k)if(breaks[k]>breaks[k-1]){Panel p;p.sector=int(k-1);p.p0=breaks[k-1];p.p1=breaks[k];assess(p);update(p,1);queue.push(std::move(p));}
        diag.InitialPanels=queue.size();for(;;){diag.ErrorRatio=0;for(int f=0;f<source.info_.fields;++f)for(int k=0;k<components;++k)
                diag.ErrorRatio=std::max(diag.ErrorRatio,std::max(0.,::to_double(error[f*20+k]))/farTarget[f*20+k]);
            if(diag.ErrorRatio<=1||diag.Refinements==MaxRefinements)break;
            const auto parent=queue.top();queue.pop();update(parent,-1);const auto xy=quad(parent,8,12),yx=quad(parent,12,8);double ex=0,ey=0;
            for(int f=0;f<source.info_.fields;++f)for(int k=0;k<components;++k){const int at=f*20+k;ex=std::max(ex,::to_double(abs(parent.value[at]-xy[at]))/farTarget[at]);ey=std::max(ey,::to_double(abs(parent.value[at]-yx[at]))/farTarget[at]);}
            for(int side=0;side<2;++side){auto child=parent;if(ex>=ey){const double mid=(parent.x0+parent.x1)/2;if(side)child.x0=mid;else child.x1=mid;}
                else {const dd_real mid=(parent.p0+parent.p1)/2;if(side)child.p0=mid;else child.p1=mid;}assess(child);update(child,1);queue.push(std::move(child));}++diag.Refinements;}
        diag.QuadratureConverged=diag.ErrorRatio<=1;
        diag.LimitReached=diag.ErrorRatio>1&&diag.Refinements==MaxRefinements;
        for(int f=0;f<source.info_.fields;++f){
            std::array<dd_real,20>local{};
            std::copy_n(total.begin()+20*f,components,local.begin());
            const auto global=Rotate(local,wideAxes,components);
            for(int k=0;k<components;++k)value[20*f+k]+=global[k];
        }
        return value;
    }
  public:
    Gravity GravityCartesian(const Vec&point,FastDiagnostics*diagnostics=nullptr)const {
        if(source_->info_.fields!=1)throw std::invalid_argument("gravity requires a scalar source");const auto f=Fields(point,diagnostics);Gravity out{};std::copy_n(f.begin(),20,out.begin());return out;
    }
    Magnetic MagneticCartesian(const Vec&point,FastDiagnostics*diagnostics=nullptr)const {
        if(source_->info_.fields!=3||source_->info_.options.DerivativeOrder<1)throw std::invalid_argument("magnetics requires a vector source and first derivatives");return Contract(Fields(point,diagnostics),source_->info_.options.DerivativeOrder);
    }
  private:
    static Magnetic Contract(const Values&v,int order){
        Magnetic out{};
        const int components=detail::Components(order-1);
        for(int k=0;k<components;++k)for(int f=0;f<3;++f){const auto&e=detail::Axes[detail::GravityOrder[k]];int a[3]={e[0],e[1],e[2]};++a[f];out[k]+=v[f*20+detail::Component(a[0],a[1],a[2])];}return out;
    }
    detail::Selection Select(const Vec& n, const dd_real& radius) const {
        using namespace detail;
        const auto& source = *source_;
        const int containing = source.Find(n);
        if (containing < 0) throw std::runtime_error("source mesh does not cover projection");
        auto stateAt = [&](const Triangle& t, const std::array<Vec, 3>& edges, const Vec& u) {
            Vec w;
            double sum = 0;
            for (int k = 0; k < 3; ++k) {
                w[k] = Dot(edges[k], u);
                sum += w[k];
            }
            for (auto& x : w) x /= sum;
            auto v = t.value[0];
            for (int k = 1; k < 3; ++k) {
                v.R1 += w[k] * (t.value[k].R1 - t.value[0].R1);
                v.R2 += w[k] * (t.value[k].R2 - t.value[0].R2);
                for (int f = 0; f < source.info_.fields; ++f) v.q[f] += w[k] * (t.value[k].q[f] - t.value[0].q[f]);
            }
            return v;
        };
        const auto containingTriangle = source.GetTriangle(containing);
        const auto projection = stateAt(containingTriangle, source.Geometry(containingTriangle.vertex).edge, n);
        const dd_real guard = dd_real("2e-14") * projection.R2;
        if (abs(radius - projection.R1) <= guard || abs(radius - projection.R2) <= guard)
            throw std::domain_error(
                "full third-order tensors are undefined on a source interface (2e-14 relative guard)");

        Selection selection{{}, containing, radius > projection.R2};
        for (int face : source.Candidates(n, angle_)) {
            const auto t = source.GetTriangle(face);
            const auto geometry = source.Geometry(t.vertex);
            const Vec center = Unit(geometry.center);
            double cosine = 1;
            for (const auto& v : t.vertex) cosine = std::min(cosine, Dot(center, v));
            if (Dot(center, n) < std::cos(std::min(PI, angle_ + std::acos(std::min(std::max(cosine, -1.), 1.)))))
                continue;
            Vec closest = t.vertex[0];
            double best = Dot(closest, n);
            const bool projected = source.Contains(face, n);
            if (projected) {
                closest = n;
                best = 1;
            } else
                for (int k = 0; k < 3; ++k) {
                    if (Dot(t.vertex[k], n) > best) {
                        closest = t.vertex[k];
                        best = Dot(closest, n);
                    }
                    const Vec normal = Scale(geometry.edge[k], 1 / geometry.edgeNorm[k]);
                    const Vec projected = Subtract(n, Scale(normal, Dot(n, normal)));
                    if (Norm(projected) == 0) continue;
                    const Vec foot = Unit(projected);
                    if (Dot(Cross(t.vertex[(k + 1) % 3], foot), normal) >= 0 &&
                        Dot(Cross(foot, t.vertex[(k + 2) % 3]), normal) >= 0 && Dot(n, foot) > best) {
                        closest = foot;
                        best = Dot(n, foot);
                    }
                }
            if (best < std::cos(angle_)) continue;
            bool varying = false;
            for (int k = 1; k < 3; ++k)
                varying = varying || t.value[k].R1 != t.value[0].R1 || t.value[k].R2 != t.value[0].R2 ||
                          t.value[k].q != t.value[0].q;
            selection.varying = selection.varying || varying;
            auto state = varying ? (projected ? projection : stateAt(t, geometry.edge, closest)) : t.value[0];

            selection.faces.emplace_back(face, state);
        }
        if (selection.faces.empty()) throw std::runtime_error("MMSI near cap contains no source face");
        return selection;
    }
    FastShellIntegrator(std::shared_ptr<const detail::IndexedSource>source,double angle):source_(std::move(source)),angle_(angle*PI/180){}
};
}
#if defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER) || defined(__INTEL_COMPILER))
#define TSP_BLOCK_AVX2
#include <immintrin.h>
#endif

namespace TSP_MMSI::detail::block {
using Wide = std::array<dd_real, 60>;
inline void check(bool valid, const char* message) {
    if (!valid) throw std::runtime_error(message);
}
struct Cost {
    std::uint64_t limit, nodes = 0;
    void add(std::uint64_t n) {
        if (n > limit - nodes) throw std::runtime_error("MMSI block node budget exhausted");
        nodes += n;
    }
};
template <class T>
using XYZ = std::array<T, 3>;
template <class T>
inline XYZ<T> lifted(const Vec& x) {
    return {T(x[0]), T(x[1]), T(x[2])};
}
template <class T>
inline XYZ<T> delta(const XYZ<T>& a, const XYZ<T>& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
template <class T>
inline XYZ<T> times(const XYZ<T>& v, const T& a) {
    return {a * v[0], a * v[1], a * v[2]};
}

inline double scalar(const dd_real& v) { return ::to_double(v); }
template <class T>
struct Z {
    T r = 0, i = 0;
    Z() = default;
    Z(T x, T y) : r(x), i(y) {}
    Z operator-(const Z& b) const { return {r - b.r, i - b.i}; }
    Z operator*(const Z& b) const { return {r * b.r - i * b.i, r * b.i + i * b.r}; }
    Z operator*(const T& b) const { return {r * b, i * b}; }
    Z& operator+=(const Z& b) {
        r += b.r;
        i += b.i;
        return *this;
    }
    Z& operator-=(const Z& b) {
        r -= b.r;
        i -= b.i;
        return *this;
    }
};
inline int idx(int n, int m) { return n * (n + 1) + m; }
using D = dd_real;
using ZD = Z<D>;
using Harm = std::vector<ZD>;
inline Harm diffH(const Harm& src, int p, int axis, double scale) {
    Harm dest(src.size());
    const D inv = D(1) / scale;
    for (int n = 1; n <= p; n++)
        for (int m = -n; m <= n; m++) {
            auto v = src[idx(n, m)] * inv;
            if (axis == 2) {
                if (std::abs(m) < n) dest[idx(n - 1, m)] += v * sqrt(D(n * n - m * m));
            } else {
                if (m < n - 1)
                    dest[idx(n - 1, m + 1)] +=
                        (v * sqrt(D((n - m) * (n - m - 1)))) * (axis == 0 ? ZD(.5, 0) : ZD(0, -.5));
                if (m > 1 - n)
                    dest[idx(n - 1, m - 1)] -=
                        (v * sqrt(D((n + m) * (n + m - 1)))) * (axis == 0 ? ZD(.5, 0) : ZD(0, .5));
            }
        }
    return dest;
}
struct Expansion {
    int p, channels;
    double scale;
    std::array<Harm, 3> c;
    std::vector<std::array<D, 2>> factors;
    Expansion(int deg, int ch, double l) : p(deg), channels(ch), scale(l), factors((p + 1) * (p + 1)) {
        check(p <= 64 && p >= 0 && scale > 0, "invalid local harmonic expansion");
        for (int f = 0; f < channels; f++) c[f].resize((p + 1) * (p + 1));
        for (int n = 1; n <= p; n++)
            for (int m = 0; m <= n; m++) {
                auto& v = factors[idx(n, m)];
                if (m < n - 1) {
                    const auto den = sqrt(D(n * n - m * m));
                    v[0] = D(2 * n - 1) / den;
                    v[1] = sqrt(D((n - 1) * (n - 1) - m * m)) / den;
                } else if (m == n - 1)
                    v[0] = sqrt(D(2 * n - 1));
                else
                    v[0] = -sqrt(D(2 * n - 1) / (2 * n));
            }
    }
    template <class Emit>
    void basis(const XYZ<D>& u, D r2, Emit emit) const {
        ZD R[3][65];
        R[0][0] = ZD(1, 0);
        const ZD xy(u[0], u[1]);
        for (int n = 0; n <= p; n++) {
            auto *a = R[n % 3], *b = R[(n + 2) % 3], *d = R[(n + 1) % 3];
            for (int m = 0; m <= n; m++) {
                const auto& v = factors[idx(n, m)];
                if (m < n - 1)
                    a[m] = b[m] * (u[2] * v[0]) - d[m] * (r2 * v[1]);
                else if (m == n - 1)
                    a[m] = b[m] * (u[2] * v[0]);
                else if (n)
                    a[m] = (xy * b[m - 1]) * v[0];
                emit(n, m, a[m]);
            }
        }
    }

    void finish() {
        for (int f = 0; f < channels; f++)
            for (int n = 1; n <= p; n++)
                for (int m = 1; m <= n; m++) {
                    const auto v = c[f][idx(n, m)];
                    c[f][idx(n, -m)] = (m % 2 ? ZD(-v.r, v.i) : ZD(v.r, -v.i));
                }
    }
    void eval(const std::vector<Vec>& obs, const Vec& center, int order, std::vector<Wide>& out) const {
        check(p >= order, "low expansion degree");
        std::vector<Harm> polys(obs.size(), Harm((p + 1) * (p + 1)));
        for (std::size_t i = 0; i < obs.size(); i++) {
            auto u = times(delta(lifted<D>(obs[i]), lifted<D>(center)), D(1) / scale);
            basis(u, Dot(u, u), [&](int n, int m, const ZD& v) { polys[i][idx(n, m)] = v; });
        }
        for (int f = 0; f < channels; f++) {
            std::array<Harm, 20> coeff;
            coeff[0] = c[f];
            for (int k = 0; k < Components(order); k++) {
                int d = Degree(k);
                if (k) {
                    int a[3] = {Axes[k][0], Axes[k][1], Axes[k][2]};
                    int j = a[2] ? 2 : a[1] ? 1 : 0;
                    --a[j];
                    coeff[k] = diffH(coeff[Component(a[0], a[1], a[2])], p - d + 1, j, scale);
                }
                for (std::size_t i = 0; i < obs.size(); i++) {
                    D sum = 0;
                    for (int n = 0; n <= p - d; n++)
                        for (int m = 0; m <= n; m++) {
                            int j = idx(n, m);
                            auto& a = coeff[k][j];
                            auto& v = polys[i][j];
                            sum += (m == 0 ? 1 : 2) * (a.r * v.r - a.i * v.i);
                        }
                    out[i][20 * f + k] += sum;
                }
            }
        }
    }
};
struct Bounds {
    Vec axis{};
    double radius = 0;
    explicit Bounds(const Vec& origin) : axis(Unit(origin)), radius(Norm(origin)) {}
};
struct FaceBox {
    double D, span, depth, angular, mincos;
    Vec strength;
};
inline double nearestChord(const std::array<Vec, 3>& v, const Vec& u) {
    double chord = 4;
    bool inside = true;
    for (int k = 0; k < 3; k++) {
        const auto& a = v[k];
        const auto& b = v[(k + 1) % 3];
        const Vec n = Unit(Cross(Subtract(b, a), Scale(a, -1)));
        auto w = Subtract(a, u);
        chord = std::min(chord, Dot(w, w));
        const double s = Dot(n, u);
        if (s < -1e-12) inside = false;
        const auto foot = Subtract(u, Scale(n, s));
        const double f = Norm(foot);
        if (f > 1e-14) {
            auto t = Scale(foot, 1 / f);
            if (Dot(Cross(a, t), n) >= -1e-12 && Dot(Cross(t, b), n) >= -1e-12) {
                w = Subtract(t, u);
                chord = std::min(chord, Dot(w, w));
            }
        }
    }
    return inside ? 0 : std::max(0., std::sqrt(chord) - 1e-12);
}
inline FaceBox box(const Triangle& t, const Bounds& b) {
    const auto& v = t.vertex;
    const auto a = Subtract(v[1], v[0]), c = Subtract(v[2], v[0]), d = Subtract(v[1], v[2]);
    const double diam = std::sqrt(std::max({Dot(a, a), Dot(c, c), Dot(d, d)}));
    const auto sum = Add(Add(v[0], v[1]), v[2]);
    const auto axis = Scale(sum, 1 / std::sqrt(Dot(sum, sum)));
    double rad = 0;
    for (const auto& x : v) {
        const auto w = Subtract(x, axis);
        rad = std::max(rad, Dot(w, w));
    }
    const double mincos = std::max(1e-5, 1 - .5 * rad - 3e-14);
    auto diff = Subtract(axis, b.axis);
    double chord = std::max(0., std::sqrt(Dot(diff, diff)) - std::sqrt(rad) - 3e-14);
    if (chord < diam * 1.6 || mincos < .5) chord = nearestChord(v, b.axis);
    double lo = t.value[0].R1, hi = t.value[0].R2, topmin = hi, botmax = lo, thick = 0;
    Vec q{};
    for (auto& s : t.value) {
        lo = std::min(lo, s.R1);
        hi = std::max(hi, s.R2);
        topmin = std::min(topmin, s.R2);
        botmax = std::max(botmax, s.R1);
        thick = std::max(thick, s.R2 - s.R1);
        for (int f = 0; f < 3; f++) q[f] = std::max(q[f], std::abs(s.q[f]));
    }
    const double r = std::min(hi, std::max(lo, b.radius * (1 - .5 * chord * chord)));
    double dist = std::max(0., std::sqrt((b.radius - r) * (b.radius - r) + b.radius * r * chord * chord) -
                                   2e-13 * std::max(b.radius, hi));
    // |det| <= ||B-A|| ||C-A||, and ||w|| >= mincos on the whole parental simplex.
    const double bound = .5 * diam * diam / (mincos * mincos * mincos) * hi * hi * thick * (1 + 1e-11);
    return {dist, hi * diam / mincos + std::max(hi - topmin, botmax - lo), thick, diam, mincos, Scale(q, bound)};
}
struct Layer {
    int p = 0;
    double lower = std::numeric_limits<double>::max();
    Vec Q{};
    std::vector<int> ids;
    void append(int face, const FaceBox& b) {
        ids.push_back(face);
        lower = std::min(lower, b.D);
        for (int f = 0; f < 3; f++) Q[f] += b.strength[f];
    }
};
inline void chooseDegree(Layer& g, const Values& budget, int channels, int order, double radius,
                         double allocation) {
    for (auto& q : g.Q) q *= 1 + std::numeric_limits<double>::epsilon() * (2 * g.ids.size() + 30);
    if (radius == 0) {
        g.p = order;
        return;
    }
    // The zonal solid harmonic averages powers of projections onto orthonormal pairs.
    // Its d-th Cartesian derivative costs at most s!/(s-d)!, with decreasing tail ratios.
    const double eta = radius / g.lower;
    for (int n = order; n <= 64; n++) {
        const int s = n + 1;
        if (eta * (s + 1) >= s + 1 - order) continue;
        double bound[4], scale = 1 / g.lower;
        for (int d = 0; d <= order; d++) {
            bound[d] = scale * std::pow(eta, s - d) / (1 - eta * (s + 1) / (s + 1 - d));
            scale *= (s - d) / g.lower;
        }
        double score = 0;
        for (int f = 0; f < channels; f++)
            for (int k = 0; k < Components(order); k++)
                score = std::max(score, g.Q[f] * bound[Degree(k)] / budget[f * 20 + k]);
        if (score <= allocation) {
            g.p = n;
            return;
        }
    }
    throw std::runtime_error("MMSI local expansion exceeds degree 64");
}
inline std::pair<int, int> orders(const FaceBox& b, int extra) {
    const auto select = [](double size, int low, int high) {
        return std::min(high, std::max(low, int(std::ceil(20.5 / std::asinh(2. / std::max(size, 1e-14))))));
    };
    double size = std::max(b.span / std::max(b.D, 1e-14), b.angular / b.mincos);
    const double da = std::min(5., size), dr = std::min(3., b.depth / std::max(b.D, 1e-14));
    return {select(da, 3, 44) + 1 + extra, select(dr, 2, 34) + extra};
}
inline const Rule<D>& rule(int n) {
    static thread_local std::array<std::unique_ptr<Rule<D>>, 61> cache;
    auto& p = cache.at(n);
    if (!p) p.reset(new Rule<D>(n));
    return *p;
}
#ifdef TSP_BLOCK_AVX2
#if !defined(__cpp_aligned_new) || (defined(__GLIBCXX__) && !defined(_GLIBCXX_RELEASE))
struct Lanes {
    double data[4];
    Lanes(__m256d v) { _mm256_storeu_pd(data, v); }
    operator __m256d() const { return _mm256_loadu_pd(data); }
};
#else
using Lanes = __m256d;
#endif
struct Quad {
    Lanes h, l;
    Quad() : h(_mm256_setzero_pd()), l(_mm256_setzero_pd()) {}
    Quad(double x) : h(_mm256_set1_pd(x)), l(_mm256_setzero_pd()) {}
    explicit Quad(const D& x) : h(_mm256_set1_pd(x.x[0])), l(_mm256_set1_pd(x.x[1])) {}
    Quad(__m256d a, __m256d b) : h(a), l(b) {}
    static Quad pack(double a, double b, double c, double d) {
        return {_mm256_setr_pd(a, b, c, d), _mm256_setzero_pd()};
    }
    static Quad norm(__m256d a, __m256d b) {
        auto v = _mm256_add_pd(a, b);
        return {v, _mm256_sub_pd(b, _mm256_sub_pd(v, a))};
    }
    Quad operator-() const {
        auto sign = _mm256_set1_pd(-0.);
        return {_mm256_xor_pd(h, sign), _mm256_xor_pd(l, sign)};
    }
    Quad operator+(const Quad& b) const {
        auto s = _mm256_add_pd(h, b.h), v = _mm256_sub_pd(s, h);
        auto e = _mm256_add_pd(_mm256_sub_pd(h, _mm256_sub_pd(s, v)), _mm256_sub_pd(b.h, v));
        return norm(s, _mm256_add_pd(e, _mm256_add_pd(l, b.l)));
    }
    Quad operator-(const Quad& b) const {
        auto s = _mm256_sub_pd(h, b.h), v = _mm256_sub_pd(s, h);
        auto e = _mm256_sub_pd(_mm256_sub_pd(h, _mm256_sub_pd(s, v)), _mm256_add_pd(b.h, v));
        return norm(s, _mm256_add_pd(e, _mm256_sub_pd(l, b.l)));
    }
    Quad operator*(const Quad& b) const {
        auto s = _mm256_mul_pd(h, b.h), e = _mm256_fmsub_pd(h, b.h, s);
        return norm(s, _mm256_fmadd_pd(l, b.h, _mm256_fmadd_pd(h, b.l, e)));
    }
    Quad& operator+=(const Quad& b) { return *this = *this + b; }
    Quad& operator-=(const Quad& b) { return *this = *this - b; }
    Quad inverseRoot() const {
        auto one = _mm256_set1_pd(1.);
        auto v = _mm256_div_pd(one, _mm256_sqrt_pd(h)), s = _mm256_mul_pd(v, v);
        auto resid = _mm256_fnmadd_pd(h, s, one);
        auto err = _mm256_fnmadd_pd(l, s, _mm256_fnmadd_pd(h, _mm256_fmsub_pd(v, v, s), resid));
        return norm(v, _mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(.5), v), err));
    }
    D sum() const {
        alignas(32) double x[4], y[4];
        _mm256_store_pd(x, h);
        _mm256_store_pd(y, l);
        return (D(x[0], y[0]) + D(x[1], y[1])) + (D(x[2], y[2]) + D(x[3], y[3]));
    }
};
inline Quad load4(const D& a, const D& b, const D& c, const D& d) {
    return {_mm256_setr_pd(a.x[0], b.x[0], c.x[0], d.x[0]), _mm256_setr_pd(a.x[1], b.x[1], c.x[1], d.x[1])};
}
#else
struct Quad {
    std::array<D, 4> v{};
    Quad() = default;
    Quad(double x) : Quad(D(x)) {}
    explicit Quad(const D& x) { v.fill(x); }
    Quad(D a, D b, D c, D d) : v{a, b, c, d} {}
    static Quad pack(double a, double b, double c, double d) { return {a, b, c, d}; }
    Quad operator-() const { return {-v[0], -v[1], -v[2], -v[3]}; }
    Quad& operator+=(const Quad& b) {
        for (int i = 0; i < 4; i++) v[i] += b.v[i];
        return *this;
    }
    Quad& operator-=(const Quad& b) {
        for (int i = 0; i < 4; i++) v[i] -= b.v[i];
        return *this;
    }
    Quad operator+(const Quad& b) const { return Quad(*this) += b; }
    Quad operator-(const Quad& b) const { return Quad(*this) -= b; }
    Quad operator*(const Quad& b) const { return {v[0] * b.v[0], v[1] * b.v[1], v[2] * b.v[2], v[3] * b.v[3]}; }
    Quad inverseRoot() const {
        Quad t;
        for (int i = 0; i < 4; i++) t.v[i] = D(1) / sqrt(v[i]);
        return t;
    }
    D sum() const { return (v[0] + v[1]) + (v[2] + v[3]); }
};
inline Quad load4(const D& a, const D& b, const D& c, const D& d) { return {a, b, c, d}; }
#endif
using V4 = XYZ<Quad>;
using QZ = Z<Quad>;

inline V4 pack4(const Vec& v0, const Vec& v1, const Vec& v2, const Vec& v3) {
    V4 out;
    for (int j = 0; j < 3; j++) out[j] = Quad::pack(v0[j], v1[j], v2[j], v3[j]);
    return out;
}
struct Columns {
    V4 a, b, c, value[3];
    Quad lo[3], th[3], det;
    explicit Columns(const Triangle* t) {
        V4 v[3];
        for (int i = 0; i < 3; i++) {
            const auto& x = t[0].value[i];
            const auto& y = t[1].value[i];
            const auto& z = t[2].value[i];
            const auto& w = t[3].value[i];
            v[i] = pack4(t[0].vertex[i], t[1].vertex[i], t[2].vertex[i], t[3].vertex[i]);
            value[i] = pack4(x.q, y.q, z.q, w.q);
            lo[i] = Quad::pack(x.R1, y.R1, z.R1, w.R1);
            th[i] = Quad::pack(x.R2, y.R2, z.R2, w.R2) - lo[i];
        }
        a = v[0];
        b = delta(v[1], a);
        c = delta(v[2], a);
        det = Dot(a, Cross(b, c));
        for (int k = 1; k < 3; k++) {
            lo[k] -= lo[0];
            th[k] -= th[0];
            value[k] = delta(value[k], value[0]);
        }
    }
};
template <int C>
struct VectorCoefficients {
    Expansion& e;
    int p;
    std::vector<std::array<QZ, C>> coeff;
    std::vector<std::array<Quad, 2>> factors;
    QZ R[3][65];
    explicit VectorCoefficients(Expansion& exp)
        : e(exp), p(e.p), coeff((p + 1) * (p + 1)), factors((p + 1) * (p + 1)) {
        for (int n = 1; n <= p; n++)
            for (int m = 0; m <= n; m++) {
                int j = idx(n, m);
                factors[j][0] = Quad(e.factors[j][0]);
                factors[j][1] = Quad(e.factors[j][1]);
            }
    }
    void node(const V4& z, const V4& q) {
        const auto inv = Dot(z, z).inverseRoot();
        const Quad s(e.scale);
        const auto k = s * (inv * inv), r2 = k * s, up = k * z[2];
        const QZ xy(k * z[0], -(k * z[1]));
        R[0][0] = QZ(inv, Quad(0.));
        for (int n = 0; n <= p; n++) {
            auto *a = R[n % 3], *b = R[(n + 2) % 3], *d = R[(n + 1) % 3];
            int base = n * (n + 1);
            for (int m = 0; m <= n; m++) {
                const auto& v = factors[base + m];
                auto& u = a[m];
                if (m < n - 1)
                    u = b[m] * (up * v[0]) - d[m] * (r2 * v[1]);
                else if (m == n - 1)
                    u = b[m] * (up * v[0]);
                else if (n)
                    u = (xy * b[m - 1]) * v[0];
                for (int f = 0; f < C; f++) coeff[base + m][f] += u * q[f];
            }
        }
    }
    void finish() {
        for (int n = 0; n <= p; n++)
            for (int m = 0; m <= n; m++)
                for (int j = 0; j < C; j++) {
                    auto& x = coeff[idx(n, m)][j];
                    e.c[j][idx(n, m)] += ZD(x.r.sum(), x.i.sum());
                }
    }
};
template <int C, class Accumulator>
inline void packVolume(Accumulator& e, const Triangle* tri, int na, int nr, const V4& center) {
    const auto& g = rule(na);
    const auto& z = rule(nr);
    Columns p(tri);
    for (int i = 0; i < na; i++) {
        Quad s(g.x[i]), rest(1 - g.x[i]), wx(g.w[i] * (1 - g.x[i]));
        V4 a0, q0;
        for (int k = 0; k < 3; k++) a0[k] = p.a[k] + s * p.b[k];
        for (int k = 0; k < C; k++) q0[k] = p.value[0][k] + s * p.value[1][k];
        const Quad bottom = p.lo[0] + s * p.lo[1], height = p.th[0] + s * p.th[1];
        for (int j = 0; j < na; j++) {
            const Quad t = rest * Quad(g.x[j]);
            V4 a, u, q;
            for (int k = 0; k < 3; k++) a[k] = a0[k] + t * p.c[k];
            const auto inv = Dot(a, a).inverseRoot();
            u = times(a, inv);
            auto lo = bottom + t * p.lo[2], th = height + t * p.th[2];
            const Quad w = wx * Quad(g.w[j]) * p.det * inv * inv * inv * th;
            for (int k = 0; k < C; k++) q[k] = (q0[k] + t * p.value[2][k]) * w;
            for (int l = 0; l < nr; l++) {
                const Quad r = lo + th * Quad(z.x[l]), rw = Quad(z.w[l]) * r * r;
                V4 mass;
                for (int h = 0; h < C; h++) mass[h] = q[h] * rw;
                e.node(delta(times(u, r), center), mass);
            }
        }
    }
}
template <int C, class Accumulator, class InputMesh>
inline void build4(const InputMesh& s, const std::vector<int>& ids, const Vec& center, int extra, Cost& cost,
                   Accumulator& sink) {
    struct Four {
        Triangle t[4];
        int k = 0;
    };
    std::vector<std::unique_ptr<Four>> buf(49 * 49);
    Bounds b(center);
    const auto x = lifted<Quad>(center);
    for (int id : ids) {
        auto t = s.GetTriangle(id);
        auto [a, r] = orders(box(t, b), extra);
        cost.add(a * a * r);
        auto& bucket = buf[49 * a + r];
        if (!bucket) bucket.reset(new Four());
        auto& v = *bucket;

        v.t[v.k++] = t;
        if (v.k == 4) {
            packVolume<C>(sink, v.t, a, r, x);
            v.k = 0;
        }
    }
    for (int j = 0; j < int(buf.size()); j++)
        if (buf[j] && buf[j]->k) {
            auto& v = *buf[j];
            while (v.k < 4) {
                auto& t = v.t[v.k++];
                t = v.t[0];
                for (auto& z : t.value) z.q = {};
            }
            packVolume<C>(sink, v.t, j / 49, j % 49, x);
        }
    sink.finish();
}
template <int C>
struct VolumeSum {
    std::array<Quad, 20 * C> total{};
    Wide& reduced;
    int order;
    VolumeSum(Wide& dest, int k) : reduced(dest), order(k) {}
    void node(const V4& z, const V4& q) {
        auto r = Dot(z, z).inverseRoot();
        auto r2 = r * r, r3 = r * r2, r4 = r2 * r2;
        auto d = times(z, r);
        auto collect = [&](int i, Quad v) {
            for (int f = 0; f < C; f++) total[20 * f + i] += v * q[f];
        };
        collect(0, r);
        if (order == 0) return;
        for (int i = 0; i < 3; i++) collect(i + 1, d[i] * r2);
        if (order < 2) return;
        int n = 4, h = 10;
        for (int i = 0; i < 3; i++)
            for (int j = i; j < 3; j++) {
                Quad product = d[i] * d[j];
                auto v = product * Quad(3.);
                if (i == j) v -= Quad(1.);
                collect(n++, v * r3);
                if (order > 2)
                    for (int k = j; k < 3; k++) {
                        Quad w = product * d[k] * Quad(15.);
                        if (i == j) w -= Quad(3.) * d[k];
                        if (j == k) w -= Quad(3.) * d[i];
                        if (i == k) w -= Quad(3.) * d[j];
                        collect(h++, w * r4);
                    }
            }
    }
    void finish() {
        for (int f = 0; f < C; f++)
            for (int k = 0; k < Components(order); k++) reduced[20 * f + k] += total[20 * f + k].sum();
    }
};
inline double batchFma(double a, double b, double c) {
#ifdef TSP_BLOCK_AVX2
    return _mm_cvtsd_f64(_mm_fmadd_sd(_mm_set_sd(a), _mm_set_sd(b), _mm_set_sd(c)));
#else
    return std::fma(a, b, c);
#endif
}
template <int C>
struct Batch {
    static constexpr int N = 64;
    using A = double[N];
    A x{}, y{}, z{}, d{}, weight[C]{}, re[3][65]{}, im[3][65]{};
    int used = 0;
    Expansion& exp;
    explicit Batch(Expansion& e) : exp(e) {}
    void add(const Vec& r, const Vec& q) {
        const int i = used++;
        const double inv = 1 / std::sqrt(Dot(r, r));
        x[i] = r[0] * inv;
        y[i] = r[1] * inv;
        z[i] = r[2] * inv;
        d[i] = exp.scale * inv;
        for (int k = 0; k < C; k++) weight[k][i] = q[k] * inv;
        if (used == N) flush();
    }
#ifdef TSP_BLOCK_AVX2
    static ZD contribution(const double* u, const double* v, const double* w) {
        __m256d a[4]{}, b[4]{};
        for (int i = 0; i < N; i += 16)
            for (int k = 0; k < 4; k++) {
                const int idx = i + k * 4;
                auto wt = _mm256_loadu_pd(w + idx);
                a[k] = _mm256_fmadd_pd(_mm256_loadu_pd(u + idx), wt, a[k]);
                b[k] = _mm256_fnmadd_pd(_mm256_loadu_pd(v + idx), wt, b[k]);
            }
        auto sum = [](const __m256d* p) {
            auto t = _mm256_add_pd(_mm256_add_pd(p[0], p[1]), _mm256_add_pd(p[2], p[3]));
            auto h = _mm_add_pd(_mm256_castpd256_pd128(t), _mm256_extractf128_pd(t, 1));
            return _mm_cvtsd_f64(_mm_add_sd(h, _mm_unpackhi_pd(h, h)));
        };
        return ZD(sum(a), sum(b));
    }
#else
    static double weighted(const double* v, const double* weight, double sign) {
        double parts[16]{};
        for (int i = 0; i < N; i += 16)
            for (int j = 0; j < 16; ++j) parts[j] = std::fma(sign * v[i + j], weight[i + j], parts[j]);
        double lane[4];
        for (int j = 0; j < 4; ++j) lane[j] = (parts[j] + parts[4 + j]) + (parts[8 + j] + parts[12 + j]);
        return (lane[0] + lane[2]) + (lane[1] + lane[3]);
    }
#endif
    void flush() {
        if (!used) return;
        for (int i = used; i < N; ++i) {
            x[i] = y[i] = z[i] = d[i] = 0;
            for (int f = 0; f < C; f++) weight[f][i] = 0;
        }
        for (int i = 0; i < N; i++) {
            re[0][0][i] = 1;
            im[0][0][i] = 0;
        }
        for (int n = 0; n <= exp.p; n++) {
            int r = n % 3, b = (n + 2) % 3, a = (n + 1) % 3;
            for (int m = 0; m <= n; m++) {
                int j = idx(n, m);
                double s = scalar(exp.factors[j][0]), t = scalar(exp.factors[j][1]);
#ifdef TSP_BLOCK_AVX2
                auto sv = _mm256_set1_pd(s);
                if (m < n - 1) {
                    const auto tv = _mm256_set1_pd(-t);
                    for (int i = 0; i < N; i += 4) {
                        auto sz = _mm256_mul_pd(sv, _mm256_loadu_pd(z + i));
                        auto rr = _mm256_mul_pd(tv, _mm256_loadu_pd(re[a][m] + i));
                        auto ii = _mm256_mul_pd(tv, _mm256_loadu_pd(im[a][m] + i));
                        _mm256_storeu_pd(re[r][m] + i, _mm256_fmadd_pd(sz, _mm256_loadu_pd(re[b][m] + i), rr));
                        _mm256_storeu_pd(im[r][m] + i, _mm256_fmadd_pd(sz, _mm256_loadu_pd(im[b][m] + i), ii));
                    }
                } else if (m == n - 1) {
                    for (int i = 0; i < N; i += 4) {
                        auto sz = _mm256_mul_pd(sv, _mm256_loadu_pd(z + i));
                        _mm256_storeu_pd(re[r][m] + i, _mm256_mul_pd(sz, _mm256_loadu_pd(re[b][m] + i)));
                        _mm256_storeu_pd(im[r][m] + i, _mm256_mul_pd(sz, _mm256_loadu_pd(im[b][m] + i)));
                    }
                } else if (n) {
                    for (int i = 0; i < N; i += 4) {
                        auto u = _mm256_loadu_pd(re[b][m - 1] + i), v = _mm256_loadu_pd(im[b][m - 1] + i);
                        auto x0 = _mm256_loadu_pd(x + i), y0 = _mm256_loadu_pd(y + i);
                        auto rr = _mm256_fmsub_pd(x0, u, _mm256_mul_pd(y0, v));
                        auto ii = _mm256_fmadd_pd(x0, v, _mm256_mul_pd(y0, u));
                        _mm256_storeu_pd(re[r][m] + i, _mm256_mul_pd(sv, rr));
                        _mm256_storeu_pd(im[r][m] + i, _mm256_mul_pd(sv, ii));
                    }
                }
                for (int f = 0; f < C; f++) exp.c[f][j] += contribution(re[r][m], im[r][m], weight[f]);
#else
                if (m < n - 1) {
                    for (int i = 0; i < N; i++) {
                        re[r][m][i] = std::fma(s * z[i], re[b][m][i], -t * re[a][m][i]);
                        im[r][m][i] = std::fma(s * z[i], im[b][m][i], -t * im[a][m][i]);
                    }
                } else if (m == n - 1) {
                    for (int i = 0; i < N; i++) {
                        re[r][m][i] = s * z[i] * re[b][m][i];
                        im[r][m][i] = s * z[i] * im[b][m][i];
                    }
                } else if (n) {
                    for (int i = 0; i < N; i++) {
                        double u = re[b][m - 1][i], v = im[b][m - 1][i];
                        re[r][m][i] = s * std::fma(x[i], u, -y[i] * v);
                        im[r][m][i] = s * std::fma(x[i], v, y[i] * u);
                    }
                }
                for (int f = 0; f < C; f++) {
                    exp.c[f][j] += ZD(weighted(re[r][m], weight[f], 1.), weighted(im[r][m], weight[f], -1.));
                }
#endif
            }
            for (int f = 0; f < C; f++)
                for (int i = 0; i < N; i++) weight[f][i] *= d[i];
        }
        used = 0;
    }
};
#undef TSP_BLOCK_AVX2
struct DoubleRule {
    std::vector<double> x, w;
    explicit DoubleRule(int n) {
        const auto& g = rule(n);
        for (int i = 0; i < n; ++i) {
            x.push_back(scalar(g.x[i]));
            w.push_back(scalar(g.w[i]));
        }
    }
};
inline const DoubleRule& binaryRule(int n) {
    static thread_local std::array<std::unique_ptr<DoubleRule>, 49> rules;
    auto& v = rules.at(n);
    if (!v) v.reset(new DoubleRule(n));
    return *v;
}
template <class T>
inline T muladd(T a, T b, T c) {
    if constexpr (std::is_same<T, double>::value)
        return batchFma(a, b, c);
    else
        return a * b + c;
}
template <class T, int Channels>
struct Parent {
    XYZ<T> A, B, C, q0, qs, qt;
    T det, lo, ls, lt, th, ts, tt;
    explicit Parent(const Triangle& t) {
        constexpr int i = 0, j = 1, k = 2;
        A = lifted<T>(t.vertex[i]);
        B = delta(lifted<T>(t.vertex[j]), A);
        C = delta(lifted<T>(t.vertex[k]), A);
        det = Dot(A, Cross(B, C));
        if (det < 0) det = -det;
        const auto& a = t.value[i];
        const auto& b = t.value[j];
        const auto& c = t.value[k];
        q0 = lifted<T>(a.q);
        qs = delta(lifted<T>(b.q), q0);
        qt = delta(lifted<T>(c.q), q0);
        lo = a.R1;
        ls = T(b.R1) - lo;
        lt = T(c.R1) - lo;
        th = T(a.R2) - lo;
        ts = T(b.R2) - b.R1 - th;
        tt = T(c.R2) - c.R1 - th;
    }
    template <class Emit>
    void ray(const T& s, const T& t, const T& weight, Emit& emit) const {
        XYZ<T> w, q{};
        for (int i = 0; i < 3; i++) w[i] = muladd(t, C[i], muladd(s, B[i], A[i]));
        using std::sqrt;
        T len2 = Dot(w, w), inv = T(1) / sqrt(len2);
        for (int i = 0; i < Channels; i++) q[i] = muladd(t, qt[i], muladd(s, qs[i], q0[i]));
        T bottom = muladd(t, lt, muladd(s, ls, lo)), thick = muladd(t, tt, muladd(s, ts, th));
        emit(times(w, inv), bottom, thick, q, weight * det * inv / len2);
    }
    template <class RuleType, class Emit>
    void rays(const RuleType& g, Emit emit) const {
        const int n = int(g.x.size());
        for (int i = 0; i < n; i++) {
            const T s = g.x[i], complement = 1 - s, jac = g.w[i] * complement;
            for (int j = 0; j < n; j++) ray(s, complement * g.x[j], jac * g.w[j], emit);
        }
    }
};
// Symmetric rules of degrees 6 and 8 match the total degree of the 4x4 and 5x5 Duffy rules.
struct AngularRule {
    struct Node { double s, t, w; };
    std::vector<Node> nodes;
    D mass = 0;
    explicit AngularRule(int n) {
        auto orbit = [&](double a, double b, double c, double w) {
            nodes.push_back({a, b, w});
            nodes.push_back({b, c, w});
            nodes.push_back({c, a, w});
        };
        auto three = [&](double a, double w) { orbit(a, a, 1 - 2 * a, w); };
        auto six = [&](double a, double b, double c, double w) {
            orbit(a, b, c, w);
            orbit(b, a, c, w);
        };
        if (n == 4) {
            three(.24928674517091042129, .058393137863189683012);
            three(.06308901449150222834, .025422453185103408460);
            six(.31035245103378440542, .63650249912139864723, .05314504984481694735, .041425537809186787596);
        } else if (n == 5) {
            nodes.push_back({1. / 3, 1. / 3, .072157803838893584125});
            three(.459292588292723156028, .047545817133642312396);
            three(.170569307751760206622, .051608685267359125140);
            three(.050547228317030975458, .016229248811599040155);
            six(.263112829634638113421, .728492392955404281241, .008394777409957605337, .013615157087217497132);
        } else {
            const auto& g = binaryRule(n);
            for (int i = 0; i < n; i++) {
                const double a = 1 - g.x[i], jac = g.w[i] * a;
                for (int j = 0; j < n; j++) nodes.push_back({g.x[i], a * g.x[j], jac * g.w[j]});
            }
        }
        for (auto v : nodes) mass += D(v.w);
    }
};
template <int C>
inline void volume(const Triangle& t, const AngularRule& angular, int nr, const Vec& center, Batch<C>& emit) {
    const auto& z = binaryRule(nr);
    auto radial = [&](const Vec& u, double a, double thick, const Vec& q, double w) {
        const double jac = thick * w;
        Vec base;
        for (int j = 0; j < 3; j++) base[j] = batchFma(a, u[j], -center[j]);
        for (int d = 0; d < nr; d++) {
            const double offset = thick * z.x[d], r = a + offset;
            Vec dir;
            for (int j = 0; j < 3; j++) dir[j] = batchFma(offset, u[j], base[j]);
            emit.add(dir, Scale(q, jac * z.w[d] * r * r));
        }
    };
    const Parent<double, C> parent(t);
    for (const auto& v : angular.nodes) parent.ray(v.s, v.t, v.w, radial);
}
template <int C>
struct RayIntegral {
    std::array<XYZ<D>, 3> basis{}, back{};
    D radius;
    Wide local{};
    int order;
    RayIntegral(const Vec& x, int k) : order(k) {
        auto r = lifted<D>(x);
        radius = sqrt(Dot(r, r));
        basis[2] = times(r, D(1) / radius);
        const XYZ<D> pole = std::abs(scalar(basis[2][2])) < .9 ? XYZ<D>{0, 0, 1} : XYZ<D>{0, 1, 0};
        auto w = Cross(basis[2], pole);
        basis[0] = times(w, D(1) / sqrt(Dot(w, w)));
        basis[1] = Cross(basis[2], basis[0]);
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) back[i][j] = basis[j][i];
    }
    void operator()(const XYZ<D>& u, D a, D thick, const XYZ<D>& q, D weight) {
        auto z = XYZ<D>{Dot(u, basis[0]), Dot(u, basis[1]), Dot(u, basis[2])};
        const auto v = RadialValues<D>(a, a + thick, z, radius, 0, order);
        for (int f = 0; f < C; f++) {
            D w = q[f] * weight;
            for (int k = 0; k < Components(order); k++) local[20 * f + k] += w * v[k];
        }
    }
    void append(Wide& dest) const {
        for (int f = 0; f < C; f++) {
            std::array<D, 20> u{};
            std::copy_n(local.begin() + 20 * f, Components(order), u.begin());
            auto g = Rotate(u, back, Components(order));
            for (int i = 0; i < Components(order); i++) dest[20 * f + i] += g[i];
        }
    }
};

struct OuterTeam {
#ifdef TSP_MPI
    MPI_Comm comm;
    int rank, size;

    void combine(Expansion& e) const {
        // Exchange both words of each complex component and sum in rank order.
        const int stride = 4 * int(e.c[0].size()) * e.channels;
        std::vector<double> parts(size * stride);
        double* dst = parts.data() + rank * stride;
        for (int f = 0; f < e.channels; f++)
            for (const auto& z : e.c[f]) {
                *dst++ = z.r._hi();
                *dst++ = z.r._lo();
                *dst++ = z.i._hi();
                *dst++ = z.i._lo();
            }
        tsp_detail::MPICheck(MPI_Allgather(MPI_IN_PLACE, 0, MPI_DOUBLE, parts.data(), stride, MPI_DOUBLE, comm),
                             "outer coefficients");
        const double* src = parts.data();
        for (int r = 0; r < size; r++) {
            for (int f = 0; f < e.channels; f++)
                for (auto& z : e.c[f]) {
                    const ZD v{D(src[0], src[1]), D(src[2], src[3])};
                    if (r == 0) z = v;
                    else z += v;
                    src += 4;
                }
        }
    }
#endif
};
template <int C>
inline void normalized(const IndexedSource& s, const Layer& g, const Vec& center, Expansion& out, Cost& cost,
                       const OuterTeam* team) {
    struct Slot {
        Expansion coeff;
        Batch<C> batch;
        AngularRule angular;
        Slot(int p, double scale, int na) : coeff(p, C, scale), batch(coeff), angular(na) {}
    };
    std::vector<std::unique_ptr<Slot>> byOrder(49 * 49);
    const auto origin = Bounds(center);
    std::pair<int, int> range{0, int(g.ids.size())};
#ifdef TSP_MPI
    if (team) range = tsp_detail::OwnedRange(range.second, team->rank, team->size);
#else
    (void)team;
#endif
    for (int i = range.first; i < range.second; i++) {
        const auto v = s.GetTriangle(g.ids[i]);
        auto [na, nr] = orders(box(v, origin), 0);
        auto& slot = byOrder[na * 49 + nr];
        if (!slot) slot.reset(new Slot(g.p, g.lower, na));
        cost.add(slot->angular.nodes.size() * nr);
        volume(v, slot->angular, nr, center, slot->batch);
    }
    for (int k = 0; k < int(byOrder.size()); k++)
        if (byOrder[k]) {
            auto& v = *byOrder[k];
            v.batch.flush();
            D radial = 0;
            for (double w : binaryRule(k % 49).w) radial += D(w);
            const auto factor = D(.5) / (v.angular.mass * radial);
            for (int j = 0; j < C; j++)
                for (int n = 0; n <= g.p; n++)
                    for (int m = 0; m <= n; m++) out.c[j][idx(n, m)] += v.coeff.c[j][idx(n, m)] * factor;
        }
#ifdef TSP_MPI
    if (team) team->combine(out);
#endif
}
struct UV {
    double s = 0, t = 0;
};
inline UV mid(UV a, UV b) { return {(a.s + b.s) * .5, (a.t + b.t) * .5}; }
inline SourceValue mix(const Triangle& t, UV a) {
    auto z = t.value[0];
    z.R1 += a.s * (t.value[1].R1 - t.value[0].R1) + a.t * (t.value[2].R1 - t.value[0].R1);
    z.R2 += a.s * (t.value[1].R2 - t.value[0].R2) + a.t * (t.value[2].R2 - t.value[0].R2);
    for (int f = 0; f < 3; f++)
        z.q[f] += a.s * (t.value[1].q[f] - t.value[0].q[f]) + a.t * (t.value[2].q[f] - t.value[0].q[f]);
    return z;
}
inline Vec mixdir(const Triangle& t, UV uv) {
    auto p = t.vertex[0];
    return Unit(Add(p, Add(Scale(Subtract(t.vertex[1], p), uv.s), Scale(Subtract(t.vertex[2], p), uv.t))));
}
struct TriPanel {
    UV a, b, c;
    double area() const { return std::abs((b.s - a.s) * (c.t - a.t) - (c.s - a.s) * (b.t - a.t)); }
};
template <class Emit>
inline void visit(const Triangle& t, const SourceValue& s, TriPanel u, const Bounds& b, int level, Emit& emit) {
    Triangle sub;
    UV w[3] = {u.a, u.b, u.c};
    double capUp = 0, capLo = 0;
    for (int j = 0; j < 3; j++) {
        sub.vertex[j] = mixdir(t, w[j]);
        auto v = mix(t, w[j]);
        sub.value[j] = v;
        capUp = std::max(capUp, std::abs(v.R2 - s.R2));
        capLo = std::max(capLo, std::abs(v.R1 - s.R1));
    }
    const auto lim = box(sub, b);
    for (auto& v : sub.value) {
        v.R1 = std::min(v.R1, s.R1);
        v.R2 = std::max(v.R2, s.R2);
    }
    auto low = box(sub, b).D;
    if (lim.span > 1.28 * low) {
        check(level < 24, "subdivision unresolved: insufficient positive clearance");
        auto h = mid(u.a, u.b), k = mid(u.b, u.c), j = mid(u.c, u.a);
        visit(t, s, {u.a, h, j}, b, level + 1, emit);
        visit(t, s, {h, u.b, k}, b, level + 1, emit);
        visit(t, s, {j, k, u.c}, b, level + 1, emit);
        visit(t, s, {k, j, h}, b, level + 1, emit);
    } else {
        check(low > 0, "invalid P1 panel");
        emit(u, lim.span / low, lim.angular / lim.mincos, capUp / low, capLo / low, (s.R2 - s.R1) / low);
    }
}
inline int glOrder(double ratio, int extra) {
    const auto size = std::max(1e-14, std::min(ratio, 6.));
    return std::min(60, std::max(2, int(std::ceil(21. / std::asinh(2. / size))) + extra));
}
struct QuadRule {
    std::vector<Quad> x, w;
    explicit QuadRule(int n) {
        const auto& g = rule(n);
        for (int i = 0; i < n; i += 4) {
            D a[4]{}, b[4]{};
            for (int j = 0; j < 4 && i + j < n; j++) {
                a[j] = g.x[i + j];
                b[j] = g.w[i + j];
            }
            x.push_back(load4(a[0], a[1], a[2], a[3]));
            w.push_back(load4(b[0], b[1], b[2], b[3]));
        }
    }
};
inline const QuadRule& quadRule(int n) {
    static thread_local std::array<std::unique_ptr<QuadRule>, 61> q;
    auto& p = q.at(n);
    if (!p) p.reset(new QuadRule(n));
    return *p;
}
template <int C>
inline void correction(const IndexedSource& src, const Vec& observer, const FrozenFaces& core, int order,
                       Cost& cost, Wide& dest) {
    const auto x = lifted<Quad>(observer);
    const Bounds b(observer);
    VolumeSum<C> direct(dest, order);
    for (const auto& entry : core) {
        const int id = entry.first;
        const auto& s = entry.second;
        auto t = src.GetTriangle(id);
        bool vary = false;
        for (auto& v : t.value) vary = vary || v.q != s.q;
        if (!vary &&
            std::all_of(t.value.begin(), t.value.end(), [&](auto& v) { return v.R1 == s.R1 && v.R2 == s.R2; }))
            continue;
        Triangle tri[4] = {t, t, t, t};
        Columns p(tri);
        V4 frozen = lifted<Quad>(s.q);
        const Quad lo(s.R1), hi(s.R2);
        double area = 0;
        auto work = [&](TriPanel panel, double ratio, double shape, double upper, double lower, double flat) {
            const auto ar = panel.area();
            area += ar;
            int na = glOrder(std::max(ratio, shape), 4);
            const auto& ga = rule(na);
            const auto& gb = quadRule(na);
            struct RuleSpec {
                int n = 0, splits = 1;
            };
            auto spec = [&](double rel) {
                RuleSpec z;
                if (rel < 1e-30) return z;
                while (rel > 1.3) {
                    rel *= .5;
                    z.splits *= 2;
                    check(z.splits <= 4096, "radial gap unresolved");
                }
                z.n = glOrder(rel, 3);
                cost.add(std::uint64_t(na) * na * z.n * z.splits);
                return z;
            };
            const auto a = spec(upper), g = spec(lower), m = spec(vary ? flat : 0);
            for (int i = 0; i < na; i++) {
                Quad u(ga.x[i]), rest(1 - ga.x[i]), wa(ga.w[i] * (1 - ga.x[i]) * ar);
                for (std::size_t j = 0; j < gb.x.size(); j++) {
                    Quad v = rest * gb.x[j];
                    Quad s0 = Quad(panel.a.s) + u * Quad(panel.b.s - panel.a.s) + v * Quad(panel.c.s - panel.a.s);
                    Quad t0 = Quad(panel.a.t) + u * Quad(panel.b.t - panel.a.t) + v * Quad(panel.c.t - panel.a.t);
                    V4 dir, q;
                    for (int k = 0; k < 3; k++) dir[k] = p.a[k] + s0 * p.b[k] + t0 * p.c[k];
                    const Quad inv = Dot(dir, dir).inverseRoot();
                    dir = times(dir, inv);
                    const Quad weight = wa * gb.w[j] * p.det * inv * inv * inv;
                    for (int k = 0; k < C; k++) q[k] = p.value[0][k] + s0 * p.value[1][k] + t0 * p.value[2][k];
                    const Quad bottom = p.lo[0] + s0 * p.lo[1] + t0 * p.lo[2];
                    const Quad h = p.th[0] + s0 * p.th[1] + t0 * p.th[2];
                    auto apply = [&](RuleSpec z, const Quad& first, const Quad& span, const V4& density) {
                        if (!z.n) return;
                        const auto& gr = rule(z.n);
                        const Quad diff = span * Quad(1. / z.splits);
                        V4 base;
                        for (int k = 0; k < C; k++) base[k] = density[k] * diff * weight;
                        for (int m = 0; m < z.splits; m++) {
                            Quad start = first + diff * Quad(double(m));
                            for (int l = 0; l < z.n; l++) {
                                const Quad at = start + diff * Quad(gr.x[l]);
                                const auto fac = at * at * Quad(gr.w[l]);
                                V4 mass;
                                for (int k = 0; k < C; k++) mass[k] = base[k] * fac;
                                direct.node(delta(times(dir, at), x), mass);
                            }
                        }
                    };
                    // q*(int_hi^b + int_a^lo) + (q-qf)*int_lo^hi
                    apply(a, hi, bottom + h - hi, q);
                    apply(g, bottom, lo - bottom, q);
                    if (vary) apply(m, lo, hi - lo, delta(q, frozen));
                }
            }
        };
        visit(t, s, {{0, 0}, {1, 0}, {0, 1}}, b, 0, work);
        check(area == 1, "P1 parent area mismatch");
    }
    direct.finish();
}
struct Site {
    Vec point;
    std::array<Vec, 3> axes;
    Selection cap;
    Values target;
    Wide field{};
    FastDiagnostics diagnostic;
};
struct Tile {
    std::vector<Site*> sites;
    std::vector<Vec> points;
    Vec center{};
    double radius = 0;
    Values budget;
    Tile(std::vector<Site>& grid, int stride, int row, int col, int h, int w, bool fixed = false) {
        budget.fill(std::numeric_limits<double>::max());
        for (int j = col; j < col + w; j++)
            for (int i = row; i < row + h; i++) {
                auto& v = grid[j * stride + i];
                sites.push_back(&v);
                points.push_back(v.point);
                center = Add(center, Scale(v.point, 1. / (h * w)));
                for (int k = 0; k < 60; k++) budget[k] = std::min(budget[k], .25 * v.target[k]);
            }
        if (fixed || (h % 2 && w % 2) || Norm(center) < .5 * Norm(points.front()))
            center = points[points.size() / 2];
        for (auto& v : points) radius = std::max(radius, Norm(Subtract(center, v)));
        if (radius) radius = radius * (1 + 3.e-14) + 1.e-15;
    }
};
using Layers = std::map<int, Layer>;
struct FrozenMesh {
    std::map<int, Triangle> faces;
    const Triangle& GetTriangle(int id) const { return faces.at(id); }
};

template <int C>
struct Solver {
    const IndexedSource& src;
    const Options& settings;
    int faces, height;
    std::vector<Site>& grid;
    int order;
    bool coarse;
    Solver(const IndexedSource& s, const Options& o, int nf, int h, std::vector<Site>& g)
        : src(s), settings(o), faces(nf), height(h), grid(g), order(o.DerivativeOrder),
          coarse(nf <= 2 * 180 * 360) {}

    template <class Mesh>
    void expand(const Mesh& mesh, Layers& groups, const Tile& tile, int levels,
                const OuterTeam* team = nullptr) const {
        if (groups.empty()) return;
        auto spare = settings.MaxNodes;
        for (auto* v : tile.sites) spare = std::min(spare, settings.MaxNodes - v->diagnostic.KernelNodes);
        const auto size = tile.sites.size();
        const auto max = std::numeric_limits<std::uint64_t>::max();
        Cost cost{spare > max / size ? max : spare * size};
        std::vector<Wide> value(size);
        for (auto& item : groups) {
            auto& g = item.second;
            chooseDegree(g, tile.budget, C, order, tile.radius, .15 / (levels * groups.size()));
            Expansion e(g.p, C, g.lower);
            if constexpr (std::is_same<Mesh, IndexedSource>::value) {
                if (!coarse && item.first >= (C == 1 ? -3 : -2))
                    normalized<C>(mesh, g, tile.center, e, cost, team);
                else {
                    VectorCoefficients<C> sink(e);
                    build4<C>(mesh, g.ids, tile.center, 0, cost, sink);
                }
            } else {
                VectorCoefficients<C> sink(e);
                build4<C>(mesh, g.ids, tile.center, 2, cost, sink);
            }
            e.finish();
            e.eval(tile.points, tile.center, order, value);
        }
        for (std::size_t i = 0; i < size; i++) {
            auto& v = *tile.sites[i];
            v.diagnostic.KernelNodes += cost.nodes / size + (i < cost.nodes % size);
            for (int k = 0; k < 20 * C; k++) v.field[k] += value[i][k];
        }
    }

    void core(Site& site, const FrozenFaces& list) const {
        auto& d = site.diagnostic;
        AnalyticalNear sum(TSP::detail::convert(site.point), settings, C, Components(order));
        for (const auto& entry : list) d.AnalyticalEvaluations += sum.Add(src.Vertices(entry.first), entry.second);
        d.AnalyticalTriangles = list.size();
        site.field = sum.Evaluate(d.AnalyticalEdges);
    }

    void continuous(Site& site) const {
        Bounds origin(site.point);
        FrozenFaces center;
        std::vector<int> ring;
        auto away = [](const FaceBox& b) { return b.D > std::max(b.span, .5 * b.depth); };
        if (coarse)
            center = site.cap.faces;
        else
            for (const auto& entry : site.cap.faces) {
                auto t = src.GetTriangle(entry.first);
                const auto real = box(t, origin);
                t.value.fill(entry.second);
                if (entry.first != site.cap.containing && away(real) && away(box(t, origin)))
                    ring.push_back(entry.first);
                else
                    center.push_back(entry);
            }
        check(!center.empty(), "missing analytical core");
        core(site, center);
        Cost cost{settings.MaxNodes};
        if (!ring.empty()) {
            VolumeSum<C> total(site.field, order);
            build4<C>(src, ring, site.point, 3, cost, total);
        }
        if (site.cap.varying) correction<C>(src, site.point, center, order, cost, site.field);
        site.diagnostic.KernelNodes = cost.nodes;
    }

    void frozen(const Tile& tile) const {
        FrozenMesh shared;
        Layers groups;
        const Bounds origin(tile.center);
        if (!coarse && tile.sites.size() > 1)
            for (const auto& [id, state] : tile.sites.front()->cap.faces) {
                bool same = true;
                for (const auto* v : tile.sites) {
                    const auto& list = v->cap.faces;
                    auto it = std::lower_bound(list.begin(), list.end(), id,
                                               [](const auto& entry, int i) { return entry.first < i; });
                    if (it == list.end() || it->first != id || id == v->cap.containing ||
                        it->second.R1 != state.R1 || it->second.R2 != state.R2 || it->second.q != state.q) {
                        same = false;
                        break;
                    }
                }
                if (!same) continue;
                auto t = src.GetTriangle(id);
                t.value.fill(state);
                const auto b = box(t, origin);
                if (b.D <= 4.3 * tile.radius) continue;
                shared.faces.emplace(id, t);
                groups[std::ilogb(b.D / origin.radius)].append(id, b);
            }
        for (auto* v : tile.sites) {
            v->diagnostic.NearApproximation = v->cap.varying;
            FrozenFaces rest;
            for (const auto& entry : v->cap.faces)
                if (!shared.faces.count(entry.first)) rest.push_back(entry);
            check(rest.size() + shared.faces.size() == v->cap.faces.size(), "MMSI shared near face mismatch");
            core(*v, rest);
        }
        expand(shared, groups, tile, 1);
    }

#ifdef TSP_MPI
    // A shared outer expansion must exclude the P1 caps of all ranks.
    bool outer(MPI_Comm team, int width, std::vector<int>& rest) const {
        using tsp_detail::MPICheck;
        int rank, count;
        MPICheck(MPI_Comm_rank(team, &rank), "outer team rank");
        MPICheck(MPI_Comm_size(team, &count), "outer team size");
        if (count < 2) return false;
        Tile tile(grid, height, 0, 0, height, width);
        struct Envelope {
            Vec center;
            double radius, nearBound;
            Values budget;
        };
        Envelope here{tile.center, tile.radius, 0, tile.budget};
        // One upper vertex per cap face bounds its minimum distance from above.
        for (const auto* v : tile.sites)
            for (const auto& entry : v->cap.faces) {
                const auto t = src.GetTriangle(entry.first);
                const auto u = Scale(t.vertex[0], t.value[0].R2);
                here.nearBound = std::max(here.nearBound, Norm(Subtract(tile.center, u)));
            }
        std::vector<Envelope> all(count);
        MPICheck(MPI_Allgather(&here, sizeof(here), MPI_BYTE, all.data(), sizeof(here), MPI_BYTE, team), "outer bounds");
        tile.center = {};
        tile.radius = 0;
        for (const auto& a : all) tile.center = Add(tile.center, Scale(a.center, 1. / count));
        const double cutoff = .25 * Norm(tile.center);
        for (const auto& a : all) {
            const double shift = Norm(Subtract(tile.center, a.center));
            if (shift + a.nearBound >= cutoff * (1 - 1e-12)) return false;
            tile.radius = std::max(tile.radius, shift + a.radius);
            for (int k = 0; k < 60; k++) tile.budget[k] = std::min(tile.budget[k], a.budget[k]);
        }
        tile.radius = tile.radius * (1 + 3e-14) + 1e-15;
        if (12 * tile.radius >= cutoff) return false;
        const Bounds origin(tile.center);
        Layers groups;
        for (int id = 0; id < faces;) {
            const int n = std::min(faces - id, 65536), end = id + n;
            for (; id < end; id++) {
                const auto b = box(src.GetTriangle(id), origin);
                if (b.D < cutoff)
                    rest.push_back(id);
                else
                    groups[std::ilogb(b.D / origin.radius)].append(id, b);
            }
        }
        const OuterTeam pool{team, rank, count};
        expand(src, groups, tile, 3, &pool);
        return true;
    }
#endif
    void distant(int row, int col, int h, int w, int levels, const std::vector<int>* parent = nullptr) const {
        const Tile tile(grid, height, row, col, h, w);
        const Bounds origin(tile.center);
        const bool leaf = coarse || std::max(h, w) <= 6;
        std::vector<int> required, left;
        for (auto* v : tile.sites)
            for (const auto& entry : v->cap.faces) required.push_back(entry.first);
        std::sort(required.begin(), required.end());
        required.erase(std::unique(required.begin(), required.end()), required.end());
        Layers groups;
        std::size_t next = 0;
        auto classify = [&](int id) {
            if (next < required.size() && id == required[next]) {
                ++next;
                left.push_back(id);
                return;
            }
            const auto b = box(src.GetTriangle(id), origin);
            if (b.D <= (leaf ? 4.3 : 12.) * tile.radius)
                left.push_back(id);
            else
                groups[std::ilogb(b.D / origin.radius)].append(id, b);
        };
        if (parent)
            for (int id : *parent) classify(id);
        else
            for (int id = 0; id < faces;) {
                const int n = std::min(faces - id, 65536), end = id + n;
                while (id < end) classify(id++);
            }
        check(next == required.size(), "MMSI missing near face in subblock");
        expand(src, groups, tile, levels);
        groups.clear();
        if (!leaf) {
            const int a = h / 2, b = w / 2;
            for (int j = 0; j < 2; j++)
                for (int i = 0; i < 2; i++) {
                    const int rows = i ? h - a : a, cols = j ? w - b : b;
                    if (rows && cols) distant(row + i * a, col + j * b, rows, cols, levels, &left);
                }
            return;
        }
        for (auto* v : tile.sites) {
            const auto& cap = v->cap.faces;
            std::vector<int> band;
            std::size_t k = 0;
            for (int id : left) {
                if (k < cap.size() && id == cap[k].first)
                    ++k;
                else
                    band.push_back(id);
            }
            check(k == cap.size(), "MMSI incomplete compensation band");
            if (band.empty()) continue;
            Cost cost{settings.MaxNodes - v->diagnostic.KernelNodes};
            if (coarse) {
                RayIntegral<C> rays(v->point, order);
                const Bounds at(v->point);
                for (int id : band) {
                    const auto t = src.GetTriangle(id);
                    int n = orders(box(t, at), 0).first;
                    cost.add(n * n);
                    Parent<D, C>(t).rays(rule(n), [&](const auto&... args) { rays(args...); });
                }
                rays.append(v->field);
            } else {
                VolumeSum<C> sum(v->field, order);
                build4<C>(src, band, v->point, 1, cost, sum);
            }
            v->diagnostic.KernelNodes += cost.nodes;
        }
    }

    void run(Method method, int group) const {
        const int width = int(grid.size()) / height;
#ifdef TSP_MPI
        MPI_Comm team = MPI_COMM_NULL;
        if (group >= 0) {
            int rank;
            tsp_detail::MPICheck(MPI_Comm_rank(MPI_COMM_WORLD, &rank), "outer rank");
            tsp_detail::MPICheck(MPI_Comm_split(MPI_COMM_WORLD, group, rank, &team), "outer teams");
        }
#else
        (void)group;
#endif
        const tsp_math::JetScope scope((std::uint32_t(1) << Components(order)) - 1);
        if (method == Method::P1)
            for (auto& v : grid) {
                continuous(v);
            }
        else
            for (int j = 0; j < width; j += 3)
                for (int i = 0; i < height; i += 3)
                    frozen(Tile(grid, height, i, j, std::min(3, height - i), std::min(3, width - j), true));
        for (auto& site : grid) site.diagnostic.NearNodes = site.diagnostic.KernelNodes;
#ifdef TSP_MPI
        if (team != MPI_COMM_NULL) {
            std::vector<int> rest;
            const bool shared = outer(team, width, rest);
            tsp_detail::MPICheck(MPI_Comm_free(&team), "release outer team");
            if (shared) {
                distant(0, 0, height, width, 3, &rest);
                return;
            }
        }
#endif
        distant(0, 0, height, width, !coarse && std::max(height, width) > 6 ? 2 : 1);
    }
};

inline Gravity rotateLate(const Wide& field, const std::array<XYZ<D>, 3>& basis,
                          double length, int order, int channels) {
    std::array<D, 20> tensor{};
    const int n = Components(order - (channels == 3));
    for (int k = 0; k < n; k++) {
        if (channels == 1)
            tensor[k] = field[k] * std::pow(length, 2 - Degree(k));
        else {
            for (int f = 0; f < 3; f++) {
                int a[3] = {Axes[k][0], Axes[k][1], Axes[k][2]};
                ++a[f];
                tensor[k] += field[20 * f + Component(a[0], a[1], a[2])];
            }
            tensor[k] *= std::pow(length, 1 - Degree(k));
        }
    }
    const auto z = Rotate(tensor, basis, n);
    Gravity out{};
    for (int k = 0; k < n; k++) out[k] = scalar(z[GravityOrder[k]]);
    return out;
}
}
namespace TSP_MMSI {
inline std::vector<LocalField> FastShellIntegrator::LocalBlock(const std::vector<Observation>& points, int height,
                                                               Method method, int group) const {
    using namespace detail;
    if (height < 1 || height > 12 || points.empty() || points.size() % height || points.size() / height > 12)
        throw std::invalid_argument("MMSI blocks require 1 to 12 rows and columns");
    const auto& source = *source_;
    const auto& info = source.info_;
    const int order = info.options.DerivativeOrder;
    if (info.fields == 3 && order < 1) throw std::invalid_argument("magnetics requires first derivatives");
    auto local = [&](const Values& v, const std::array<Vec, 3>& axes) {
        Gravity result{};
        if (info.fields == 1) {
            Gravity tensor{};
            std::copy_n(v.begin(), 20, tensor.begin());
            const auto rotated = Rotate(tensor, axes, Components(order));
            for (int k = 0; k < Components(order); k++) result[k] = rotated[GravityOrder[k]];
        } else {
            const auto rotated = Rotate(Contract(v, order), axes, Components(order - 1));
            std::copy(rotated.begin(), rotated.end(), result.begin());
        }
        return result;
    };
    method = EffectiveMethod(method);
    std::vector<LocalField> out(points.size());
    std::vector<block::Site> sites;
    if (method != Method::Classic) sites.reserve(points.size());
    for (std::size_t i = 0; i < points.size(); i++) {
        const auto& p = points[i];
        if (!(p.radius > 0) || !std::isfinite(p.radius) || !std::isfinite(p.latitude) ||
            !std::isfinite(p.longitude))
            throw std::invalid_argument("invalid MMSI observation");
        if (info.constant) {
            const auto axes = TSP::detail::local_axes(p.latitude, p.longitude);
            const tsp_math::Real radius = tsp_math::Real(p.radius) / tsp_math::Real(info.length);
            const auto point = TSP::detail::rscale(axes[2], radius);
            const auto field = Integrate(point, radius, out[i].diagnostic);
            std::array<std::array<dd_real, 3>, 3> basis;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) basis[a][b] = axes[a][b].value;
            out[i].values = block::rotateLate(field, basis, info.length, order, info.fields);
            continue;
        }
        const auto axes = LocalAxes(p.latitude, p.longitude);
        const auto physical = Scale(axes[2], p.radius);
        if (method == Method::Classic) {
            out[i].values = local(Fields(physical, &out[i].diagnostic), axes);
            continue;
        }
        sites.emplace_back();
        auto& v = sites.back();
        v.axes = axes;
        v.point = Scale(physical, 1 / info.length);
        const auto wp = TSP::detail::convert(v.point);
        const auto wr = TSP::detail::rnorm(wp);
        if (!(wr.value > 0)) throw std::invalid_argument("noncentral observation required");
        const auto wn = TSP::detail::runit(wp);
        Vec n;
        for (int k = 0; k < 3; ++k) n[k] = static_cast<double>(wn[k]);
        v.cap = Select(n, wr.value);
        if (!v.cap.exterior)
            throw std::domain_error("shared and p1 require exterior observations above the upper surface");
        v.target = source.Target(v.point);
    }
    if (method != Method::Classic) {
        if (info.fields == 1)
            block::Solver<1>(source, info.options, int(info.faces), height, sites).run(method, group);
        else
            block::Solver<3>(source, info.options, int(info.faces), height, sites).run(method, group);
        for (std::size_t i = 0; i < sites.size(); i++) {
            const auto& v = sites[i];
            out[i].diagnostic = v.diagnostic;
            out[i].diagnostic.SelectedTriangles = v.cap.faces.size();
            out[i].diagnostic.ErrorRatio = std::numeric_limits<double>::quiet_NaN();
            if (method == Method::P1) {
                std::array<std::array<dd_real, 3>, 3> basis;
                for (int a = 0; a < 3; ++a) basis[a] = block::lifted<dd_real>(v.axes[a]);
                out[i].values = block::rotateLate(v.field, basis, info.length, order, info.fields);
            } else {
                Values raw{};
                for (int f = 0; f < info.fields; f++)
                    for (int k = 0; k < Components(order); k++)
                        raw[20 * f + k] = ::to_double(v.field[20 * f + k] * std::pow(info.length, 2 - Degree(k)));
                out[i].values = local(raw, v.axes);
            }
        }
    }
    for (const auto& v : out)
        for (double x : v.values)
            if (!std::isfinite(x)) throw std::runtime_error("nonfinite local MMSI result");
    return out;
}
}

namespace TSP_MMSI::work_detail {
template <class At>
class BlockPlan {
    At at;
    struct Tile {
        int offset, height, group;
    };
    std::vector<Tile> tiles;
    std::vector<int> order;
    int first = 0, last = 0;
    bool distributed;
    int offset(int tile) const { return tiles.empty() ? tile : tiles[tile].offset; }
    int index(int i) const { return order.empty() ? i : order[i]; }

    int stride(int n) const {
        if (n < 2) return n;
        const auto start = at(0);
        const bool latitudeFirst = at(1).longitude == start.longitude;
        auto inner = [&](int i) { return latitudeFirst ? at(i).latitude : at(i).longitude; };
        auto outer = [&](int i) { return latitudeFirst ? at(i).longitude : at(i).latitude; };
        int h = 1;
        while (h < n && outer(h) == outer(0)) ++h;
        if (n % h) return n;
        for (int i = h; i < n; i++)
            if (inner(i) != inner(i % h) || outer(i) != outer(i - i % h)) return n;
        return h;
    }
    void partition(int count, int workers, bool pool) {
        const int rows = stride(count), cols = count / rows;
        // Fit one tile per worker without introducing a third level of subtiles.
        const int mx = (rows - 1) / 12 + 1, my = (cols - 1) / 12 + 1;
        const int nx = (rows - 1) / 11 + 1, ny = (cols - 1) / 11 + 1;
        const bool fit = method == Method::P1 && workers > 1 && mx * my <= workers &&
                         workers <= std::min(nx * ny, rows * my);
        const int nc = fit ? my : ny, extra = fit ? workers - mx * nc : 0;
        const int wide = cols % nc;
        order.reserve(count);
        auto boundary = [](int i, int n, int parts) { return int(std::int64_t(i) * n / parts); };
        auto extras = [&](int j) {
            if (!wide || extra > wide * (rows - mx)) return boundary(j, extra, nc);
            return boundary(boundary(j, cols, nc) - j * (cols / nc), extra, wide);
        };
        for (int j = 0; j < nc; j++) {
            const int c = boundary(j, cols, nc), d = boundary(j + 1, cols, nc);
            const int nr = fit ? mx + extras(j + 1) - extras(j) : nx;
            const int teams = (nr + 3) / 4;
            for (int i = 0; i < nr; i++) {
                const int a = boundary(i, rows, nr), b = boundary(i + 1, rows, nr);
                const int group = fit && pool ? j * rows + boundary(i, teams, nr) : -1;
                tiles.push_back({int(order.size()), b - a, group});
                for (int col = c; col < d; col++)
                    for (int row = a; row < b; row++) order.push_back(col * rows + row);
            }
        }
        tiles.push_back({count, 0, -1});
    }

public:
    Method method;
    int begin, end, rounds;
    BlockPlan(const FastShellIntegrator& engine, int n, At get, int rank, int ranks, bool mpi)
        : at(get), distributed(mpi), method(engine.EffectiveMethod(RequestedMethod(mpi))) {
        if (method != Method::Classic && n)
            partition(n, mpi ? ranks : 1, engine.FaceCount() > 2 * 180 * 360);
        const int tasks = tiles.empty() ? n : int(tiles.size()) - 1;
        last = tasks;
#ifdef TSP_MPI
        if (mpi) {
            const auto owned = tsp_detail::OwnedRange(tasks, rank, ranks);
            first = owned.first;
            last = owned.second;
        }
#else
        (void)rank;
#endif
        begin = offset(first);
        end = offset(last);
        rounds = tasks / ranks + (tasks % ranks != 0);
    }
    bool cooperative() const { return !tiles.empty() && tiles.front().group >= 0; }
    const int* indices() const { return order.empty() ? nullptr : order.data(); }
    int slot(int pos) const { return distributed ? pos - begin : index(pos); }
    std::vector<LocalField> evaluate(const FastShellIntegrator& engine, int round, int& pos) const {
        if (round >= last - first) return {};
        const int tile = first + round;
        pos = offset(tile);
        const int stop = offset(tile + 1);
        std::vector<Observation> points;
        points.reserve(stop - pos);
        for (int i = pos; i < stop; i++) points.push_back(at(index(i)));
        if (tiles.empty()) return engine.LocalBlock(points, 1, method);
        return engine.LocalBlock(points, tiles[tile].height, method, tiles[tile].group);
    }
};
}


namespace TSP_MMSI {
inline void ValidateTriangularMesh(const Model&model) {
    std::vector<std::uint64_t>edges;if(model.FullSphere)edges.reserve(3*model.faces.size());
    for(const auto&face:model.faces) {
        for(int id:face)if(id<0||std::size_t(id)>=model.vertices.size())throw std::invalid_argument("triangle index out of range");
        if(model.FullSphere)for(int i=0;i<3;++i){const auto edge=std::minmax(face[i],face[(i+1)%3]);
            edges.push_back((std::uint64_t(edge.first)<<32)|std::uint32_t(edge.second));}
    }
    std::sort(edges.begin(),edges.end());
    for(std::size_t i=0;i<edges.size();){std::size_t end=i+1;while(end<edges.size()&&edges[end]==edges[i])++end;
        if(end-i!=2)throw std::invalid_argument("full-sphere mesh has an open/nonmanifold edge");i=end;}
}
inline Model MakeTriangularModel(const std::vector<Vec>&vertices,const std::vector<std::array<int,3>>&faces,
                                  const std::vector<SourceValue>&values,int fields=1,bool fullSphere=true) {
    if(vertices.size()!=values.size())throw std::invalid_argument("model vertex count mismatch");
    if(fields!=1&&fields!=3)throw std::invalid_argument("source fields must be one or three");
    Model model;model.Fields=fields;model.FullSphere=fullSphere;
    model.vertices=vertices;model.faces=faces;model.data.resize(vertices.size()*(2+fields));
    for(std::size_t i=0;i<vertices.size();++i)model.SetState(i,values[i]);
    ValidateTriangularMesh(model);
    return model;
}
inline Model MakeGridModel(double Lons,double Lone,double Lats,double Late,double dLon,double dLat,
                           const double*R2,const double*R1,const std::array<const double*,3>&q,int fields=1) {
    using namespace detail;
    if(fields!=1&&fields!=3)throw std::invalid_argument("source fields must be one or three");
    if(!(dLon>0&&dLat>0)||!std::isfinite(dLon)||!std::isfinite(dLat))
        throw std::invalid_argument("invalid grid steps");
    const int nlon=static_cast<int>(std::llround((Lone-Lons)/dLon))+1;
    const int nlat=static_cast<int>(std::llround((Late-Lats)/dLat))+1;
    if(nlon<3||nlat<2||std::abs(nlon*dLon-360)>1e-7||
       std::abs(Lats-dLat/2+90)>1e-7||std::abs(Late+dLat/2-90)>1e-7)
        throw std::invalid_argument("legacy adapter requires a global cell-centred geographic grid");
    if(!R1||!R2||!q[0]||(fields==3&&(!q[1]||!q[2])))throw std::invalid_argument("null source array");
    std::vector<Vec>vertices;std::vector<SourceValue>values;std::vector<std::array<int,3>>faces;
    vertices.reserve(nlon*nlat+2);values.reserve(nlon*nlat+2);
    for(int i=0;i<nlat;++i)for(int j=0;j<nlon;++j) {
        const int old=j*nlat+i;const double lat=Lats+i*dLat,lon=Lons+j*dLon;
        SourceValue value{R1[old],R2[old],{}};
        if(fields==1)value.q[0]=q[0][old];
        else {const auto axes=LocalAxes(lat,lon);for(int a=0;a<3;++a)for(int b=0;b<3;++b)value.q[b]+=q[a][old]*axes[a][b];}
        vertices.push_back(Direction(lat,lon));values.push_back(value);
    }
    for(int i=0;i<nlat-1;++i)for(int j=0;j<nlon;++j) {
        const int a=i*nlon+j,b=i*nlon+(j+1)%nlon,c=(i+1)*nlon+j,d=(i+1)*nlon+(j+1)%nlon;
        faces.push_back({a,b,d});faces.push_back({a,d,c});
    }
    for(int pole=0;pole<2;++pole) {
        const int row=pole?nlat-1:0;SourceValue average=values[row*nlon];const auto first=average;
        for(int j=1;j<nlon;++j) {
            const auto&v=values[row*nlon+j];average.R1+=(v.R1-first.R1)/nlon;average.R2+=(v.R2-first.R2)/nlon;
            for(int k=0;k<fields;++k)average.q[k]+=(v.q[k]-first.q[k])/nlon;
        }
        const int at=static_cast<int>(vertices.size());vertices.push_back({0,0,pole?1.0:-1.0});values.push_back(average);
        for(int j=0;j<nlon;++j)faces.push_back({at,row*nlon+j,row*nlon+(j+1)%nlon});
    }
    return MakeTriangularModel(vertices,faces,values,fields);
}
}
namespace TSP_MMSI { namespace work_detail {using Integrator=FastShellIntegrator;}}
#include <atomic>
#include <exception>
#include <mutex>
#include <memory>
#include <cstdio>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef TSP_MPI
#include <mpi.h>
#endif

namespace TSP_MMSI { namespace work_detail {
using Settings=Integrator::Settings;
inline void CheckFailure(std::exception_ptr failure,int mode) {
#ifdef TSP_MPI
    if(mode==2) {
        std::uint64_t failed=failure?1:0;tsp_detail::RankSum(&failed,1);
        if(failed&&!failure)throw std::runtime_error("another MPI rank failed");
    }
#else
    (void)mode;
#endif
    if(failure)std::rethrow_exception(failure);
}
inline void Broadcast(void*data,std::size_t bytes) {
#ifdef TSP_MPI
    auto*p=static_cast<char*>(data);
    while(bytes){const int count=static_cast<int>(std::min<std::size_t>(bytes,1u<<28));
        MPI_Bcast(p,count,MPI_BYTE,0,MPI_COMM_WORLD);p+=count;bytes-=count;}
#else
    (void)data;(void)bytes;
#endif
}
inline int Run(Model model,int n,const double*lat,const double*lon,const double*radius,
                const std::array<double*,20>&output,Settings settings,int mode,std::uint32_t outputMask=tsp_math::JET_FULL_MASK,bool*converged=nullptr) {
    int rank=0,ranks=1;
#ifdef TSP_MPI
    if(mode==2){MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&ranks);}
#else
    if(mode==2)throw std::runtime_error("compile with TSP_MPI");
#endif
    if(mode==2){Broadcast(&n,sizeof(n));Broadcast(&settings,sizeof(settings));Broadcast(&outputMask,sizeof(outputMask));}
    if(n<0)throw std::invalid_argument("negative observation count");
    int active_workers=1;
    std::vector<double>latitude(n),longitude(n),radii(n);
    std::exception_ptr failure;
    if(rank==0&&n) {
        try {
            if(!lat||!lon||!radius)throw std::invalid_argument("null observation array");
            if(!(outputMask&((1u<<(model.Fields==1?20:10))-1)))throw std::invalid_argument("empty output selection");
            for(int k=0;k<(model.Fields==1?20:10);++k)if((outputMask>>k&1u)&&!output[k])throw std::invalid_argument("null output array");
            std::copy_n(lat,n,latitude.begin());std::copy_n(lon,n,longitude.begin());std::copy_n(radius,n,radii.begin());
        }catch(...){failure=std::current_exception();}
    }
    CheckFailure(failure,mode);
    if(mode==2) {
        Broadcast(latitude.data(),n*sizeof(double));Broadcast(longitude.data(),n*sizeof(double));Broadcast(radii.data(),n*sizeof(double));

        int sourceFields=model.Fields;Broadcast(&sourceFields,sizeof(sourceFields));model.Fields=sourceFields;
    }
    const int fields=model.Fields==1?20:10;outputMask&=(1u<<fields)-1;
    std::mutex mutex;std::atomic<bool>failed{false};
    std::atomic<std::uint64_t>quadrature_unconverged{0},near_approximate{0};
    if(rank==0){std::printf("%s | PREPARE building source index...\n",fields==20?"MMSI-G":"MMSI-M");std::fflush(stdout);}
    std::unique_ptr<Integrator>prepared;
    try{
#ifdef TSP_MPI
        if(mode==2)prepared=Integrator::PrepareMPI(std::move(model),settings,MPI_COMM_WORLD);
        else
#endif
        prepared.reset(new Integrator(std::move(model),settings));
    }
    catch(...){failure=std::current_exception();}
    CheckFailure(failure,mode);
    if(rank==0)std::printf("%s | READY source_bytes=%llu (%.2f MiB) node_ranks=%d model_copies_per_node=1\n",
        fields==20?"MMSI-G":"MMSI-M",static_cast<unsigned long long>(prepared->SourceBytes()),prepared->SourceBytes()/1048576.,prepared->SharedRanks());
    const char*label=fields==20?"MMSI-G":"MMSI-M";
    const BlockPlan plan(*prepared,n,[&](int i){return Observation{latitude[i],longitude[i],radii[i]};},rank,ranks,mode==2);
    if(rank==0)std::printf("%s | METHOD %s\n",label,MethodName(plan.method));
    std::array<std::vector<double>,20>values;
    for(int k=0;k<fields;++k)if(outputMask>>k&1u)values[k].resize(plan.end-plan.begin);
    tsp_detail::Progress progress(label,n,mode==2,plan.rounds);
#ifdef _OPENMP
    #pragma omp parallel if(mode==1)
#endif
    {
#ifdef _OPENMP
        #pragma omp master
        active_workers=omp_get_num_threads();
        #pragma omp for schedule(static)
#endif
        for(int round=0;round<plan.rounds;++round) {
            int completed=0;
            if(!failed.load())try {
                int pos=0;
                const auto block=plan.evaluate(*prepared,round,pos);
                for(const auto&v:block){
                    const int j=plan.slot(pos++);
                    for(int k=0;k<fields;++k)if(outputMask>>k&1u)values[k][j]=v.values[k];
                    if(!v.diagnostic.QuadratureConverged)++quadrature_unconverged;
                    if(v.diagnostic.NearApproximation)++near_approximate;
                }
                completed=int(block.size());
            }catch(...){
#ifdef TSP_MPI
                // A failed rank cannot enter the global status check while its peers exchange coefficients.
                if (mode == 2 && plan.cooperative()) {
                    try { throw; }
                    catch (const std::exception& e) { std::fprintf(stderr, "%s | Rank %d: %s\n", label, rank, e.what()); }
                    catch (...) { std::fprintf(stderr, "%s | Rank %d: block evaluation failed\n", label, rank); }
                    std::fflush(stderr);
                    MPI_Abort(MPI_COMM_WORLD, 1);
                }
#endif
                std::lock_guard<std::mutex>guard(mutex);
                if(!failure)failure=std::current_exception();
                failed.store(true);
            }
            progress.Step(completed);
        }
    }
    progress.Finish();
    if(rank==0)tsp_detail::Stage(fields==20?"MMSI-G":"MMSI-M","SYNC","checking worker status...");
    CheckFailure(failure,mode);
    if(rank==0)tsp_detail::Stage(fields==20?"MMSI-G":"MMSI-M","CHECKS","reducing diagnostic counts...");
    std::uint64_t status[2]={quadrature_unconverged.load(),near_approximate.load()};
#ifdef TSP_MPI
    if(mode==2)tsp_detail::RankSum(status,2);
#endif
    if(converged)*converged=!status[0];
    if(rank==0){std::printf("%s | CHECKS near_approximate=%llu quadrature_unconverged=%llu observations=%d status=%s\n",
        fields==20?"MMSI-G":"MMSI-M",static_cast<unsigned long long>(status[1]),static_cast<unsigned long long>(status[0]),n,n?QuadratureStatus(plan.method,status[0]):"EMPTY");std::fflush(stdout);}
    if(mode==2) {
#ifdef TSP_MPI
        tsp_detail::IndexedGather gather(n,plan.begin,plan.end,label,plan.indices());
        int selected=0;for(int k=0;k<fields;++k)selected+=int(outputMask>>k&1u);
        int component=0;for(int k=0;k<fields;++k)if(outputMask>>k&1u)gather.Collect(values[k],output[k],++component,selected);
#endif
    } else for(int k=0;k<fields;++k)if(outputMask>>k&1u) {
        std::copy(values[k].begin(),values[k].end(),output[k]);
    }
    if(rank==0)tsp_detail::Stage(fields==20?"MMSI-G":"MMSI-M","RELEASE","releasing source storage...");
    prepared.reset();
    if(rank==0)tsp_detail::Stage(fields==20?"MMSI-G":"MMSI-M","RELEASE","source storage released");
    return active_workers;
}
inline void Legacy(double Lons,double Lone,double Lats,double Late,double dLon,double dLat,
                   const double*R2,const double*R1,std::array<const double*,3>q,int fields,int n,
                   const double*lat,const double*lon,const double*r,double absTol,double relTol,
                   const std::array<double*,20>&out,Settings options,int mode) {
    int rank=0;
#ifdef TSP_MPI
    if(mode==2)MPI_Comm_rank(MPI_COMM_WORLD,&rank);
#endif
    double header[8]={Lons,Lone,Lats,Late,dLon,dLat,absTol,relTol};
    if(mode==2)Broadcast(header,sizeof(header));
    options.AbsoluteTolerance=header[6];options.RelativeTolerance=header[7];
    Model model;std::exception_ptr failure;
    if(rank==0)try{model=MakeGridModel(header[0],header[1],header[2],header[3],header[4],header[5],R2,R1,q,fields);}
        catch(...){failure=std::current_exception();}
    CheckFailure(failure,mode);
    Run(std::move(model),n,lat,lon,r,out,options,mode);
}
}}

#define TSP_MMSI_MASS_ARGS \
    double Lons,double Lone,double Lats,double Late,double dLon,double dLat,const double*R2,const double*R1,const double*rho, \
    int NumPoint,const double*Latitude,const double*Longitude,const double*Radius,double AbsTol,double RelTol, \
    double*V,double*Vx,double*Vy,double*Vz,double*Vxx,double*Vxy,double*Vyy,double*Vzx,double*Vzy,double*Vzz, \
    double*Vxxx,double*Vxxy,double*Vxxz,double*Vxyz,double*Vyyx,double*Vyyy,double*Vyyz,double*Vzzx,double*Vzzy,double*Vzzz, \
    const TSP_MMSI::work_detail::Settings& options={}
#define TSP_MMSI_MAG_ARGS \
    double Lons,double Lone,double Lats,double Late,double dLon,double dLat,const double*R2,const double*R1, \
    const double*Mx,const double*My,const double*Mz,int NumPoint,const double*Latitude,const double*Longitude,const double*Radius, \
    double AbsTol,double RelTol,double*V,double*Vx,double*Vy,double*Vz,double*Vxx,double*Vxy,double*Vyy,double*Vzx,double*Vzy,double*Vzz, \
    const TSP_MMSI::work_detail::Settings& options={}
#define TSP_MMSI_MASS(NAME,MODE) inline void NAME(TSP_MMSI_MASS_ARGS) { \
    TSP_MMSI::work_detail::Legacy(Lons,Lone,Lats,Late,dLon,dLat,R2,R1,{rho,nullptr,nullptr},1,NumPoint,Latitude,Longitude,Radius,AbsTol,RelTol, \
        {V,Vx,Vy,Vz,Vxx,Vxy,Vyy,Vzx,Vzy,Vzz,Vxxx,Vxxy,Vxxz,Vxyz,Vyyx,Vyyy,Vyyz,Vzzx,Vzzy,Vzzz},options,MODE);}
#define TSP_MMSI_MAG(NAME,MODE) inline void NAME(TSP_MMSI_MAG_ARGS) { \
    TSP_MMSI::work_detail::Legacy(Lons,Lone,Lats,Late,dLon,dLat,R2,R1,{Mx,My,Mz},3,NumPoint,Latitude,Longitude,Radius,AbsTol,RelTol, \
        {V,Vx,Vy,Vz,Vxx,Vxy,Vyy,Vzx,Vzy,Vzz},options,MODE);}
namespace TSP {
TSP_MMSI_MASS(MassShellIntegration,0)
TSP_MMSI_MASS(MassShellIntegrationOpenMP,1)
TSP_MMSI_MAG(MagnetizationShellIntegration,0)
TSP_MMSI_MAG(MagnetizationShellIntegrationOpenMP,1)
#ifdef TSP_MPI
TSP_MMSI_MASS(MassShellIntegrationMPI,2)
TSP_MMSI_MAG(MagnetizationShellIntegrationMPI,2)
#endif
}
#undef TSP_MMSI_MASS
#undef TSP_MMSI_MAG
#undef TSP_MMSI_MASS_ARGS
#undef TSP_MMSI_MAG_ARGS
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <string>
#include <chrono>

namespace TSP_MMSI { namespace work_detail {
struct Input {
    Model model;
    Settings options;
    int points=0;
    std::array<std::vector<double>,3>coordinates;
    template<class T> static void Read(std::ifstream&in,T*values,std::size_t n) {
        if(n>static_cast<std::size_t>(std::numeric_limits<std::streamsize>::max())/sizeof(T))
            throw std::runtime_error("parameter count overflow");
        in.read(reinterpret_cast<char*>(values),static_cast<std::streamsize>(n*sizeof(T)));
        if(!in)throw std::runtime_error("truncated parameter file");
    }
    explicit Input(bool magnetic) {
        model.Fields=magnetic?3:1;
        std::ifstream in(magnetic?"MSIM.ForPar":"MSIG.ForPar",std::ios::binary);
        if(!in)throw std::runtime_error("cannot open shell parameter file");
        char magic[8];Read(in,magic,8);
        if(std::string(magic,7)=="TSPMSI1") {
            double tol[2];std::int32_t header[4];Read(in,tol,2);Read(in,header,4);
            options.AbsoluteTolerance=tol[0];options.RelativeTolerance=tol[1];
            const int nv=header[0],nf=header[1],fields=header[2];
            if(header[3]!=0)throw std::runtime_error("MMSI requires radial power zero");
            if(nv<4||nf<4||fields!=(magnetic?3:1)||nv>100000000||nf>200000000)
                throw std::runtime_error("invalid native mesh dimensions");
            model.vertices.resize(nv);model.faces.resize(nf);model.data.resize(std::size_t(nv)*(2+fields));std::vector<double>array(nv);
            Read(in,model.vertices.data(),nv);
            Read(in,array.data(),nv);for(int i=0;i<nv;++i)model.data[std::size_t(i)*(2+fields)+1]=array[i];
            Read(in,array.data(),nv);for(int i=0;i<nv;++i)model.data[std::size_t(i)*(2+fields)]=array[i];
            for(int f=0;f<fields;++f){Read(in,array.data(),nv);for(int i=0;i<nv;++i)model.data[std::size_t(i)*(2+fields)+2+f]=array[i];}
            Read(in,model.faces.data(),nf);ValidateTriangularMesh(model);
        } else {
            in.seekg(0);double h[8];std::int32_t shape[2];Read(in,h,8);Read(in,shape,2);
            options.AbsoluteTolerance=h[0];options.RelativeTolerance=h[1];
            for(double value:h)if(!std::isfinite(value))throw std::runtime_error("nonfinite geographic header");
            if(h[6]<=0||h[7]<=0)throw std::runtime_error("invalid geographic grid steps");
            const std::int64_t count=std::int64_t(shape[0])*shape[1];
            if(shape[0]<3||shape[1]<2||count>100000000)throw std::runtime_error("invalid geographic grid dimensions");
            const int nlon=static_cast<int>(std::llround((h[3]-h[2])/h[6]))+1;
            const int nlat=static_cast<int>(std::llround((h[5]-h[4])/h[7]))+1;
            if(nlon!=shape[0]||nlat!=shape[1])throw std::runtime_error("geographic dimensions disagree with grid steps");
            std::vector<double>r2(count),r1(count);Read(in,r2.data(),count);Read(in,r1.data(),count);
            std::array<std::vector<double>,3>q;std::array<const double*,3>ptr{};
            for(int f=0;f<model.Fields;++f){q[f].resize(count);Read(in,q[f].data(),count);ptr[f]=q[f].data();}
            model=MakeGridModel(h[2],h[3],h[4],h[5],h[6],h[7],r2.data(),r1.data(),ptr,model.Fields);
        }
        Read(in,&points,1);if(points<0||points>100000000)throw std::runtime_error("invalid observation count");
        for(auto&c:coordinates){c.resize(points);Read(in,c.data(),points);}
        if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("extra bytes in parameter file");
    }
};
inline void ReportParameters(const Input&in,const Settings&settings,int kind,int mode,int ranks) {
    const auto&model=in.model;const bool magnetic=kind==1||kind==3;
    tsp_detail::ParameterReport report(magnetic?"MMSI-M":"MMSI-G",kind,mode,ranks);
    report.Line("Requested method","%s",MethodName(RequestedMethod()));
    report.Line("Input / output","%s -> %s",magnetic?"MSIM.ForPar":"MSIG.ForPar",magnetic?"ResultM.dat":"ResultG.dat");
    report.Line("Source mesh","vertices=%llu | triangles=%llu",static_cast<unsigned long long>(model.vertices.size()),static_cast<unsigned long long>(model.FaceCount()));
    report.Line("Observations","%d",in.points);
    report.Line("Length convention","consistent input units | native MATLAB files: m");
    const std::size_t stride=2+model.Fields,count=model.vertices.size();
    report.Range("Inner radius R1",model.data.data(),count,stride);
    report.Range("Outer radius R2",model.data.data()+1,count,stride);
    if(magnetic) {
        report.Line("Magnetization","global Cartesian components");
        for(int k=0;k<3;++k)report.Range(k==0?"Mx":k==1?"My":"Mz",model.data.data()+2+k,count,stride);
    }else report.Range("Density",model.data.data()+2,count,stride);
    report.Range("Longitude (deg)",in.coordinates[0].data(),in.points);
    report.Range("Latitude (deg)",in.coordinates[1].data(),in.points);
    report.Range("Observer radius",in.coordinates[2].data(),in.points);
    if(count&&in.points) {
        const double top=model.data[1];bool uniform=true;
        for(std::size_t k=1;k<count;++k)if(model.data[k*stride+1]!=top){uniform=false;break;}
        if(uniform){const auto bounds=std::minmax_element(in.coordinates[2].begin(),in.coordinates[2].end());
            report.Line("Height above top","%.12g .. %.12g (input units)",*bounds.first-top,*bounds.second-top);}
    }
    report.Line("Requested abs/rel","%.3e / %.3e",settings.AbsoluteTolerance,settings.RelativeTolerance);
    report.Line("Near angle (deg)","%s",std::getenv("TSP_MMSI_NEAR_DEGREES")?std::getenv("TSP_MMSI_NEAR_DEGREES"):"1");
    report.Line("Classic refinements","%llu",static_cast<unsigned long long>(Integrator::MaxRefinements));
    report.Line("Kernel node budget","%llu",static_cast<unsigned long long>(settings.MaxNodes));
    report.Line("Normalization","%s",magnetic?"no permeability factor applied":"G = 1; density included");
    report.End();
}
template<int Kind,int Mode> int Main(int argc,char**argv) {
    constexpr bool magnetic=Kind==1||Kind==3;constexpr int fields=magnetic?10:20;
    int rank=0,ranks=1;
#ifdef TSP_MPI
    if constexpr(Mode==2){MPI_Init(&argc,&argv);MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&ranks);
        tsp_detail::MPICheck(MPI_Comm_set_errhandler(MPI_COMM_WORLD,MPI_ERRORS_RETURN),"MPI error handler");}
#else
    (void)argc;(void)argv;
#endif
    int code=0;
    try {
        std::unique_ptr<Input>input;if(rank==0)input.reset(new Input(magnetic));
        int count=rank==0?input->points:0;
        Settings settings;if(rank==0)settings=input->options;
        if(rank==0) {
        settings.DerivativeOrder=Kind==2?1:Kind==3?2:3;
        if(const char*p=std::getenv("TSP_MMSI_MAX_NODES"))settings.MaxNodes=std::stoull(p);
        ReportParameters(*input,settings,Kind,Mode,ranks);

        }
        constexpr std::uint32_t outputMask=Kind==2?8u:Kind==3?14u:(1u<<fields)-1;
        std::array<std::vector<double>,20>values;std::array<double*,20>out{};
        if(rank==0)for(int k=0;k<fields;++k)if(outputMask>>k&1u){values[k].resize(count);out[k]=values[k].data();}
        Model model;if(rank==0)model=std::move(input->model);
        const auto start=std::chrono::steady_clock::now();
        bool converged=false;
        const int workers=Run(std::move(model),count,rank==0?input->coordinates[1].data():nullptr,
            rank==0?input->coordinates[0].data():nullptr,rank==0?input->coordinates[2].data():nullptr,out,settings,Mode,outputMask,&converged);
        if(!converged)code=2;
        const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        if(rank==0) {
            std::vector<double>empty;if constexpr(Kind==2||Kind==3)empty.assign(count,std::numeric_limits<double>::quiet_NaN());
            const char*name=magnetic?"ResultM.dat":"ResultG.dat";
            tsp_detail::Stage(magnetic?"MMSI-M":"MMSI-G","WRITE","writing result file...");
            std::ofstream result(name,std::ios::binary);
            result.write(reinterpret_cast<const char*>(&count),4);
            for(const auto&v:input->coordinates)result.write(reinterpret_cast<const char*>(v.data()),count*std::streamsize(8));
            for(int k=0;k<fields;++k)result.write(reinterpret_cast<const char*>(outputMask>>k&1u?values[k].data():empty.data()),count*std::streamsize(8));
            result.close();
            if(!result)throw std::runtime_error("cannot write shell result");
            std::printf("%s | DONE kind=%d mode=%d observations=%d threads=%d elapsed_seconds=%.9f output=%s\n",magnetic?"MMSI-M":"MMSI-G",Kind,Mode,count,workers,seconds,name);
        }
    }catch(const std::exception&e){std::fprintf(stderr,"Rank %d: %s\n",rank,e.what());code=1;
#ifdef TSP_MPI
        if constexpr(Mode==2)MPI_Abort(MPI_COMM_WORLD,1);
#endif
    }
#ifdef TSP_MPI
    if constexpr(Mode==2){
        if(rank==0)tsp_detail::Stage(magnetic?"MMSI-M":"MMSI-G","FINALIZE","closing MPI...");
        MPI_Finalize();
        if(rank==0)tsp_detail::Stage(magnetic?"MMSI-M":"MMSI-G","FINISHED","MPI closed; program exiting");
    }
#endif
    return code;
}
}}
#endif
