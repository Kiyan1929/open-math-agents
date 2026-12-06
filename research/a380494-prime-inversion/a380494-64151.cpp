// Fast integer sums for a380494-64151.py. All bounds are rounded upwards.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <vector>
using i64 = std::int64_t;
constexpr int N = 4801, L = 29677, D = 32077;
constexpr i64 Q = 1000000000000LL;
static std::vector<std::uint16_t> gg;
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
API void prepare(){
    gg.resize(N*N);
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)
        gg[i*N+j]= i==j?0:std::gcd(L+i,L+j);
}
// Each cap is in units of Q. The matrix remembers the latest height at
// which the other driver could have preceded this one on a common multiple.
static std::vector<i64> edge;
API void reset_edges(){
    edge.assign(((N+8)/9+1)*N, 2*Q);
}
API void restrict_edges(const i64* upper,const i64* lower,const i64* prior){
    for(int i=0;i<N;i++) if((i+L)%9==1){
        auto row=&edge[(i/9)*N];
        for(int j=0;j<N;j++) if(upper[j]<lower[i])
            row[j]=std::min(row[j],prior[j]);
    }
}
API void tighten(i64* u,const i64* calls,i64 tmin,int rounds){
    // tmin in 10^-8 units, use the stored edge bounds only for
    // divisors that are 1 mod 9. All others have unrestricted edges.
    assert(tmin>=1 && tmin<=100000000);
    for(int i=0;i<N;i++){
        assert(u[i]>=0 && u[i]<=40*Q && calls[i]>=0 && calls[i]<=2*Q);
    }
    std::vector<i64> tmp(N);
    for(int r=0;r<rounds;r++){
        for(int i=0;i<N;i++){
            auto g=&gg[i*N];
            i64 x=calls[i],top=u[i];
            if(x>=top){tmp[i]=top;continue;}
            if(!edge.empty() && (i+L)%9==1){
                auto row=&edge[(i/9)*N];
                for(int j=0;j<N && x<top;j++){
                    i64 v=std::min(top,u[j]);
                    // Avoid multiplying unless this edge can constrain v.
                    const i64 unit=100000000;
                    const i64 low=(std::min(row[j]/tmin, 40*Q/unit))*unit;
                    if(low<v)
                        v=std::min(v,low+(row[j]%tmin*unit+tmin-1)/tmin);
                    x+=(g[j]*v+(j+L)-1)/(j+L);
                }
            }else{
                for(int j=0;j<N && x<top;j++)
                    x+=(g[j]*std::min(top,u[j])+(j+L)-1)/(j+L);
            }
            tmp[i]=std::min(x,top);
        }
        std::copy(tmp.begin(),tmp.end(),u);
    }
}
API void overlaps(const i64* u,i64* result){
    for(int k=0;k<3;k++)result[k]=0;
    for(int i=0;i<N;i++){
        int a=std::gcd(i+L,9);
        for(int j=0;j<N;j++){
            int b=std::gcd(j+L,9);
            if(a>=b)continue;
            int k=(a==3)?2:(b==9?1:0);
            i64 den=i64(i+L)*(j+L);
            result[k]+=(std::min(u[i],u[j])*gg[i*N+j]*b+den-1)/den;
        }
    }
}
