// Second numerical check. Standalone C++17 with a signed 128-bit integer type.
// No input files. Use g++ -O3 -std=c++17 a380494-64151-audit.cpp -o audit
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#ifdef NDEBUG
#error Assertions must be enabled
#endif
using namespace std;
using Z=__int128_t;
using I=int64_t;
constexpr I Q=10000000000LL, S=1000000000000000LL, unit=100000000;
constexpr int d0=32077, L=29677, N=4801, J=2400;
constexpr I eps=2500; // 2.5e-7
Z up(Z x,Z y){assert(y>0 && x>=0);return (x+y-1)/y;}
Z ten(int n){Z v=1;while(n-->0)v*=10;return v;}
int digits(Z n){int t=0;while(n){t+=n%10;n/=10;}return t;}
using A=array<I,N>;
A U,H,low,past;
vector<uint16_t> gg(N*N);
vector<I> limit;
I w[2600],slope[2401],broad[2401],narrow[2401],curv=0;
void distribution(){
    // Downward rounding at every digit. Error in each bin is at most n units.
    vector<Z> a(9*7094+1),b(a.size());
    a[0]=ten(24);
    for(int n=1;n<=7094;n++){
        Z window=0;
        for(int k=0;k<=9*n;k++){
            window+=a[k];
            if(k>=10)window-=a[k-10];
            b[k]=window/10;
        }
        swap(a,b);
    }
    Z center=a[31923];
    assert(center*d0*10>528*ten(24) && (center+7094)*d0*10<529*ten(24));
    for(int j=0;j<2600;j++){
        w[j]=a[31923+j]*S/(center+7094);
        assert((a[31923+j]+7094)*S <= (Z(w[j])+3)*center);
        if(j && j<=162)curv=max(curv,I(up(S-w[j],j*j)));
        if(j)assert(w[j]<=w[j-1]);
    }
    assert(w[162]>79*S/100);
    for(int j=0;j<=J;j++){
        slope[j]=(w[j+1]-w[abs(j-1)])/2;
        for(int z=-162;z<=162;z++)if(z!=0){
            Z diff=Z(w[abs(j+z)])*S-Z(w[j])*w[abs(z)]-Z(slope[j])*z*S;
            I beta=up((diff<0?-diff:diff)+10*Z(S),Z(S)*z*z);
            broad[j]=max(broad[j],beta);
            if(abs(z)<=72)narrow[j]=max(narrow[j],beta);
        }
    }
}
// Lead area in 10^-19 units, on a grid with four significant decimal places.
struct Cell{Z end,plain,adjusted,square;};
vector<Cell> grid;
I trailing[N],squarecap[N];
void build_moments(){
    grid.push_back({0,0,0,0});
    Z twice=0;
    for(int n=0;n<=15;n++){
        Z width=ten(n);
        for(int k=(n?1000:0);k<(n==15?10500:10000);k++){
            auto c=grid.back();
            assert(c.end==width*k);
            int mean=171-9*n-2*digits(k);
            const Z extra=(n?3:0)*width;
            Z next=twice+mean*width;
            Z x=c.end+width;
            // Adjust by 2 digits per unit volume in the alternative estimate.
            grid.push_back({x,max(c.plain,max(twice,next)+extra),
                    max(c.adjusted,max(twice-4*c.end,next-4*x)+extra),
                    c.square+(mean*mean+33*n)*width});
            twice=next;
        }
    }
    assert(grid.back().end==105*ten(17));
    for(int i=0;i<N;i++){
        I m=1,power=1;
        int last=0;
        Z zn=0;
        // Use the fractional-parts expression for the mean of the suffix.
        for(int k=1;k<=15;k++){
            power*=10;
            I g=gcd(I(i+L),power);
            if(g>m)last=k;
            m=g;
            zn+=Z(9)*(g-1)*(S/power);
        }
        zn+=m-1;
        trailing[i]=up(zn,1000000); // upper bound on 2*mean, scaled by 10^9
        squarecap[i]=(15-last)*33+81*last*last;
    }
}
pair<I,I> moments(I start,int growth){
    Z suffix=0;
    for(int i=0;i<N;i++)suffix+=up(Z(gcd(i+L,9))*U[i]*trailing[i],i+L);
    I mean=0,sq=0;
    for(I a=start;a<unit;){
        I b=min(unit,I(up(a*growth,100)));
        Z x=0,y=0,z=0;
        for(int i=0;i<N;i++){
            int f=L+i,g=gcd(f,9);
            Z last=min(grid.back().end,Z(U[i])*b*10);
            auto c=*lower_bound(grid.begin(),grid.end(),last,[](const Cell& c,Z n){return c.end<n;});
            x+=up(g*c.plain,f);
            y+=up(g*c.adjusted,f);
            z+=up(g*((c.square+c.end*squarecap[i])*1000000000+2*c.plain*trailing[i]),f);
        }
        mean=max(mean,I(min(up(53*x,20*a),2*Q+up(53*y,20*a))));
        sq=max(sq,I(up(53*z,Z(40)*a*1000000000)));
        a=b;
    }
    return {mean+up(53*suffix,2000000000),sq};
}
pair<I,I> masses(){
    Z x=0,y=0,z=0;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
        int f=i+L,h=j+L,a=gcd(f,9),b=gcd(h,9);
        if(a==b)continue;
        Z share=up(Z(1000)*min(U[i],U[j])*gg[i*N+j]*max(a,b),Z(f)*h);
        if(a*b==3)x+=share;
        if(a*b==9)y+=share;
        if(a*b==27)z+=share;
    }
    x=up(x*53,1000);y=up(y*53,1000);z=up(z*53,1000);
    return {min(Q,I(up(3*(Q+x+y+z),8))+eps),min(Q,I(up(5*(Q+y)+6*z,8))+eps)};
}
void rates(I alpha,I beta,I m,I v,bool sharp=false){
    I den=max(79*S/100,I(S-up(Z(curv)*v,Q)));
    for(int i=0;i<N;i++){
        int f=i+L,j=abs(i-J);
        I a=i<J?-slope[j]:slope[j],c=f%9==1?Q:(f%3==1?beta:alpha);
        Z error=sharp?Z(narrow[j])*v+Z(7)*Q*broad[j]:Z(broad[j])*v;
        Z minus=Z(max(-a,I(0)))*m+error;
        Z plus=Z(max(a,I(0)))*m+error;
        Z direct=up(Z(w[max(0,j-162)]+3)*c,den);
        Z ratio=f%9==1?up(Z(w[j]+3)*Q,S)+up(plus,den):up(Z(w[j]+3)*c+plus,den);
        H[i]=up(min(ratio,direct)*f,d0)+eps;
        low[i]=f%9==1?I(max(Z(0),(Z(w[j])*Q/S-up(minus,den))*f/d0-eps)):0;
        assert(H[i]<2*Q);
    }
    H[J]=Q+100;low[J]=Q;
}
void relax(int rounds,I start=0){
    for(int r=0;r<rounds;r++)for(int k=0;k<N;k++){
        int i=(r&1)?k:N-k-1;
        I z=H[i];
        for(int j=0;j<N && z<U[i];j++){
            I u=min(U[i],U[j]);
            if(start && (L+i)%9==1){
                I bound=limit[(i/9)*N+j];
                if(bound<2*Q)u=min(u,I(up(Z(unit)*bound,start)));
            }
            z+=(gg[i*N+j]*u+(L+j)-1)/(L+j);
        }
        U[i]=min(U[i],z);
    }
}
void cap_history(){
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j)gg[i*N+j]=gcd(i+L,j+L);
    rates(Q,Q,162*Q,162*162*Q);
    for(int i=0;i<N;i++)U[i]=min(40*Q,21*H[i]);
    relax(15);
    assert(*max_element(U.begin(),U.end())<3*Q);
    for(int r=0;r<3;r++){
        auto [p,q]=masses();
        auto [m,v]=moments(100,130);
        rates(p,q,m,v);
        relax(7);
    }
    limit.assign((N/9+1)*N,2*Q);
    past.fill(3*Q/1000000);
    const int t[]={100,1000,10000,100000,1000000,10000000,30000000,70000000,93000000,99500000,100000000};
    for(int k=0;k<10;k++){
        auto [p,q]=masses();
        auto [m,v]=moments(t[k],k<6?115:103);
        rates(p,q,m,v,t[k]>=90000000);
        relax(5,t[k]);
        for(int i=0;i<N;i++)if((L+i)%9==1)
            for(int j=0;j<N;j++)if(U[j]<low[i]){
                I &e=limit[i/9*N+j];e=min(e,past[j]);
            }
        for(int i=0;i<N;i++)past[i]=max(past[i],I(up(Z(U[i])*t[k+1],unit)));
        cout<<"time "<<t[k]<<" mean "<<m<<" second "<<v<<" cap "<<U[J-18]<<endl;
    }
}
void final_check(){
    const I highest=*max_element(past.begin(),past.end());
    assert(highest*100<104*Q);
    int checked=0,possible=0;
    I best=Q;
    for(int i=0;i<N;i++)if(past[i]>=Q*79/100){
        ++checked;
        int f=i+L;
        vector<int> p(7129,1);
        vector<I> loss(f,-1);
        for(int k=1;k<=7128;k++)p[k]=p[k-1]*10%f;
        if(f==d0)assert(p[7128]==1);
        I value=Q;
        for(int j=7127;j>=0;j--){
            value=(value+9)/10;
            loss[p[j]]=max(value,loss[p[j]]);
        }
        I deficit=-1;
        for(int r=0;r<f;r++)if(loss[r]>=0){
            int s=(p[7128]+2*f-1-r)%f;
            if(loss[s]>=0)deficit=max(deficit,loss[s]+loss[r]);
        }
        if(deficit>=0){
            ++possible;
            I margin=Q-1-deficit-past[i];
            if(margin<best){
                best=margin;
                cout<<"limiting divisor "<<f<<" margin "<<margin<<endl;
            }
        }
    }
    assert(best>Q/100000000);
    cout<<"Verified. Scale "<<Q<<", maximum "<<highest<<", drivers "<<checked
        <<", with witnesses "<<possible<<", least margin "<<best<<endl;
}
int main(){
    distribution();
    build_moments();
    cap_history();
    final_check();
}
