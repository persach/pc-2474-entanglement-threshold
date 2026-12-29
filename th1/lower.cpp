// Global exclusion. See THRESHOLD.md for formulas and arithmetic assumptions.
// Standalone test. MPFR for trigonometric functions. No optimizer assumptions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cfenv>
#include <cstdlib>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <tuple>
#include <vector>
#include <gmpxx.h>
#include <mpfr.h>
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error Enable assertions and disable fast math
#endif
using namespace std;
using U=unsigned long;
static_assert(sizeof(U)==8 && numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
double up(double x){return nextafter(x,INFINITY);}
double down(double x){return nextafter(x,-INFINITY);}
struct I {
    double l,h;
    I(double a=0):l(a),h(a){}
    I(double a,double b):l(a),h(b){}
};
I operator+(I x,I y){return {down(x.l+y.l),up(x.h+y.h)};}
I operator-(I x){return {-x.h,-x.l};}
I operator-(I x,I y){return x+(-y);}
I operator*(I x,I y){
    double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
    return {down(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d)))};
}
I operator/(I x,I y){assert(y.l>0);return x*I(down(1/y.h),up(1/y.l));}
I square(I x){return x*x;}
I cube(I x){return x*x*x;}
I fifth(I x){return cube(x)*square(x);}
I root(I x){assert(x.h>=0);return {down(sqrt(max(x.l,0.))),up(sqrt(x.h))};}
struct Z { I p,c; };
Z operator+(Z x,Z y){return {x.p+y.p,x.c+y.c};}
Z operator-(Z x,Z y){return {x.p-y.p,x.c-y.c};}
Z operator*(Z x,I y){return {x.p*y,x.c*y};}
Z operator*(Z x,Z y){return {x.p*y.p-x.c*y.c,x.c*y.p+x.p*y.c};}
I norm2(Z x){return square(x.p)+square(x.c);}

// g_n(H,z) = sqrt(2n+6) J_{n+3}(Hz)/z^3. See witness.py for
// the independent Python implementation of the Laurent polynomial check.
constexpr int B=1<<20;
constexpr U rn=1188732291, rd=1000000000;
constexpr int nv=81;
const I r=I(rn)/rd;
const long coeff[] = {10000000000, -1066917041, 144053423, -45229501, 22398879, -11743439,
     6157003, -3117843, 1426688, -488499, -12322, 255237, -347067, 352807,
     -312570, 251363, -184668, 121691, -67452, 24208, 7585, -28626, 40312,
     -44396, 42735, -37125, 29185, -20289, 11525, -3689, -2705, 7389,
     -10311, 11584, -11443, 10197, -8189, 5758, -3218, 827, 1216};
static_assert(size(coeff)==(nv+1)/2);
vector<I> v(nv),factor;
void setup(){
    I total,other;
    for(int n=0;n<nv;n+=2){
        I x=coeff[n/2]; total=total+square(x);
        if(n) other=other+square(x);
    }
    assert((other/total).h<(I(12)/1000).l);
    for(int n=0;n<nv;n+=2)v[n]=I(coeff[n/2])/root(total);
    for(int n=0;n<512;n++)factor.push_back(root(2*(n+3)));
}
I mpbound(const mpz_class& x){
    // GMP truncation toward zero, one neighboring binary64 on each side.
    double y=x.get_d();
    assert(isfinite(y));
    return {down(y),up(y)};
}
void basis(U p,U q,int k,int d,int n,I* g){
    assert(n>=nv && n<=512 && d<=14 && k<=14000);
    if(k==0){
        I a=(p==rn*B ? r*B/I(q/rd) : r*I(p/rn)/B);
        g[0]=factor[0]*cube(a)/48;
        fill(g+1,g+n,I(0));return;
    }
    assert(p<=numeric_limits<U>::max()/k && q<=numeric_limits<U>::max()/d);
    p*=k;q*=d;
    assert((__uint128_t)p<=2000*(__uint128_t)q);
    int L=(int)((3*(__uint128_t)p)/(2*(__uint128_t)q))+120;
    static vector<mpz_class> c(3200);
    c[L+1]=0;c[L]=mpz_class("100000000000000000000");
    mpz_class sum=0;
    for(int j=L;j>0;--j){
        if(j%2==0)sum+=c[j];
        mpz_ptr l=c[j-1].get_mpz_t();
        mpz_mul_ui(l,c[j].get_mpz_t(),q);
        mpz_mul_ui(l,l,2*j);
        mpz_fdiv_q_ui(l,l,p);
        mpz_sub(l,l,c[j+1].get_mpz_t());
    }
    sum=2*sum+c[0];
    static const mpz_class big=mpz_class(10) << 180; // > 10^54
    assert(sum>big);
    // pi*2000*(3120+10^20)/sum < 10^-26.
    I scale=cube(I(d)/k);
    mpz_class rounded;
    for(int j=0;j<n;j++){
        I f;
        if(j+3<=L){
            rounded=c[j+3]<<96;
            mpz_fdiv_q(rounded.get_mpz_t(),rounded.get_mpz_t(),sum.get_mpz_t());
            f=(mpbound(rounded)+I(0,1))*0x1p-96;
        }
        g[j]=factor[j]*(f+I(-0x1p-84,0x1p-84))*scale;
    }
}
Z phase(int k,int y,int d){
    // x=k*y/(d*B). Round to 100 bits, then use the Lipschitz bound.
    mpfr_t a,b;mpfr_inits2(100,a,b,(mpfr_ptr)0);
    mpfr_set_ui(a,U(k)*y,MPFR_RNDN);
    mpfr_div_ui(a,a,d*U(B),MPFR_RNDN);
    mpfr_sin_cos(b,a,a,MPFR_RNDN);
    auto enclose=[](mpfr_t f){return I(mpfr_get_d(f,MPFR_RNDD),mpfr_get_d(f,MPFR_RNDU))+I(-0x1p-80,0x1p-80);};
    Z u={enclose(a),enclose(b)};
    mpfr_clears(a,b,(mpfr_ptr)0);return u;
}
struct Level {int d,n,shortR,longR;};
const Level levels[]={{4,81,20,32},{6,81,39,95},{8,127,60,205},{10,191,82,350},{10,310,100,600},{13,424,130,851},{14,512,155,1000}};
int level(int x,int y){
    int m=max(x,y);
    return m>=B/32?0:m>=B/256?1:m>=B/2048?2:m>=144?3:m>=44?4:m>=21?5:6;
}
struct Table{
    vector<I> g,f;
    I shortE,longE;
    void make(int i,int x,bool large){
        auto [d,n,R,T]=levels[i];
        U p=rn*(large?B+x:B),q=rd*(large?B:B+x);
        g.resize((d*R+1)*n);
        I buf[nv];
        for(int k=0;k<=d*T;k++){
            I *a=k<=d*R?&g[k*n]:buf;
            basis(p,q,k,d,k<=d*R?n:nv,a);
            I w;
            for(int j=0;j<nv;j+=2)w=w+a[j]*(j%4?-v[j]:v[j]);
            f.push_back(w);
            longE=longE+square(w)*fifth(I(k)/d)/d;
            if(k==d*R)shortE=longE;
        }
    }
};
map<pair<int,int>,array<Table,2>> spectra;
// Limit retained spectra. Eviction affects runtime only.
map<pair<int,int>,int> last;
int tick=0;
long long cached=0;
void room(int i,int x){
    last[{i,x}]=++tick;
    if(spectra.count({i,x}))return;
    auto bytes=[](int j){
        auto [d,n,R,T]=levels[j];
        return 2LL*sizeof(I)*(n*(d*R+1)+2*d*T+2);
    };
    cached+=bytes(i);
    while(cached>440000000){
        auto a=min_element(last.begin(),last.end(),[](auto &u,auto &w){return u.second<w.second;});
        assert(a!=last.end() && a->second<tick);
        cached-=bytes(a->first.first);
        spectra.erase(a->first);last.erase(a);
    }
}
map<pair<int,int>,vector<Z>> trig;
map<int,vector<Z>> kernels;
struct Gram { I pp,pc,cc; };
struct Node {
    Z z; I eps;
    Gram gram[2];
    I err2[2];
    void make(int x,int y){
        int i=level(x,y);
        auto [d,n,R,T]=levels[i];
        room(i,x);
        auto &t=spectra[{i,x}]; auto &w=trig[{i,y}]; auto &K=kernels[i];
        if(t[0].f.empty()) for(int l=0;l<2;l++) t[l].make(i,x,l==0);
        if(w.empty())for(int k=0;k<=d*T;k++)w.push_back(phase(k,y,d));
        if(K.empty())for(int k=0;k<=d*T;k++){
            I u=I(k)/d;
            K.push_back(phase(k,B,d)*Z{45-15*square(u),-45*u}*(I(1)/(k?d:2*d)));
        }
        vector<Z> side[2]={vector<Z>(n),vector<Z>(n)};
        for(int k=0;k<=d*T;k++){
            Z kc=K[k]*w[k].p;
            z=z+kc*(t[0].f[k]*t[1].f[k]);
            if(k>d*R)continue;
            Z ks=K[k]*w[k].c;
            // variable index in first factor gives cos(-j*pi/2-z*s)
            // and in second factor cos(j*pi/2-z*s).
            for(int l=0;l<2;l++){
                Z ce=kc*t[1-l].f[k], so=ks*(l?t[0].f[k]:-t[1].f[k]);
                for(int j=0;j<n;j++){
                    Z m=(j%2?so:ce)*t[l].g[k*n+j];
                    side[l][j]=(j&2)?side[l][j]-m:side[l][j]+m;
                }
            }
        }
        I W=cube(square(6*d-5)-1), images=I(4)/W, total=1+I(240)/W;
        auto cut=[](I u){return 45/fifth(u)+15/cube(u);};
        auto remainder=[total](I e){assert(e.l<=total.h);return I(0,up(total.h-e.l));};
        eps=images+cut(T)*root(remainder(t[0].longE)*remainder(t[1].longE));
        I q=I(B+x)/B;
        I tail=(45*fifth(r)*I(8)/100+15*cube(r)*square(q)*I(54)/100);
        I lambda(1);
        for(int j=1;j<=5;j++)lambda=lambda*(n+j);
        for(int l=0;l<2;l++){
            I err=images+cut(R)*root(total*remainder(t[1-l].shortE));
            // (a+b)^2 <= (17/16)a^2 + 17 b^2
            err2[l]=17*square(err)+square(tail)/lambda;
            Z dot;
            for(int j=0;j<nv;j+=2)dot=dot+side[l][j]*v[j];
            for(int j=0;j<n;j++){
                Z g=side[l][j];
                if(j<nv)g=g-dot*v[j];
                auto &a=gram[l];
                a.pp=a.pp+square(g.p);a.cc=a.cc+square(g.c);a.pc=a.pc+g.p*g.c;
            }
        }
    }
    bool test(I H)const{
        I k=H-I(58)/100;
        if(k.l<=0)return false;
        I m=norm2(z);
        I h=(m.l>0.01?root(m):I(1)/10);
        for(int l=0;l<2;l++){
            const auto &a=gram[l];
            I u=k*(H-eps-h/2)-err2[l],b=k/(2*h),f=I(17)/16;
            I p=u-b*square(z.p)-f*a.pp,c=u-b*square(z.c)-f*a.cc;
            I off=b*z.p*z.c+f*a.pc;
            if(!(p.l>0 && c.l>0 && (p*c-square(off)).l>0))return false;
        }
        return true;
    }
};
map<pair<int,int>,Node> nodes;
int leaves[30]={},visits=0;
Node& node(int x,int y){
    auto [it,inserted]=nodes.try_emplace({x,y});
    if(inserted)it->second.make(x,y);
    return it->second;
}
void prove(int x,int y,int w,int depth){
    visits++;
    I H=1-36*square(I(w)/B);
    if(node(x,y).test(H) && node(x+w,y).test(H) &&
       node(x,y+4*w).test(H) && node(x+w,y+4*w).test(H)){
        leaves[depth]++;return;
    }
    if(w==1){
        cerr<<"Unresolved "<<x<<" "<<y<<" "<<H.l<<endl;exit(1);
    }
    for(int a:{0,w/2})for(int b:{0,2*w})prove(x+a,y+b,w/2,depth+1);
}
int main(){
    assert(fegetround()==FE_TONEAREST);
    assert(up(0.)==numeric_limits<double>::denorm_min());
    static_assert(rd<=numeric_limits<U>::max()/(2ULL*B) && rn<=numeric_limits<U>::max()/(2ULL*B));
    setup();
    cout<<setprecision(16);
    auto &o=node(0,0);
    cout<<"r="<<rn<<"/"<<rd<<" center sum norm (diagnostic) ["<<root(norm2(o.z)).l<<","<<root(norm2(o.z)).h<<"]"
        <<" quadrature error bound "<<o.eps.h<< " mixed allowance bound "<<o.err2[0].h<<endl;
    if(!o.test(1)){cerr<<"center unresolved"<<endl;return 1;}
    for(int x=0;x<B;x+=B/16)for(int y=0;y<2*B;y+=B/4)prove(x,y,B/16,0);
    long long area=0;
    for(int j=0;j<=16;j++)if(leaves[j]){
        cout<<"depth "<<j<<" leaves "<<leaves[j]<<"\n";
        area+=4LL*leaves[j]*(B/16>>j)*(B/16>>j);
    }
    assert(area==2LL*B*B);
    cout<<"nodes "<<nodes.size()<<" visited rectangles "<<visits<<" area "<<area<<"/"<<1LL*B*B<<endl;
    cout<<"PASS. Uniform strict bound below one on 1<=q<=2, 0<=s<=2."<<endl;
    return 0;
}
