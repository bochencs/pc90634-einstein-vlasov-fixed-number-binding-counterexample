// Validated one-layer stars. Compile as C++20, binary64 nearest, no FP contraction.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <limits>
#include <cfenv>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits == 53);
double up(double x) {
    if (x==0) return numeric_limits<double>::denorm_min();
    auto bits=bit_cast<uint64_t>(x);
    return bit_cast<double>(x>0 ? bits+1 : bits-1);
}
double down(double x) {return -up(-x);}
struct I {
    double l,h;
    I(double d=0):l(d),h(d) {}
    I(double a,double b):l(a),h(b) {
        if (!(a<=b && isfinite(a) && isfinite(b))) throw runtime_error("nonfinite bound");
    }
    double mid() const {return (l+h)/2;}
    double rad() const {return up((h-l)/2);}
    bool contains(I b) const {return l<b.l && b.h<h;}
};
I operator+(I a,I b) {return {down(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b) {return {down(a.l-b.h),up(a.h-b.l)};}
I operator-(I a) {return {-a.h,-a.l};}
I operator*(I a,I b) {
    double x=a.l*b.l, y=a.l*b.h, z=a.h*b.l, w=a.h*b.h;
    return {down(min(min(x,y),min(z,w))),up(max(max(x,y),max(z,w)))};
}
I operator*(double a,I b) {return I(a)*b;}
I inverse(I a) {
    if (a.l<=0) throw runtime_error("positive denominator");
    return {down(1/a.h),up(1/a.l)};
}
I operator/(I a,I b) {return a*inverse(b);}
I root(I a) {
    if (a.l<0) throw runtime_error("negative radicand");
    return {down(sqrt(a.l)),up(sqrt(a.h))};
}
I hull(I a,I b) {return {min(a.l,b.l),max(a.h,b.h)};}
I meet(I a,I b) {return {max(a.l,b.l),min(a.h,b.h)};}
I around(double x) {return {-x,x};}
I pow_int(I x,int n) { I v=1; while(n--) v=v*x; return v; }

// Normalized derivatives (value, first derivative, half the second derivative) in H.
struct J {
    I a,b,c;
    J(I a=0,I b=0,I c=0):a(a),b(b),c(c){}
    bool contains(J y) const {return a.contains(y.a)&&b.contains(y.b)&&c.contains(y.c);}
    void tighten(J p,I shift) {
        b=meet(b,p.b+2*shift*c);
        a=meet(a,p.a+shift*(p.b+shift*c));
    }
};
J operator+(J x,J y) {return {x.a+y.a,x.b+y.b,x.c+y.c};}
J operator-(J x,J y) {return {x.a-y.a,x.b-y.b,x.c-y.c};}
J operator*(J x,J y) {return {x.a*y.a,x.a*y.b+x.b*y.a,x.a*y.c+x.b*y.b+x.c*y.a};}
J operator*(double x,J y) {return {x*y.a,x*y.b,x*y.c};}
J operator/(J x,J y) {
    I r=inverse(y.a),a=x.a*r,b=(x.b-y.b*a)*r;
    return {a,b,(x.c-y.b*b-y.c*a)*r};
}
J root(J y) {
    I a=root(y.a), b=y.b/(2*a);
    return {a,b,(y.c-b*b)/(2*a)};
}
J middle(J x) {return {x.a.mid(),x.b.mid(),x.c.mid()};}
J widen(J x,J y) {
    auto get=[](I a,I b){I s=hull(a,b);return s+around(s.rad()*.25+1e-13);};
    return {get(x.a,y.a),get(x.b,y.b),get(x.c,y.c)};
}
constexpr int K=10;
using Poly=array<J,K+1>;
J conv(const Poly &a,const Poly &b,int k) {
    J s=a[0]*b[k];
    for(int j=1;j<=k;j++) s=s+a[j]*b[k-j];
    return s;
}
struct State {
    J x,v,p;
    void tighten(State point,I shift) {
        x.tighten(point.x,shift);
        v.tighten(point.v,shift);
        p.tighten(point.p,shift);
    }
};
constexpr double start=0x1p-20;
array<I,185> pressure_coeff;
void init_pressure() {
    pressure_coeff[0]=I(1)/5;
    for(int n=0;n<184;n++)
        pressure_coeff[n+1]=pressure_coeff[n]*(2*n+1)/(2*n+7);
}
J central_pressure(J H) {
    // P(1)=H/sqrt(1+H) sum a_j (H/(1+H))^j.
    J G=J(1)+H, B=H/G;
    B.a=meet(B.a,{0,.76});
    J s;
    for(int n=184;n>=0;n--) s=J(pressure_coeff[n])+B*s;
    // The Taylor coefficients of the scalar sum's tail in B are bounded separately.
    // B <= 392/520 < 0.76. For j >= 185 the majorant j^2 * .76^(j-2)
    // has ratio below 5/6. It covers orders zero through two.
    I bpow=pow_int(I(.76),183);
    I tail=bpow*I(185*185)*I(6);
    s=s+J(around(tail.h),around(tail.h)*B.b,
          around(tail.h)*B.c+around(tail.h)*B.b*B.b);
    return H*s/root(G);
}
struct Expansion {
    Poly x,v,p;
    J F0;
};
Expansion series(J H,I t,State state,bool center=false) {
    // z=1-t. P_z=-H t^4/e, F=x_z, 2 x v_z=F(R-3v).
    Expansion w;
    auto &[x,v,p,F0]=w;
    Poly G,e,A,R,D,F,den,deficit;
    G[0]=J(1)+(H*J(t*t));
    G[1]=H*J(-2*t);
    G[2]=H;
    e[0]=root(G[0]);
    I t2=t*t,t3=t*t2;
    array<I,5> t4={t2*t2,-4*t3,6*t2,-4*t,1};
    x[0]=state.x; v[0]=state.v; p[0]=state.p;
    if(center) v[0]=(J(t3)*e[0]-p[0])/J(3);
    for(int k=0;k<=K;k++) {
        if(k) {
            J pnum;
            if (k<=5) pnum=H*J(-t4[k-1]);
            for(int j=1;j<k;j++) pnum=pnum-e[j]*(double(k-j)*p[k-j]);
            p[k]=pnum/(double(k)*e[0]);
            J erem=G[k];
            for(int j=1;j<k;j++) erem=erem-e[j]*e[k-j];
            e[k]=erem/(2*e[0]);
        }
        A[k]=J(t3)*e[k];
        if(k>=1) A[k]=A[k]-J(3*t2)*e[k-1];
        if(k>=2) A[k]=A[k]+J(3*t)*e[k-2];
        if(k>=3) A[k]=A[k]-e[k-3];
        R[k]=A[k]-p[k];
        if(center && k) {
            J rhs=F[0]*R[k];
            for(int j=1;j<k;j++)
                rhs=rhs+F[j]*deficit[k-j]-x[j+1]*(double(2*(k-j))*v[k-j]);
            v[k]=rhs/(double(2*k+3)*F[0]);
        }
        if(k==K) break;
        deficit[k]=R[k]-3*v[k];
        D[k]=(k==0?J(1):J())-2*(H*conv(x,v,k));
        den[k]=G[0]*(v[k]+p[k]);
        if(k) den[k]=den[k]+G[1]*(v[k-1]+p[k-1]);
        if(k>=2) den[k]=den[k]+G[2]*(v[k-2]+p[k-2]);
        J rhs=2*(J(t)*D[k]-(k?D[k-1]:J()));
        for(int j=1;j<=k;j++) rhs=rhs-den[j]*F[k-j];
        F[k]=rhs/den[0];
        x[k+1]=F[k]/J(k+1);
        if(!center) {
            J nv=conv(F,deficit,k);
            for(int j=1;j<=k;j++) nv=nv-x[j]*(double(2*(k+1-j))*v[k+1-j]);
            v[k+1]=nv/(double(2*(k+1))*x[0]);
        }
    }
    F0=F[0];
    return w;
}
State central_state(J H) {
    auto w=series(H,1,{J(),J(),central_pressure(H)},true);
    auto eval=[](const Poly &p) {
        J y=p[K];
        for(int k=K-1;k>=0;k--) y=p[k]+J(start)*y;
        // |z|<=2^-14, |dH|<=2^-8, |x|,|v|,|p|<=2 on the center polydisc
        constexpr double err=0x1p-64;
        return y+J(around(err),around(err*256),around(err*65536));
    };
    return {eval(w.x),eval(w.v),eval(w.p)};
}
State enclosure(J H,I t,I step,State start_state) {
    J T(t),G=J(1)+H*T*T,e=root(G),A=T*T*T*e;
    J Z(I(0,step.h));
    J p=start_state.p-Z*H*T*T*T*T/e;
    J x=start_state.x,v=start_state.v;
    for(int i=0;i<20;i++){
        J D=J(1)-2*(H*x*v);
        if(D.a.l<=0 || v.a.l<=0)throw runtime_error("positivity");
        J F=2*(T*D)/(G*(v+p));
        J xx=start_state.x+Z*F;
        J vv=start_state.v+Z*F*(A-p-3*v)/(2*x);
        if(x.contains(xx)&&v.contains(vv)) return {x,v,p};
        if(!x.contains(xx)) x=widen(x,xx);
        if(!v.contains(vv)) v=widen(v,vv);
    }
    throw runtime_error("Picard");
}
I energy_density(I H,I t,I x,I v,I p) {
    I D=1-2*H*x*v, G=1+H*t*t, e=root(G);
    I F=2*t*D/(G*(v+p)), A=t*t*t*e;
    I tau=H*x*(v+p)/D,V=H*t*t/G,Z=H*x*A/D;
    I T=V-tau,W=V*Z;
    return root(x)*F*root(D)/e*(3*G*e*t*(T*T-2*T*W/3+W*W/5)-H*(1+2*tau)*Z*A);
}
State advance(J H,I t,I d,State y,State range) {
    auto first=series(H,t,y);
    auto last=series(H,hull(t,t-d),range);
    auto tail=[d](const Poly &p,const Poly &q) {
        J u=q[K];
        for(int i=K-1;i>=2;i--) u=p[i]+J(d)*u;
        return J(d*d)*u;
    };
    J x=y.x+J(d)*first.x[1]+tail(first.x,last.x);
    J p=y.p+J(d)*first.p[1]+tail(first.p,last.p);
    // Recenter v + d*F*(rho-3v)/(2x) to preserve the linear damping.
    J mid=middle(y.v);
    J B=J(d)*first.F0/(2*y.x);
    J rho=J(t*t*t)*root(J(1)+H*J(t*t))-y.p;
    J v=mid+(J(1)-3*B)*(y.v-mid)+B*(rho-3*mid)+tail(first.v,last.v);
    return {x,v,p};
}
struct Result {
    I slope,energy; // d ell/dh and 2 H^(1/4) times the single-layer energy
    double minD=1;
    int steps=0;
};
Result certify(I interval,bool energy=false) {
    if (interval.l<0 || interval.h>392./128) throw runtime_error("parameter range");
    J H(interval,1), center(interval.mid(),1);
    if(center.a.l<interval.l || center.a.h>interval.h) throw runtime_error("parameter center");
    I shift=interval-center.a;
    State y=central_state(H),point=central_state(center);
    y.tighten(point,shift);
    double z=start;
    Result result;
    if(energy)
        result.energy=I(start)*energy_density(H.a,{1-start,1},{0,15*start},{.2,.8},{0,1});
    double d=0;
    while(z<1) {
        double d0=min(z/12,energy?1./4096:1./64);
        d=ldexp(1,ilogb(d0));
        d=min(d,1-z);
        bool success=false;
        for(int trial=0;trial<7 && !success;trial++,d/=2){
            try{
                double endpoint=z+d;
                if(!(endpoint>z && endpoint<=1)) throw runtime_error("mesh endpoint");
                I t=1-I(z),dt=I(endpoint)-I(z),trange=hull(t,t-dt);
                auto full_range=enclosure(H,trange,dt,y);
                auto nominal_range=enclosure(center,trange,dt,point);
                auto next=advance(H,t,dt,y,full_range);
                auto next_point=advance(center,t,dt,point,nominal_range);
                next.tighten(next_point,shift);
                if(energy) result.energy=result.energy+dt*energy_density(H.a,trange,full_range.x.a,full_range.v.a,full_range.p.a);
                result.minD=min(result.minD,(1-2*H.a*full_range.x.a*full_range.v.a).l);
                z=endpoint;
                y=next;point=next_point;
                success=true;
            } catch(const runtime_error &) {
                if(trial==6) throw;
            }
        }
        result.steps++;
        if(result.steps>5000)throw runtime_error("step count");
    }
    if(z!=1 || y.x.a.l<=0 || y.v.a.l<=0) throw runtime_error("surface");
    J C=H*y.x*y.v;
    result.slope=2*(1+H.a)*C.b/(1-2*C.a);
    return result;
}
I exp_minus_one(I t) {
    I term=1,sum;
    for(int k=1;k<=28;k++) {term=term*t/k;sum=sum+term;}
    // For t=7/10 or 7/5 the remaining terms have ratio less than 1/2.
    return sum+I(0,(term*t/29*2).h);
}
void validate(bool p) {
    if(!p) throw runtime_error("failed certificate");
}
int main() {
    validate(fegetround()==FE_TONEAREST);
    volatile double smallest=numeric_limits<double>::denorm_min();
    validate(smallest*2>smallest && -smallest<0);
    init_pressure();
    I H1=exp_minus_one(I(7)/10), H2=exp_minus_one(I(7)/5);
    validate(H1.l>1 && H1.h<130./128 && H2.l>3 && H2.h<392./128);
    for(int k=0;k<=1;k++){
        int begin=k?130:0,end=k?392:130;
        double minimum=1,minD=1;
        int steps=0;
        for(int i=begin;i<end;i++) {
            auto r=certify(I(i/128.,(i+1)/128.));
            minD=min(minD,r.minD);
            minimum=min(minimum,r.slope.l);
            steps+=r.steps;
        }
        printf("H in [%d/128,%d/128]  %d steps  min D %.10g  min slope %.10g\n",begin,end,steps,minD,minimum);
        fflush(stdout);
        validate(minD>.5 && minimum>(k?-.5:1./8));
    }
    auto low=certify(H1,true),high=certify(H2);
    printf("h=7/20 slope [%.12g, %.12g], scaled energy [%.12g, %.12g]\n",low.slope.l,low.slope.h,low.energy.l,low.energy.h);
    printf("h=7/10 slope [%.12g, %.12g]\n",high.slope.l,high.slope.h);
    validate(low.energy.l>-18./1024 && low.energy.h< -13./1024);
    validate(low.slope.l>199./1024 && low.slope.h<200./1024);
    validate(high.slope.l> -55./1024 && high.slope.h< -53./1024);
    puts("All waterbag inequalities certified.");
}
