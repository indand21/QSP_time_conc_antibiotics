// Cross-checked endpoint implementation of the five existing templates.
// A dormand-prince 5(4) pair with segmented analytic PK. Hour, mg, L units.
// Each interval uses an exact two-exponential central concentration profile.
#include <cmath>
#include <algorithm>
#include <array>
using V=std::array<double,4>;
inline double unit(double x){return std::clamp(x,0.,1.);}
inline double hill(double x,double k,double n){double z=pow(x,n);return z/(z+pow(k,n));}
struct Flow{
    int m;
    const double* p;
    double a=0,b=0,ca=0,cb=0,steady=0;
    V operator()(double t, const V& y)const{
        double c=std::max(0.,steady+ca*exp(-a*t)+cb*exp(-b*t));
        double u=unit(y[0]),v=unit(y[1]),r=unit(y[2]);
        double g=std::max(0.,1.-exp(std::min(50.,y[3]))/p[1])*p[0];
        // Common slots 0 and 1 are gmax and Bmax. See KEY in study.py.
        if(m==0)return {p[2]*c*(1-u)-p[3]*u,p[4]*(1-u)*(1-v)-p[5]*u*v,0.,
                        g*v-p[6]*hill(1-v,p[7],p[8])};
        if(m==1){
            double x=std::max(0.,y[0]);
            return {p[2]*(1.-p[13]*r)*(1.+p[3]*v)*c/(1.+c/p[4])-p[5]*x,
                    p[6]*hill(x,p[7],p[8])*(1-v)-p[9]*v,
                    p[10]*c/(p[12]+c)*(1-r)-p[11]*r,
                    g-p[14]*hill(v,p[15],p[16])};
        }
        if(m==2)return {p[2]*c*(1-u)-p[3]*u,p[5]*(1-v)-p[4]*u*v,0.,g*v-p[6]*(1-v)};
        if(m==3)return {p[2]*c*(1-u)-p[3]*u,p[4]*u*u*(1-v)-p[5]*v,0.,g-p[6]*hill(v,p[8],p[7])};
        return {p[2]*c*(1-u)-p[3]*u,p[4]*u*(1-v)-p[5]*v,0.,g*pow(1-u,p[8])-p[6]*hill(v,p[7],p[9])};
    }
};
inline V operator+(const V& x,const V& y){return {x[0]+y[0],x[1]+y[1],x[2]+y[2],x[3]+y[3]};}
inline V operator*(double a,const V& x){return {a*x[0],a*x[1],a*x[2],a*x[3]};}
static int segment(const Flow& f,V& y,double len){
    double h=.005,t=0;
    for(int n=0;n<100000;++n){
        if(len-t<1e-12)return 0;
        h=std::min(h,len-t);
        V a=h*f(t,y);
        V b=h*f(t+h*.2,y+.2*a);
        V c=h*f(t+h*.3,y+(3./40)*a+(9./40)*b);
        V d=h*f(t+h*.8,y+(44./45)*a+(-56./15)*b+(32./9)*c);
        V e=h*f(t+h*8/9,y+(19372./6561)*a+(-25360./2187)*b+(64448./6561)*c+(-212./729)*d);
        V k=h*f(t+h,y+(9017./3168)*a+(-355./33)*b+(46732./5247)*c+(49./176)*d+(-5103./18656)*e);
        V yn=y+(35./384)*a+(500./1113)*c+(125./192)*d+(-2187./6784)*e+(11./84)*k;
        V l=h*f(t+h,yn);
        V err=(71./57600)*a+(-71./16695)*c+(71./1920)*d+(-17253./339200)*e+(22./525)*k+(-1./40)*l;
        double top=0;
        for(int i=0;i<4;i++){
            if(!std::isfinite(yn[i]))return -1;
            top=std::max(top,std::abs(err[i])/(2e-10+2e-8*std::max(std::abs(y[i]),std::abs(yn[i]))));
        }
        if(top<=1){y=yn;t+=h;if(y[3]<=0.)return 1;}
        h*=std::clamp(.9*pow(std::max(1e-14,top),-.2),.15,5.);
        if(h<1e-13)return -1;
    }
    return -1;
}
#if defined(_WIN32)
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif
extern "C" EXPORT int endpoints(int m,const double* p,const double* pk,const double* mult,double daily,double mic,double* out){
    const double cl=pk[0],vc=pk[1],q=pk[2],vp=pk[3],fu=pk[4],inf=pk[5];
    double s=(cl+q)/vc+q/vp;
    double a=(s+sqrt(s*s-4*cl*q/(vc*vp)))*.5,b=s-a;
    double wa=fu/vc*(a-q/vp)/(a-b), wb=fu/vc-wa;
    double times[]={4,6,12,24},levels[]={0,.5,1,4,16};
    for(int i=0;i<53;i++){
        V y={0.,double(m==0||m==2),0.,log(1.e6)};
        Flow f{m,p,a,b};
        if(i<48){
            double xa=0,xb=0,tau=times[i%4],rate=mult[i/4]*daily*tau/(24.*inf);
            for(int j=0;j<2*int(24/tau);j++){
                double h=(j%2==0?inf:tau-inf),u=(j%2==0?rate:0.);
                double ta=wa*u/a,tb=wb*u/b;
                f.steady=ta+tb;f.ca=xa-ta;f.cb=xb-tb;
                int done=segment(f,y,h);if(done<0)return -1;if(done)break;
                xa=ta+f.ca*exp(-a*h);xb=tb+f.cb*exp(-b*h);
            }
        }else{
            f.steady=mic*levels[i-48];
            if(segment(f,y,24)<0)return -1;
        }
        out[i]=6.-std::max(y[3],0.)/log(10.);
    }
    return 0;
}
