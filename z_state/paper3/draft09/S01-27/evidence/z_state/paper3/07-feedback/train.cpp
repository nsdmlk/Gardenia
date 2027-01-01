#include <cmath>
#include <cstdio>
#include <algorithm>
#include <cstdlib>
using namespace std;
const double r=1.9/sqrt(6.),d=.01904,q=4.365363490834583,F0=1-exp(-1.),sf=r*r/1021.7582426484306,ns=15200,nf=88400,ck=sf*16/M_PI*4*M_PI*1e-7*pow(M_PI,1.5)*d*110200/(r*5.51/(1.5*6.2)),U=.0165069851654196;
double f(double w){return sf*(-3/r-w/(2.44*1.9*1.9)+.5*sqrt(r/6.2)*(w/(w*w+.0001*r*r)+w/(w*w+28*.0004*r*r)-.000225*r*r/(w*w*w)));}
double k(double w){double z=w/d;return ck*(.07*z*z+(.34-.07*z*z)*.3*z)/(w*w);}
double peak; int countP;double gap;

double run(double delta,double p,double L,double chi,int mode,int prof,int n,double dt){
 double w0=U+delta,w=w0,Y[513],v[513],g[513],dep[513],j1=0,j2=0;
 peak=0;
 for(int i=0;i<n;i++){
 double x=(i+.5)/n;
 Y[i]=(prof==0?.00002:prof==1?.009:.05)*cos(M_PI*x/2);
 if(prof==2){
 Y[i]=0;for(int l=1;l<120;l+=2){double a=M_PI*l/2;Y[i]+=1.799*w0*cos(a*x)*exp(-4*chi*1e-5*a*a/(w0*w0))/(a*a);}
 }
 peak=max(peak,Y[i]);}
 int on=ceil(L/countP/dt),off=ceil(gap/dt),N=countP*on+(countP-1)*off;
 double power=p;
 for(int m=0;m<N+200;m++){
 bool fire=m%(on+off)<on;
 double h=m<N?(fire?L/countP/on:gap/off):1.e-5;
 p=fire?power:0;
 double wm=w+.5*h*(f(w)-k(w)*(j1+j2)),A=0;
 if(m<N){
 double b=mode?wm:w0,R=4*chi*n*n/(b*b)*h/2;
 double G=mode==2?(f(w)-k(w)*(j1+j2))/wm*h*n/4:0;
 for(int i=0;i<n;i++){
 double x=(i+.5)/n, a=-R+G*x,c=-R-G*x,diag=1+2*R;
 if(!i)diag+=a;
 if(i==n-1)diag-=c;
 double co=exp(-pow(x*b/(2*d),2))/(sqrt(M_PI)*d);
 dep[i]=co;double rhs=Y[i]+.5*h*p*q*co*(1-exp(-exp(8*Y[i])));
 if(i){diag-=a*g[i-1];rhs-=a*v[i-1];}
 g[i]=c/diag;v[i]=rhs/diag;
 }
 for(int i=n-1;i>=0;i--){
 if(i<n-1)v[i]-=g[i]*v[i+1];
 double e=exp(8*v[i]),z=exp(-e);
 A+=dep[i]*(1-z);
 Y[i]=2*v[i]-Y[i]+h*p*q*dep[i]*8*e*z*(v[i]-Y[i]);peak=max(peak,Y[i]);
 }
 A*=p*b/(n*F0);
 }
 double e1=-expm1(-ns*h),e2=-expm1(-nf*h),a=A*nf/(nf-ns)-j1,c=-A*ns/(nf-ns)-j2;
 double J=A-a*e1/(ns*h)-c*e2/(nf*h);
 j1+=a*e1;j2+=c*e2;
 wm=w+.5*h*(f(w)-k(w)*J);
 w+=h*(f(wm)-k(wm)*J);
 }
 return (w-U)*1e9;
}
int main(int argc,char**argv){
 if(argc!=3)return 1;int n=atoi(argv[1]);if(n<2||n>512)return 1;double dt=atof(argv[2])*1e-6;
 double p,L,chi;int mode,prof;
 while(scanf("%lf%lf%lf%d%d%d%lf",&p,&L,&chi,&mode,&prof,&countP,&gap)==7){gap*=1e-6;
 double x=.0206*p*L*1e-6,res=0;
 for(int i=0;i<8;i++){
 res=run(x,p,L*1e-6,chi,mode,prof,n,dt);
 if(abs(res)<1e-5)break;
 x-=res*1e-9;
 }
 if(abs(res)>.0001||n>512)return 2;
 printf("%.11g %.11g\n",x*1e9,100*peak);
 }
}

