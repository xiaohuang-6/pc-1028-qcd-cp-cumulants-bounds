#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int main(int argc,char**argv){
 int id=atoi(argv[1]),t=atoi(argv[2]),N=argc>4?12:((id==15326||id==15336)?96:512);
 vector<string> rows(N*N);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<N*N;i++){
   double x=(i%N+.5)/N,y=(i/N+.5)/N,V=32<<t;
   double a=1.2*(x-.5),b=1.,h=.2*(y-.5),c=0,extra=0;
   int power=0;
   switch(id){
    case 3739:b=2*y-1;h=0;power=3;break;
    case 12131:b=1;power=3;h=.04*y*y;break;
    case 8940:c=.65;h=.08*y;break;
    case 3742:c=.85;h=exp(-3.-7*y); break;
    case 2009:b=-.8+.5*(y-.5);h=.025;break;
    case 194:a=.3-.6*y*y;h=x-.5-.2*y*y;break;
    case 1028:b=.5-1.5*y*y;h=.015;a+=.12*y*y;break;
    case 8491:h=.02*(y-.5);b=.7;break;
    case 8502:h=0;a=.35*(x-.15);break;
    case 15326:case 15336: a=.02+.3*pow(2*x-1,2); h=.22*(x-.5);break;
    default:abort();
   }
   // Integrate the uniform sextic order parameter with a stable log weight.
   int bins=argc>4?256:2048;
   double maxl=-1e300,Z=0,M=0,M2=0,M3=0,M4=0,real=0,imag=0;
   auto phi=[&](double z){return -V*(z*z*(a*.5+z*(-c/3+z*(b*.25+z*z/6)))-h*z);};
   for(int j=0;j<bins;j++)maxl=max(maxl,phi(5.*(j+.5)/bins-2.5));
   for(int j=0;j<bins;j++){
     double z=5.*(j+.5)/bins-2.5,w=exp(phi(z)-maxl);
     if(power)w*=pow(abs(z),power);
     Z+=w;M+=w*z;M2+=w*z*z;M3+=w*z*z*z;M4+=w*z*z*z*z;
     if(id==8502){real+=w*cos(V*.4*y*z);imag+=w*sin(V*.4*y*z);}
   }
   M/=Z;M2/=Z;M3/=Z;M4/=Z;
   double var=M2-M*M,k4=M4-4*M3*M+6*M2*M*M-3*pow(M,4)-3*var*var;
   if(id==8502)extra=real/Z;
   if(id==15326||id==15336){
     // Critical slowing by overdamped relaxation of each mode trajectory.
     mt19937_64 g(20000000ULL*id+t*1000000+i);
     normal_distribution<double> norm;
     double S[4]={};int samples=argc>4?8:512;
     for(int q=0;q<samples;q++){
       double z=-.55;
       for(int j=0;j<256;j++){
         double u=j/255.,aa=a+.6*(1-u)*(1-u),hh=h-.25*(1-u);
         double dt=.12/(1+(1+t)*y/(aa+.05));
         z+=dt*(hh-aa*z-z*z*z*(b+z*z))+sqrt(2*dt/V)*norm(g);
       }
       double r=z;
       for(int l=0;l<4;l++){S[l]+=r/samples;r*=z;}
     }
     double w=S[1]-S[0]*S[0];
     extra=id==15326?V*w:S[3]-4*S[2]*S[0]+6*S[1]*pow(S[0],2)-3*pow(S[0],4)-3*w*w;
   }
   ostringstream o;o<<setprecision(11)<<"["<<x<<","<<y<<","<<a<<","<<b<<","<<c<<","<<h<<","<<M<<","<<var*V<<","<<k4<<","<<1-M4/(3*M2*M2)<<","<<extra<<"]";
   rows[i]=o.str();
 }
 ofstream o(argv[3]);o<<"{\"pc\":"<<id<<",\"V\":"<<(32<<t)<<",\"columns\":\"x y a b c h mean susceptibility cumulant4 Binder extra\",\"rows\":[";
 for(int i=0;i<N*N;i++)o<<(i?",":"")<<rows[i];o<<"]}";
}
