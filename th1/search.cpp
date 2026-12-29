// Exploratory floating-point scan only. Positive-sign Fourier transform.
#include <Eigen/Dense>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <vector>
#include <complex>
#include <algorithm>
using namespace Eigen;
using namespace std;
using Z=complex<double>;
using Mat=Matrix<double,Dynamic,Dynamic,RowMajor>;
Mat table(int n,int m,double h,double a){
    Mat p(n,m);
    for(int k=0;k<m;k++){
        double t=k*h*a;
        for(int i=0;i<n;i++){
            int l=i+3;
            double f=k?cyl_bessel_j(l,t)/(t*t*t):(l==3?1./48:0);
            p(i,k)=a*a*a*sqrt(2.*l)*f;
        }
    }
    return p;
}
struct Response {
    MatrixXd P,C;
    Response(const Mat&A,const Mat&B,double h,double s){
        int n=A.rows(),m=A.cols();
        P=C=MatrixXd::Zero(n,n);
        for(int k=0;k<m;k++){
            double z=k*h;
            Z w=(45*h*(k?1:.5))*exp(Z(0,z))*Z(1-z*z/3,-z);
            double trig[]={cos(z*s),sin(z*s),-cos(z*s),-sin(z*s)};
            for(int i=0;i<n;i++)for(int j=0;j<n;j++){
                double q=A(i,k)*B(j,k)*trig[(j-i+4*n)%4];
                P(i,j)+=q*w.real(); C(i,j)+=q*w.imag();
            }
        }
    }
    double best(bool print=false){
        double top=0,tt=0;VectorXd U,V;
        for(double start:{0.,1.4,-1.2}){
            double theta=start;
            for(int k=0;k<15;k++){
                MatrixXd M=cos(theta)*P+sin(theta)*C;
                VectorXd u=VectorXd::Ones(M.rows()),v;
                for(int l=0;l<25;l++){v=(M.transpose()*u).normalized();u=(M*v).normalized();}
                Z q(u.dot(P*v),u.dot(C*v));
                if(abs(q)>top){top=abs(q);tt=arg(q); U=u;V=v;}
                if(abs(theta-arg(q))<1e-12)break;
                theta=arg(q);
            }
        }
        if(print)cout<<"optimized ratio "<<top<<" direction "<<tt<<"\nA "<<(U/U(0)).transpose()<<"\nB "<<(V/V(0)).transpose()<<"\n";
        return top;
    }
};
int main(){
    cout<<setprecision(12);
    double r=1.189;
    for(int n:{3,7,13,23}){
        double h=.08; int m=5001;
        for(int k=0;k<5;k++){
            Mat A=table(n,m,h,r);
            Response R(A,A,h,0);
            double j=R.best(k==4);
            if(k==4)cout<<"n "<<n<<" t "<<2*r<<"\n";
            r*=pow(j,-.24);
        }
    }
    double h=.14; int m=1081,n=10;
    cout<<"columns s: 0 .01 .05 .1 .2 .5 .8 1 1.2 1.4 1.8 2.4 3\n";
    double one=0,both=0;
    for(double x:{0.,.01,.03,.1,.2,.3,.5,.75,1.,1.4}){
        auto A=table(n,m,h,r*exp(x)),B=table(n,m,h,r*exp(-x));
        cout<<"x "<<x;
        for(double s:{0.,.01,.05,.1,.2,.5,.8,1.,1.2,1.4,1.8,2.4,3.0}){
            Response R(A,B,h,s);
            cout<<"  "<<R.best();
            // Setting the e0 coefficient to zero forces zero integral,
            // so that each nonzero real continuous pulse changes sign.
            auto L=R;
            L.P.row(0).setZero(); L.C.row(0).setZero();
            one=max(one,L.best());
            L.P.col(0).setZero(); L.C.col(0).setZero();
            both=max(both,L.best());
            R.P.col(0).setZero(); R.C.col(0).setZero();
            one=max(one,R.best());
        }
        cout<<"\n";
        if(x==.2){ Response R(A,B,h,.5); R.best(true); }
    }
    cout<<"largest sampled ratios under mean-zero constraint on at least one, or on both: "<<one<<" "<<both<<"\n";
    // Higher resolution search for the integers used by the verifiers.
    r=1.18873229;
    for(int size:{45,81}){
        for(int k=0;k<2;k++){
            Mat A=table(size,9601,.075,r);
            Response R(A,A,.075,0);
            double j=R.best(k==1);
            if(k==1)cout<<"n "<<size<<" t "<<2*r<<"\n";
            r*=pow(j,-.24);
        }
    }
    return 0;
}
