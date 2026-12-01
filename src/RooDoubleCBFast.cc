#include "../interface/RooDoubleCBFast.h"

#if COMBINE_ROODOUBLECBFAST_FROM_ROOCRYSTALBALL

#include "RooAbsReal.h"
#include "RooRealProxy.h"
#include "RooArgProxy.h"
#include "TClass.h"
#include "TRefArray.h"

using namespace RooFit;

ClassImp(RooDoubleCBFast)

    RooDoubleCBFast::RooDoubleCBFast(const char* name,
                                     const char* title,
                                     RooAbsReal& _x,
                                     RooAbsReal& _mean,
                                     RooAbsReal& _width,
                                     RooAbsReal& _alpha1,
                                     RooAbsReal& _n1,
                                     RooAbsReal& _alpha2,
                                     RooAbsReal& _n2)
    : RooCrystalBall(name, title, _x, _mean, _width, _alpha1, _n1, _alpha2, _n2) {}

void RooDoubleCBFast::migrateFromV1(RooAbsReal& x,
                                    RooAbsReal& mean,
                                    RooAbsReal& width,
                                    RooAbsReal& alpha1,
                                    RooAbsReal& n1,
                                    RooAbsReal& alpha2,
                                    RooAbsReal& n2) {
  auto* cbClass = TClass::GetClass("RooCrystalBall");
  auto* proxyClass = TClass::GetClass("RooArgProxy");

  char* base = reinterpret_cast<char*>(this);

  // RooArgProxy field offsets
  auto ownerOff = proxyClass->GetDataMemberOffset("_owner");
  auto argOff = proxyClass->GetDataMemberOffset("_arg");
  auto valServOff = proxyClass->GetDataMemberOffset("_valueServer");
  auto shpServOff = proxyClass->GetDataMemberOffset("_shapeServer");
  auto isFundOff = proxyClass->GetDataMemberOffset("_isFund");

  // Set up an inline RooRealProxy: poke its RooArgProxy fields directly.
  // The proxy was default-constructed (_owner=nullptr, _arg=nullptr) so
  // we fill the fields without triggering registerProxy/addServer.
  auto setupProxy = [&](const char* member, const char* pName, const char* pTitle, RooAbsReal& arg) {
    char* p = base + cbClass->GetDataMemberOffset(member);
    reinterpret_cast<TNamed*>(p)->SetNameTitle(pName, pTitle);
    *reinterpret_cast<RooAbsArg**>(p + ownerOff) = this;
    *reinterpret_cast<RooAbsArg**>(p + argOff) = &arg;
    *reinterpret_cast<bool*>(p + valServOff) = true;
    *reinterpret_cast<bool*>(p + shpServOff) = false;
    *reinterpret_cast<bool*>(p + isFundOff) = arg.isFundamental();
    _proxyList.Add(reinterpret_cast<TObject*>(p));
  };

  setupProxy("x_", "x", "Dependent", x);
  setupProxy("x0_", "x0", "X0", mean);
  setupProxy("sigmaL_", "sigmaL", "Left Sigma", width);
  setupProxy("sigmaR_", "sigmaR", "Right Sigma", width);
  setupProxy("alphaL_", "alphaL", "Left Alpha", alpha1);
  setupProxy("nL_", "nL", "Left Order", n1);

  // For unique_ptr<RooRealProxy> members: allocate on the heap,
  // poke fields, then assign to the unique_ptr.
  auto setupUPtr = [&](const char* member, const char* pName, const char* pTitle, RooAbsReal& arg) {
    auto* uptr = reinterpret_cast<std::unique_ptr<RooRealProxy>*>(base + cbClass->GetDataMemberOffset(member));
    auto* proxy = new RooRealProxy();
    char* p = reinterpret_cast<char*>(static_cast<RooArgProxy*>(proxy));
    proxy->SetNameTitle(pName, pTitle);
    *reinterpret_cast<RooAbsArg**>(p + ownerOff) = this;
    *reinterpret_cast<RooAbsArg**>(p + argOff) = &arg;
    *reinterpret_cast<bool*>(p + valServOff) = true;
    *reinterpret_cast<bool*>(p + shpServOff) = false;
    *reinterpret_cast<bool*>(p + isFundOff) = arg.isFundamental();
    _proxyList.Add(static_cast<TObject*>(proxy));
    uptr->reset(proxy);
  };

  setupUPtr("alphaR_", "alphaR", "Right Alpha", alpha2);
  setupUPtr("nR_", "nR", "Right Order", n2);

  // Replace the stale ioEvoList entry (contains TRefs to v1 proxies that
  // don't exist in the v2 layout) with an empty one. This prevents
  // ioStreamerPass2Finalize from crashing on unresolvable TRefs.
  RooAbsArg::addToIoEvoList(this, TRefArray());
}

#else  // ROOT < 6.38.02: original standalone implementation.

#include "TMath.h"
#include <cmath>
#include <iostream>
#include <math.h>

#include "RooRealVar.h"
#include "RooRealConstant.h"
#include "./MathHeaders.h"

using namespace RooFit;

 ClassImp(RooDoubleCBFast) 

 RooDoubleCBFast::RooDoubleCBFast(){}

 RooDoubleCBFast::RooDoubleCBFast(const char *name, const char *title, 
                    RooAbsReal& _x,
                    RooAbsReal& _mean,
                    RooAbsReal& _width,
                    RooAbsReal& _alpha1,
                    RooAbsReal& _n1,
                    RooAbsReal& _alpha2,
                    RooAbsReal& _n2
                    ) :
   RooAbsPdf(name,title), 
   x("x","x",this,_x),
   mean("mean","mean",this,_mean),
   width("width","width",this,_width),
   alpha1("alpha1","alpha1",this,_alpha1),
   n1("n1","n1",this,_n1),
   alpha2("alpha2","alpha2",this,_alpha2),
   n2("n2","n2",this,_n2)
 { 
 } 


 RooDoubleCBFast::RooDoubleCBFast(const RooDoubleCBFast& other, const char* name) :  
   RooAbsPdf(other,name), 
   x("x",this,other.x),
   mean("mean",this,other.mean),
   width("width",this,other.width),
   alpha1("alpha1",this,other.alpha1),
   n1("n1",this,other.n1),
   alpha2("alpha2",this,other.alpha2),
   n2("n2",this,other.n2)

 { 
 } 
 
 double RooDoubleCBFast::evaluate() const 
 { 
   double t = (x-mean)*my_inv(width);
   double val = -99.;
   if(t>-alpha1 && t<alpha2){
     val = my_exp(-0.5*t*t);
   }else if(t<=-alpha1){
     double alpha1invn1 = alpha1*my_inv(n1);
     val = my_exp(-0.5*alpha1*alpha1)*gbrmath::fast_pow(1. - alpha1invn1*(alpha1+t), -n1);
     
//      double n1invalpha1 = n1*vdt::fast_inv(fabs(alpha1));
//      double A1 = gbrmath::fast_pow(n1invalpha1,n1)*vdt::fast_exp(-alpha1*alpha1/2.);
//      double B1 = n1invalpha1-fabs(alpha1);
//      val = A1*gbrmath::fast_pow(B1-t,-n1);
   }else if(t>=alpha2){
     double alpha2invn2 = alpha2*my_inv(n2);
     val = my_exp(-0.5*alpha2*alpha2)*gbrmath::fast_pow(1. - alpha2invn2*(alpha2-t), -n2);     
     
//      double n2invalpha2 = n2*vdt::fast_inv(fabs(alpha2));
//      double A2 = gbrmath::fast_pow(n2invalpha2,n2)*vdt::fast_exp(-alpha2*alpha2/2.);
//      double B2 = n2invalpha2-fabs(alpha2);
//      val = A2*gbrmath::fast_pow(B2+t,-n2);
   }//else{
     //cout << "ERROR evaluating range..." << endl;
     
   if (!std::isnormal(val)) {
     printf("bad val: x = %5f, t = %5f, mean = %5f, sigma = %5f, alpha1 = %5f, n1 = %5f, alpha2 = %5f, n2 = %5f\n",double(x), t, double(mean),double(width),double(alpha1),double(n1),double(alpha2), double(n2));
     printf("val = %5f\n",val);
   }
     
   return val;
   //return std::max(double(std::numeric_limits<float>::min()),val);
   //return std::max(1e-3,val);
   //}
    
 } 

 Int_t RooDoubleCBFast::getAnalyticalIntegral(RooArgSet& allVars, RooArgSet& analVars, const char* range) const 
 {
   if (matchArgs(allVars,analVars,x)) return 1;
   return 0;
 }

 Double_t RooDoubleCBFast::analyticalIntegral(Int_t code, const char* rangeName) const 
 {
   assert(code==1) ;
 
   double central=0;
   double left=0;
   double right=0;
   
   double xmin = x.min(rangeName);
   double xmax = x.max(rangeName);
   
   //printf("xmin = %5e, xmax = %5e\n",xmin,xmax);
   
   //bool isfullrange = xmin<=-RooNumber::infinity() && xmax>=RooNumber::infinity();
 
   static const double rootPiBy2 = sqrt(atan2(0.0,-1.0)/2.0);
   static const double invRoot2 = 1.0/sqrt(2);   
   
   double invwidth = my_inv(width);
   
   double tmin = (xmin-mean)*invwidth;
   double tmax = (xmax-mean)*invwidth;
   
   bool isfullrange = (tmin<-1000. && tmax>1000.);
   
   //compute gaussian contribution
   double central_low =std::max(xmin,mean - alpha1*width );
   double central_high=std::min(xmax,mean + alpha2*width );
   
   double tcentral_low = (central_low-mean)*invwidth;
   double tcentral_high = (central_high-mean)*invwidth;
   if(central_low < central_high)  {// is the gaussian part in range?
     central = rootPiBy2*width*(TMath::Erf(tcentral_high*invRoot2)-TMath::Erf(tcentral_low*invRoot2));
   }
   //compute left tail;
   if (isfullrange  && (n1-1.0)>1.e-5) {
    left = width*my_exp(-0.5*alpha1*alpha1)*n1*my_inv(alpha1*(n1-1.)); 
   }
   else {
  
    double left_low=xmin;
    double left_high=std::min(xmax,mean - alpha1*width);
    double thigh = (left_high-mean)*invwidth;
    
    if(left_low < left_high){ //is the left tail in range?
     double n1invalpha1 = n1*my_inv(fabs(alpha1));
      if(fabs(n1-1.0)>1.e-5) {
	double invn1m1 = my_inv(n1-1.);
        double leftpow = gbrmath::fast_pow(n1invalpha1, n1);
        // For large n1, (n1/alpha1)^n1 overflows: then write the product as one power, whose base is <= 1 in the tail
        bool leftpowFinite = std::isfinite(leftpow);
        double left0 = width * my_exp(-0.5 * alpha1 * alpha1) * invn1m1;
        double left1, left2;

        if (xmax > (mean - alpha1 * width))
          left1 = n1invalpha1;
        else
          left1 = leftpowFinite
                      ? leftpow * gbrmath::fast_pow(n1invalpha1 - alpha1 - thigh, 1. - n1)
                      : n1invalpha1 * gbrmath::fast_pow(n1invalpha1 / (n1invalpha1 - alpha1 - thigh), n1 - 1.);

        if (tmin < -1000.)
          left2 = 0.;
        else
          left2 = leftpowFinite ? leftpow * gbrmath::fast_pow(n1invalpha1 - alpha1 - tmin, 1. - n1)
                                : n1invalpha1 * gbrmath::fast_pow(n1invalpha1 / (n1invalpha1 - alpha1 - tmin), n1 - 1.);

        left = left0 * (left1 - left2);

        //left = width*vdt::fast_exp(-0.5*alpha1*alpha1)*invn1m1*(n1invalpha1 -  gbrmath::fast_pow( gbrmath::fast_pow(n1invalpha1,-n1*invn1m1)*(n1invalpha1 - alpha1 - tmin), 1.-n1)) ;
        //left = width*vdt::fast_exp(-0.5*alpha1*alpha1)*invn1m1*(n1invalpha1 -  gbrmath::fast_pow( gbrmath::fast_pow(n1invalpha1,-n1*invn1m1)*(n1invalpha1 - alpha1 - tmin), 1.-n1)) ;
        //left = A1*vdt::fast_inv(-n1+1.0)*width*(gbrmath::fast_pow(B1-(left_low-mean)*invwidth,-n1+1.)-gbrmath::fast_pow(B1-(left_high-mean)*invwidth,-n1+1.));
      }
      else {
	double A1 = gbrmath::fast_pow(n1invalpha1,n1)*my_exp(-0.5*alpha1*alpha1);
	double B1 = n1invalpha1-fabs(alpha1);	
	left = A1*width*(my_log(B1-(left_low-mean)*invwidth) - my_log(B1-(left_high-mean)*invwidth) );
      }
    }
   }
 
   //compute right tail;
   if (isfullrange && (n2-1.0)>1.e-5) {
     right = width*my_exp(-0.5*alpha2*alpha2)*n2*my_inv(alpha2*(n2-1.));
   }
   else {    
    double right_low=std::max(xmin,mean + alpha2*width);
    double right_high=xmax;
    double tlow = (right_low - mean)*invwidth;
    
    if(right_low < right_high){ //is the right tail in range?
      double n2invalpha2 = n2*my_inv(fabs(alpha2)); 
      if(fabs(n2-1.0)>1.e-5) {
	double invn2m2 = my_inv(n2-1.);
        double rightpow = gbrmath::fast_pow(n2invalpha2, n2);
        // For large n2, (n2/alpha2)^n2 overflows: then write the product as one power, whose base is <= 1 in the tail
        bool rightpowFinite = std::isfinite(rightpow);
        double right0 = width * my_exp(-0.5 * alpha2 * alpha2) * invn2m2;
        double right1, right2;

        if (xmin < (mean + alpha2 * width))
          right1 = n2invalpha2;
        else
          right1 = rightpowFinite
                       ? rightpow * gbrmath::fast_pow(n2invalpha2 - alpha2 + tlow, 1. - n2)
                       : n2invalpha2 * gbrmath::fast_pow(n2invalpha2 / (n2invalpha2 - alpha2 + tlow), n2 - 1.);

        if (tmax > 1000.)
          right2 = 0.;
        else
          right2 = rightpowFinite
                       ? rightpow * gbrmath::fast_pow(n2invalpha2 - alpha2 + tmax, 1. - n2)
                       : n2invalpha2 * gbrmath::fast_pow(n2invalpha2 / (n2invalpha2 - alpha2 + tmax), n2 - 1.);

        right = right0 * (right1 - right2);

        //right = A2*vdt::fast_inv(-n2+1.0)*width*(gbrmath::fast_pow(B2+(right_high-mean)*invwidth,-n2+1.)-gbrmath::fast_pow(B2+(right_low-mean)*invwidth,-n2+1.));
      }
      else {
	double A2 = gbrmath::fast_pow(n2invalpha2,n2)*my_exp(-0.5*alpha2*alpha2);
	double B2 = n2invalpha2-fabs(alpha2);
	right = A2*width*(my_log(B2+(right_high-mean)*invwidth) - my_log(B2+(right_low-mean)*invwidth) );
      }
    }
   }
   
   double sum = left + central + right;
   
   //if (!std::isnormal(left) || !std::isnormal(central) || !std::isnormal(right)) {
   if (!std::isnormal(sum)) {
     printf("bad int: mean = %5f, sigma = %5f, alpha1 = %5f, n1 = %5f, alpha2 = %5f, n2 = %5f\n",double(mean),double(width),double(alpha1),double(n1),double(alpha2), double(n2));
     //printf("left = %5f, central = %5f, right = %5f, A1 = %5f, B1 = %5f, A2 = %5f, B2 = %5f, integral = %5f\n",left,central,right,A1,B1,A2,B2,left+central+right);
     printf("left = %5f, central = %5f, right = %5f, integral = %5f\n",left,central,right,sum);
   }
     
   return sum;
 
 }

#endif  // COMBINE_ROODOUBLECBFAST_FROM_ROOCRYSTALBALL
