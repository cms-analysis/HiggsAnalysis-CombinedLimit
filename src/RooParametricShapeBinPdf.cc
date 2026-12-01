//---------------------------------------------------------------------------
#include "RooFit.h"

#include <TMath.h>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <math.h>

#include "../interface/RooParametricShapeBinPdf.h"
#include "RooRealVar.h"
#include "RooRealVarSharedProperties.h"
#include "RooArgList.h"

using namespace std;
using namespace RooFit;

#if ROOT_VERSION_CODE < ROOT_VERSION(6,24,0)
// This (and its later uses) is a performance patch for older root versions
namespace {
  class RooRealVarSharedPropertiesSmart : public RooRealVarSharedProperties {
    public:
      void setHashTableSize(int size) { _altBinning.setHashTableSize(size); }
      int getHashTableSize() const { return _altBinning.getHashTableSize(); }
  };
  class RooRealVarSmart : public RooRealVar {
    public:
      void setHashTableSize(int size) { ((RooRealVarSharedPropertiesSmart*)sharedProp().get())->setHashTableSize(size); }
      int getHashTableSize() const { return ((RooRealVarSharedPropertiesSmart*)sharedProp().get())->getHashTableSize(); }
  };
}
#endif

ClassImp(RooParametricShapeBinPdf)
//---------------------------------------------------------------------------

RooParametricShapeBinPdf::RooParametricShapeBinPdf(const char *name, const char *title, RooAbsReal& _pdf, 
			       RooAbsReal& _x, RooArgList& _pars, const TH1 &_shape ) : RooAbsPdf(name, title), 
  x("x", "x Observable", this, _x),
  pars("pars","pars",this),
  mypdf("mypdf","mypdf", this, _pdf),
  myintegrals("myintegrals","myintegrals",this),
  xBins(0),
  xMax(0),
  xMin(0)
{
  memset(&xArray, 0, sizeof(xArray));
  pars.add(_pars);
  setTH1Binning(_shape);
  RooAbsReal* myintegral;

  RooRealVar x_rrv = dynamic_cast<const RooRealVar &>(x.arg());
#if ROOT_VERSION_CODE < ROOT_VERSION(6,24,0)
  //modify x to use hash table for range lookup
  RooRealVarSmart* x_smart(static_cast<RooRealVarSmart*>(&x_rrv));
  x_smart->setHashTableSize(1);
#endif

  RooArgList obs{*x};
  for (Int_t iBin=0; iBin<xBins; iBin++){
    std::string rangeName  = Form("%s_%s_range_bin%d", GetName(), x.GetName(), iBin);
    if (!x.arg().hasRange(rangeName.c_str())) {
      Double_t xLow = xArray[iBin];
      Double_t xHigh = xArray[iBin+1];
      x_rrv.setRange(rangeName.c_str(),xLow,xHigh);
    } 
    myintegral = getPdf()->createIntegral(obs,Range(rangeName.c_str()));
    myintegrals.add(*myintegral);
  }
  //last one is full integral (no range); kept for compatibility, analyticalIntegral() sums the bins
  myintegral = getPdf()->createIntegral(obs);
  myintegrals.add(*myintegral);
}
//---------------------------------------------------------------------------
RooParametricShapeBinPdf::RooParametricShapeBinPdf(const RooParametricShapeBinPdf& other, const char* name) : RooAbsPdf(other, name), 
   x("x", this, other.x),
   pars("pars",this,other.pars),
   mypdf("mypdf",this,other.mypdf),
   myintegrals("myintegrals",this,other.myintegrals),
   xBins(other.xBins),
   xMax(other.xMax),
   xMin(other.xMin)
{
  //memset(&xArray, 0, sizeof(xArray));
  for (Int_t i=0; i<xBins+1; i++){
    xArray[i] = other.xArray[i];
  }
}
//---------------------------------------------------------------------------
void RooParametricShapeBinPdf::setTH1Binning(const TH1 &_Hnominal){
  xBins = _Hnominal.GetXaxis()->GetNbins();
  xMin = _Hnominal.GetXaxis()->GetBinLowEdge(1);
  xMax = _Hnominal.GetXaxis()->GetBinUpEdge(xBins);
  memset(&xArray, 0, sizeof(xArray));
  for (Int_t i=0; i<xBins+1; i++){
    xArray[i] =  _Hnominal.GetXaxis()->GetBinLowEdge(i+1);
  }
}
//---------------------------------------------------------------------------
/// Return the parametric p.d.f
RooAbsPdf* RooParametricShapeBinPdf::getPdf() const {
  return mypdf ? ((RooAbsPdf*)mypdf.absArg()) : 0 ;
}
//---------------------------------------------------------------------------
/// Return the bin-by-bin integrals
RooAbsReal* RooParametricShapeBinPdf::getIntegral(int index) const {
  return myintegrals.at(index) ? ((RooAbsReal*)myintegrals.at(index)) : 0;
}
//---------------------------------------------------------------------------
/// Integral of the parametric p.d.f over bin iBin
Double_t RooParametricShapeBinPdf::binIntegral(Int_t iBin) const {
  // check again if x variable has the right range already defined
  // needed when combining multiple workspaces, and taking variable x from only one of them!
  std::string rangeName  = Form("%s_%s_range_bin%d", GetName(), x.GetName(), iBin);
  if (!x.arg().hasRange(rangeName.c_str())) {
    RooRealVar x_rrv = dynamic_cast<const RooRealVar &>(x.arg());

#if ROOT_VERSION_CODE < ROOT_VERSION(6,24,0)
    //modify x to use hash table for range lookup
    RooRealVarSmart* x_smart(static_cast<RooRealVarSmart*>(&x_rrv));
    if(x_smart->getHashTableSize()==0) x_smart->setHashTableSize(1);
#endif

    Double_t xLow = xArray[iBin];
    Double_t xHigh = xArray[iBin+1];
    x_rrv.setRange(rangeName.c_str(),xLow,xHigh);
  }
  return getIntegral(iBin)->getVal();
}
//---------------------------------------------------------------------------
Double_t RooParametricShapeBinPdf::evaluate() const {
  Double_t integral = 0.0;
  Int_t iBin;
  for (iBin = 0; iBin < xBins; iBin++) {
    if (x >= xArray[iBin] && x < xArray[iBin + 1])
      break;
  }

  if (iBin < 0 || iBin >= xBins) {
    //cout << "in bin " << iBin << " which is outside of range" << endl;
    return 0.0;
  }

  Double_t xLow = xArray[iBin];
  Double_t xHigh = xArray[iBin + 1];

  integral = binIntegral(iBin) / (xHigh - xLow);

  if (integral>0.0) {
    return integral;
  } else
    return 0;
}

// //---------------------------------------------------------------------------
Int_t RooParametricShapeBinPdf::getAnalyticalIntegral(RooArgSet& allVars, RooArgSet& analVars, const char* rangeName) const{
  if (matchArgs(allVars, analVars, x)) return 1;
  return 0;
}

// //---------------------------------------------------------------------------
Double_t RooParametricShapeBinPdf::analyticalIntegral(Int_t code, const char* rangeName) const{
  if (code != 1) {
    cout << "WARNING IN RooParametricShapeBinPdf: integration code is not correct" << endl;
    cout << "                           what are you integrating on?" << endl;
    return 1.0;
  }

  // The p.d.f is the step function returned by evaluate(): in each bin, the
  // integral of the parametric p.d.f over the bin divided by the bin width, and
  // zero outside the bins. Its integral over a range is therefore the sum of the
  // bin integrals, each weighted by the fraction of the bin inside the range.
  // This matches evaluate() exactly, unlike a separate integral of the
  // parametric p.d.f, which also counts any part of x outside the bins.
  Double_t xRangeMin = x.min(rangeName);
  Double_t xRangeMax = x.max(rangeName);

  Double_t integral = 0.0;
  for (Int_t iBin = 0; iBin < xBins; iBin++) {
    Double_t xLow = xArray[iBin];
    Double_t xHigh = xArray[iBin + 1];
    Double_t overlap = std::min(xHigh, xRangeMax) - std::max(xLow, xRangeMin);
    if (overlap > 0) {
      integral += std::max(binIntegral(iBin), 0.0) * overlap / (xHigh - xLow);
    }
  }
  return integral;
}
// //---------------------------------------------------------------------------

