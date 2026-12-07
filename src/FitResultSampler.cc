#include "HiggsAnalysis/CombinedLimit/interface/FitResultSampler.h"

#include <algorithm>
#include <cmath>

#include "RooRandom.h"
#include "RooRealVar.h"
#include "TMatrixDSym.h"
#include "TVectorF.h"

FitResultSampler::FitResultSampler(RooFitResult const& fit) {
  pars_.addClone(fit.floatParsFinal());
  int n = pars_.getSize();
  for (RooAbsArg* arg : pars_) {
    final_vals_.push_back(static_cast<RooRealVar*>(arg)->getVal());
  }
  // As in RooFitResult::randomizePars(): the upper-triangular matrix L with
  // Lt * L equal to the covariance matrix, in single precision
  TMatrixDSym const& cov = fit.covarianceMatrix();
  TMatrixF l(n, n);
  for (int i = 0; i < n; ++i) {
    l(i, i) = cov(i, i);
    for (int k = 0; k < i; ++k) {
      double tmp = l(k, i);
      l(i, i) -= tmp * tmp;
    }
    l(i, i) = std::sqrt(l(i, i));
    for (int j = i + 1; j < n; ++j) {
      l(i, j) = cov(i, j);
      for (int k = 0; k < i; ++k) {
        l(i, j) -= l(k, i) * l(k, j);
      }
      l(i, j) /= l(i, i);
    }
  }
  lt_.ResizeTo(n, n);
  lt_.Transpose(l);
}

RooArgList const& FitResultSampler::Sample() {
  int n = pars_.getSize();
  TVectorF g(n);
  for (int k = 0; k < n; ++k) {
    g(k) = RooRandom::gaussian();
  }
  g *= lt_;
  for (int k = 0; k < n; ++k) {
    RooRealVar* par = static_cast<RooRealVar*>(pars_.at(k));
    par->setVal(std::clamp(final_vals_[k] + g(k), par->getMin(), par->getMax()));
  }
  return pars_;
}
