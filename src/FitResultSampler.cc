#include "HiggsAnalysis/CombinedLimit/interface/FitResultSampler.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "RooRandom.h"
#include "RooRealVar.h"
#include "TMatrixDSym.h"
#include "TVectorF.h"

namespace {
  // How many uncertainties beyond its range a sampled value may be
  constexpr double kNumSigma = 3.;
  // How many samples are drawn before giving up
  constexpr unsigned kMaxAttempts = 100000;
}  // namespace

FitResultSampler::FitResultSampler(RooFitResult const& fit) {
  pars_.addClone(fit.floatParsFinal());
  int n = pars_.getSize();
  for (RooAbsArg* arg : pars_) {
    RooRealVar* par = static_cast<RooRealVar*>(arg);
    final_vals_.push_back(par->getVal());
    range_min_.push_back(par->getMin());
    range_max_.push_back(par->getMax());
    double margin = par->getAttribute("uniformPrior") ? 0. : kNumSigma * par->getError();
    lim_min_.push_back(par->getMin() - margin);
    lim_max_.push_back(par->getMax() + margin);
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
  std::vector<double> vals(n);
  for (unsigned attempt = 0;; ++attempt) {
    if (attempt == kMaxAttempts) {
      throw std::runtime_error("FitResultSampler: no sample within " + std::to_string(kNumSigma) +
                               " uncertainties of the ranges of the parameters in " + std::to_string(kMaxAttempts) +
                               " attempts");
    }
    TVectorF g(n);
    for (int k = 0; k < n; ++k) {
      g(k) = RooRandom::gaussian();
    }
    g *= lt_;
    bool inside = true;
    for (int k = 0; k < n; ++k) {
      vals[k] = final_vals_[k] + g(k);
      inside = inside && vals[k] >= lim_min_[k] && vals[k] <= lim_max_[k];
    }
    if (inside)
      break;
  }
  for (int k = 0; k < n; ++k) {
    RooRealVar* par = static_cast<RooRealVar*>(pars_.at(k));
    par->setRange(std::min(range_min_[k], vals[k]), std::max(range_max_[k], vals[k]));
    par->setVal(vals[k]);
  }
  return pars_;
}
