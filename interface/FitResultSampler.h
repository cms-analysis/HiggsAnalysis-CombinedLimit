#ifndef HiggsAnalysis_CombinedLimit_FitResultSampler_h
#define HiggsAnalysis_CombinedLimit_FitResultSampler_h

#include <vector>

#include "RooArgList.h"
#include "RooFitResult.h"
#include "TMatrixF.h"

/**
 * Samples the floating parameters of a fit result from its covariance matrix,
 * as RooFitResult::randomizePars() does and with the same random numbers.
 *
 * A value outside the range of its parameter is not clipped to the range, as
 * randomizePars() does with ROOT < 6.38 (with ROOT >= 6.38 it throws). Up to
 * three times the uncertainty of the parameter in the fit result beyond its
 * range, the range of the copy of the parameter that holds the value is
 * widened to the value. A sample with a value further out is drawn again.
 * The range of a parameter with the attribute "uniformPrior", which
 * text2workspace gives to lnU and shapeU nuisances, is the support of its
 * prior and is never widened: a sample with a value outside it is drawn again.
 */
class FitResultSampler {
public:
  explicit FitResultSampler(RooFitResult const& fit);
  FitResultSampler(FitResultSampler const&) = delete;
  FitResultSampler& operator=(FitResultSampler const&) = delete;
  /// Draw a sample, and return the parameters with the sampled values
  RooArgList const& Sample();
  /// The parameters, with the values of the last sample
  RooArgList const& Parameters() const { return pars_; }

private:
  RooArgList pars_;
  std::vector<double> final_vals_;
  // The ranges of the parameters, and how far a sampled value may be
  std::vector<double> range_min_, range_max_, lim_min_, lim_max_;
  TMatrixF lt_;
};

#endif
