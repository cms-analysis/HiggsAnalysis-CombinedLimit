#ifndef HiggsAnalysis_CombinedLimit_FitResultSampler_h
#define HiggsAnalysis_CombinedLimit_FitResultSampler_h

#include <vector>

#include "RooArgList.h"
#include "RooFitResult.h"
#include "TMatrixF.h"

/**
 * Samples the floating parameters of a fit result from its covariance matrix,
 * as RooFitResult::randomizePars() does and with the same random numbers, and
 * clips a value outside the range of its parameter to the range.
 * RooFitResult::randomizePars() does the same with ROOT < 6.40, but throws
 * with ROOT >= 6.40, where RooRealVar::setVal() no longer clips.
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
  TMatrixF lt_;
};

#endif
