#ifndef CombineMathFuncs_h
#define CombineMathFuncs_h

#include <RooAbsReal.h>
#include <RooArgList.h>
#include <RooArgSet.h>
#include <RooConstVar.h>
#include <RtypesCore.h>

#include <cmath>

namespace RooFit {
namespace Detail {
namespace MathFuncs {

inline double smoothStepFunc(double x, double smoothRegion)
{
   if (std::abs(x) >= smoothRegion)
      return x > 0 ? +1 : -1;
   double xnorm = x / smoothRegion;
   double xnorm2 = xnorm * xnorm;
   return 0.125 * xnorm * (xnorm2 * (3. * xnorm2 - 10.) + 15);
}

inline void fastVerticalInterpHistPdf2(int nBins, int nCoefs, double const *coefs, double const *nominal,
                                       double const *binWidth, double const *morphsSum, double const *morphsDiff,
                                       double smoothRegion, double *out)
{
   for (int iBin = 0; iBin < nBins; ++iBin) {
      out[iBin] = nominal[iBin];
   }

   double normSum = 0.0;

   for (int iBin = 0; iBin < nBins; ++iBin) {
      // apply all morphs one by one
      for (int iCoef = 0; iCoef < nCoefs; ++iCoef) {
         double const *sum = morphsSum + iCoef * nBins;
         double const *diff = morphsDiff + iCoef * nBins;
         double x = coefs[iCoef];
         double a = 0.5 * x;
         double b = smoothStepFunc(x, smoothRegion);

         out[iBin] += a * (diff[iBin] + b * sum[iBin]);
      }

      out[iBin] = std::max(1e-9, out[iBin]);
      normSum += out[iBin] * binWidth[iBin];
   }

   if (normSum > 0.0) {
      double normSumInv = 1. / normSum;
      for (int iBin = 0; iBin < nBins; ++iBin) {
         out[iBin] *= normSumInv;
      }
   }
}

inline void fastVerticalInterpHistPdf2D2(int nBinsX, int nBinsY, int nCoefs, double const *coefs,
                                           double const *nominal, double const *binWidth, double const *morphsSum,
                                           double const *morphsDiff, double smoothRegion, double *out)
{
   int nBins = nBinsX * nBinsY;

   for (int iBin = 0; iBin < nBins; ++iBin) {
      out[iBin] = nominal[iBin];
   }

   for (int iBinX = 0; iBinX < nBinsX; ++iBinX) {

      double normSum = 0.0;

      for (int iBinY = 0; iBinY < nBinsY; ++iBinY) {
         int iBin = iBinY + nBinsY * iBinX;
         // apply all morphs one by one
         for (int iCoef = 0; iCoef < nCoefs; ++iCoef) {
            double const *sum = morphsSum + iCoef * nBinsY;
            double const *diff = morphsDiff + iCoef * nBinsY;
            double x = coefs[iCoef];
            double a = 0.5 * x;
            double b = smoothStepFunc(x, smoothRegion);

            out[iBin] += a * (diff[iBin] + b * sum[iBin]);
         }

         out[iBin] = std::max(1e-9, out[iBin]);
         normSum += out[iBin] * binWidth[iBin];
      }

      if (normSum > 0.0) {
         double normSumInv = 1. / normSum;
         for (int iBinY = 0; iBinY < nBinsY; ++iBinY) {
            int iBin = iBinY + nBinsY * iBinX;
            out[iBin] *= normSumInv;
         }
      }
   }
}

inline double logKappaForX(double theta, double logKappaLow, double logKappaHigh)
{
   double logKappa = 0.0;

   if (std::abs(theta) >= 0.5) {
      logKappa = theta >= 0 ? logKappaHigh : -logKappaLow;
   } else {
      // interpolate between log(kappaHigh) and -log(kappaLow)
      //    logKappa(x) = avg + halfdiff * h(2x)
      // where h(x) is the 3th order polynomial
      //    h(x) = (3 x^5 - 10 x^3 + 15 x)/8;
      // chosen so that h(x) satisfies the following:
      //      h (+/-1) = +/-1
      //      h'(+/-1) = 0
      //      h"(+/-1) = 0
      double logKhi = logKappaHigh;
      double logKlo = -logKappaLow;
      double avg = 0.5 * (logKhi + logKlo);
      double halfdiff = 0.5 * (logKhi - logKlo);
      double twox = theta + theta;
      double twox2 = twox * twox;
      double alpha = 0.125 * twox * (twox2 * (3 * twox2 - 10.) + 15.);
      logKappa = avg + alpha * halfdiff;
   }

   return logKappa;
}

inline double asymPow(double theta, double kappaLow, double kappaHigh)
{
   return std::exp(logKappaForX(theta, std::log(kappaLow), std::log(kappaHigh)) * theta);
}

// Logarithm of an asymmetric log-normal multiplicative factor that, unlike asymPow, is monotonic in
// theta whenever kappaLow and kappaHigh lie on opposite sides of 1.
//
// asymPow interpolates log(kappa) and then multiplies by theta, so its slope at theta = 0 is the
// average of the two one-sided slopes. Reaching the shallower branch at |theta| = 0.5 then forces the
// slope below that branch's value, and below zero once the two slopes differ by more than a factor of
// about 6.76, which turns the response non-monotonic.
//
// Here log(f) itself is interpolated instead: the shallower branch is kept exact all the way to
// theta = 0, and only the steeper side is bridged over 0 < |theta| < 0.5 by the unique quintic that
// matches value, first and second derivative of both linear branches at both ends. The result
// - equals asymPow for |theta| >= 0.5, in particular kappaLow and kappaHigh at theta = -1 and +1,
// - is continuous with continuous first and second derivatives everywhere, and
// - only ever moves away from the shallower slope towards (and past) the steeper one inside the
//   bridge, so its derivative never changes sign when both slopes have the same sign.
// For a symmetric kappa (kappaLow * kappaHigh = 1) it reduces to the plain log-normal.
inline double logAsymPowMonotonic(double theta, double logKappaLow, double logKappaHigh)
{
   double halfWidth = 0.5;           // same interpolation region as logKappaForX
   double slopeHigh = logKappaHigh;  // d log(f) / d theta for theta > 0
   double slopeLow = -logKappaLow;   // d log(f) / d theta for theta < 0
   double logF = 0.0;

   if (std::abs(slopeLow) >= std::abs(slopeHigh)) {
      // low side steeper: exact for theta >= 0, bridged over [-halfWidth, 0]
      if (theta >= 0.) {
         logF = slopeHigh * theta;
      } else if (theta <= -halfWidth) {
         logF = slopeLow * theta;
      } else {
         double v = theta / halfWidth;
         logF = (slopeHigh * theta) + ((slopeLow - slopeHigh) * halfWidth * v * v * v * (6. + v * (8. + 3. * v)));
      }
   } else {
      // high side steeper: the mirror image, exact for theta <= 0, bridged over [0, halfWidth]
      if (theta <= 0.) {
         logF = slopeLow * theta;
      } else if (theta >= halfWidth) {
         logF = slopeHigh * theta;
      } else {
         double v = theta / halfWidth;
         logF = (slopeLow * theta) + ((slopeHigh - slopeLow) * halfWidth * v * v * v * (6. + v * (-8. + 3. * v)));
      }
   }

   return logF;
}

inline double asymPowMonotonic(double theta, double kappaLow, double kappaHigh)
{
   return std::exp(logAsymPowMonotonic(theta, std::log(kappaLow), std::log(kappaHigh)));
}

inline double processNormalization(double nominalValue, std::size_t nThetas, std::size_t nAsymmThetas,
                                   std::size_t nOtherFactors, double const *thetas, double const *logKappas,
                                   double const *asymmThetas, double const *asymmLogKappasLow,
                                   double const *asymmLogKappasHigh, double const *otherFactors)
{
   double logVal = 0.0;
   for (std::size_t i = 0; i < nThetas; i++) {
      logVal += thetas[i] * logKappas[i];
   }
   for (std::size_t i = 0; i < nAsymmThetas; i++) {
      double x = asymmThetas[i];
      logVal += x * logKappaForX(x, asymmLogKappasLow[i], asymmLogKappasHigh[i]);
   }
   double norm = nominalValue;
   norm *= std::exp(logVal);
   for (std::size_t i = 0; i < nOtherFactors; i++) {
      norm *= otherFactors[i];
   }
   return norm;
}

// Interpolation  (from VerticalInterpPdf)
inline Double_t interpolate(Double_t const coeff, Double_t const central, Double_t const fUp, 
                            Double_t const fDn, Double_t const quadraticRegion, Int_t const quadraticAlgo)
{
   if (quadraticAlgo == -1) {
      Double_t kappa = (coeff > 0 ? fUp/central : central/fDn);
      return pow(kappa, sqrt(pow(coeff, 2)));
   }

   if (fabs(coeff) >= quadraticRegion) {
      return coeff * (coeff > 0 ? fUp - central : central - fDn);
   }
   // quadratic interpolation coefficients between the three
   if (quadraticAlgo == 0) {
      // quadratic interpolation null at zero and continuous at boundaries, but not differentiable at boundaries
      // conditions:
      //   c_up (+quadraticRegion) = +quadraticRegion
      //   c_cen(+quadraticRegion) = -quadraticRegion
      //   c_dn (+quadraticRegion) = 0
      //   c_up (-quadraticRegion) = 0 
      //   c_cen(-quadraticRegion) = -quadraticRegion
      //   c_dn (-quadraticRegion) = +quadraticRegion
      //   c_up(0) = c_dn(0) = c_cen(0) = 0
      Double_t c_up  = + coeff * (quadraticRegion + coeff) / (2 * quadraticRegion);
      Double_t c_dn  = - coeff * (quadraticRegion - coeff) / (2 * quadraticRegion);
      Double_t c_cen = - coeff * coeff / quadraticRegion;
      return (c_up * fUp) + (c_dn * fDn) + (c_cen * central);
   } 
   if (quadraticAlgo == 1) { 
      // quadratic interpolation that is everywhere differentiable, but it's not null at zero
      // conditions on the function
      //   c_up (+quadraticRegion) = +quadraticRegion
      //   c_cen(+quadraticRegion) = -quadraticRegion
      //   c_dn (+quadraticRegion) = 0
      //   c_up (-quadraticRegion) = 0 
      //   c_cen(-quadraticRegion) = -quadraticRegion
      //   c_dn (-quadraticRegion) = +quadraticRegion
      // conditions on the derivatives
      //   c_up '(+quadraticRegion) = +1
      //   c_cen'(+quadraticRegion) = -1
      //   c_dn '(+quadraticRegion) = 0
      //   c_up '(-quadraticRegion) = 0
      //   c_cen'(-quadraticRegion) = +1
      //   c_dn '(-quadraticRegion) = -1
      Double_t c_up  = (quadraticRegion + coeff) * (quadraticRegion + coeff) / (4 * quadraticRegion);
      Double_t c_dn  = (quadraticRegion - coeff) * (quadraticRegion - coeff) / (4 * quadraticRegion);
      Double_t c_cen = - c_up - c_dn;
      return (c_up * fUp) + (c_dn * fDn) + (c_cen * central);
   }
   // P(6) interpolation that is everywhere differentiable and null at zero
   /* === how the algorithm works, in theory ===
   * let  dhi = h_hi - h_nominal
   *      dlo = h_lo - h_nominal
   * and x be the morphing parameter
   * we define alpha = x * 0.5 * ((dhi-dlo) + (dhi+dlo)*smoothStepFunc(x));
   * which satisfies:
   *     alpha(0) = 0
   *     alpha(+1) = dhi
   *     alpha(-1) = dlo
   *     alpha(x >= +1) = |x|*dhi
   *     alpha(x <= -1) = |x|*dlo
   *     alpha is continuous and has continuous first and second derivative, as smoothStepFunc has them
   * === and in practice ===
   * we already have computed the histogram for diff=(dhi-dlo) and sum=(dhi+dlo)
   * so we just do template += (0.5 * x) * (diff + smoothStepFunc(x) * sum)
   * ========================================== */
   Double_t cnorm = coeff/quadraticRegion;
   Double_t cnorm2 = pow(cnorm, 2);
   Double_t hi = fUp - central;
   Double_t lo = fDn - central;
   Double_t sum = hi+lo;
   Double_t diff = hi-lo;
   Double_t a = coeff/2.; // cnorm*quadraticRegion
   Double_t b = 0.125 * cnorm * (cnorm2 * (3.*cnorm2 - 10.) + 15.);
   Double_t result = a*(diff + b*sum);
   return result;
}

template <typename Operation>
inline Double_t opInterpolate(RooArgList const& coefList, RooArgList const& funcList, Double_t const pdfFloorVal,
                                    Double_t const quadraticRegion, Int_t const quadraticAlgo, const RooArgSet* normSet2=nullptr)
{
   // Do running sum of coef/func pairs, calculate lastCoef.
   RooAbsReal* func = &dynamic_cast<RooAbsReal&>(funcList[0]);
   Double_t central = func->getVal();
   Double_t value = central;

   Operation op;

   for (int iCoef = 0; iCoef < coefList.getSize(); ++iCoef) {
      Double_t coefVal = dynamic_cast<RooAbsReal&>(coefList[iCoef]).getVal(normSet2);
      RooAbsReal* funcUp = &dynamic_cast<RooAbsReal&>(funcList[(2 * iCoef) + 1]);
      RooAbsReal* funcDn = &dynamic_cast<RooAbsReal&>(funcList[(2 * iCoef) + 2]);
      value = op(value, interpolate(coefVal, central, funcUp->getVal(), funcDn->getVal(), quadraticRegion, quadraticAlgo));
   }
   return ( value > 0. ? value : pdfFloorVal);
}

inline Double_t additiveInterpolate(double const* coefList, std::size_t nCoeffs, double const* funcList, std::size_t nFuncs,
                                  Double_t const pdfFloorVal, Double_t const quadraticRegion, Int_t const quadraticAlgo)
{
   // Do running sum of coef/func pairs, calculate lastCoef.
   Double_t central = funcList[0]; // NOLINT(cppcoreguidelines-pro-bounds-pointer-arithmetic)
   Double_t value = central;

   for (std::size_t iCoef = 0; iCoef < nCoeffs; ++iCoef) {
      double coefVal = coefList[iCoef]; // NOLINT(cppcoreguidelines-pro-bounds-pointer-arithmetic)
      double funcUp = funcList[(2 * iCoef) + 1]; // NOLINT(cppcoreguidelines-pro-bounds-pointer-arithmetic)
      double funcDn = funcList[(2 * iCoef) + 2]; // NOLINT(cppcoreguidelines-pro-bounds-pointer-arithmetic)
      value += interpolate(coefVal, central, funcUp, funcDn, quadraticRegion, quadraticAlgo);
   }
   return ( value > 0. ? value : pdfFloorVal);
}

inline Double_t multiplicativeInterpolate(double const* coefList, std::size_t nCoeffs, double const* funcList, std::size_t nFuncs,
                                  Double_t const pdfFloorVal, Double_t const quadraticRegion, Int_t const quadraticAlgo)
{
   // Do running sum of coef/func pairs, calculate lastCoef.
   Double_t central = funcList[0]; // NOLINT(cppcoreguidelines-pro-bounds-pointer-arithmetic)
   Double_t value = central;

   for (std::size_t iCoef = 0; iCoef < nCoeffs; ++iCoef) {
      double coefVal = coefList[iCoef]; // NOLINT(cppcoreguidelines-pro-bounds-pointer-arithmetic)
      double funcUp = funcList[(2 * iCoef) + 1]; // NOLINT(cppcoreguidelines-pro-bounds-pointer-arithmetic)
      double funcDn = funcList[(2 * iCoef) + 2]; // NOLINT(cppcoreguidelines-pro-bounds-pointer-arithmetic)
      value *= interpolate(coefVal, central, funcUp, funcDn, quadraticRegion, quadraticAlgo);
   }
   return ( value > 0. ? value : pdfFloorVal);
}

inline Double_t verticalInterpolate(double const* coefList, std::size_t nCoeffs, double const* funcList, std::size_t nFuncs,
                                    double const pdfFloorVal, double const quadraticRegion, Int_t const quadraticAlgo)
{
   // Do running sum of coef/func pairs, calculate lastCoef.
   Double_t value = pdfFloorVal;
   if (quadraticAlgo >= 0) {
      value = RooFit::Detail::MathFuncs::additiveInterpolate(coefList, nCoeffs, funcList, nFuncs, pdfFloorVal, quadraticRegion, quadraticAlgo);
   } else {
      value = RooFit::Detail::MathFuncs::multiplicativeInterpolate(coefList, nCoeffs, funcList, nFuncs, pdfFloorVal, quadraticRegion, quadraticAlgo);
   }
   return value;
}

inline Double_t verticalInterpPdfIntegral(double const* coefList, std::size_t nCoeffs, double const* funcIntList, std::size_t nFuncs,
                                          double const pdfFloorVal, double const integralFloorVal,
                                          double const quadraticRegion, Int_t const quadraticAlgo)
{
   double value = RooFit::Detail::MathFuncs::additiveInterpolate(coefList, nCoeffs, funcIntList, nFuncs, 
                                                                 pdfFloorVal, quadraticRegion, quadraticAlgo);
   double normVal(1);
   double result = 0;
   if(normVal>0.) result = value / normVal;
   return result > 0. ? result : integralFloorVal;
}

inline int parametricHistFindBin(const int N_bins, const double* bins, const double x) {
  if (x < bins[0] || x >= bins[N_bins])
    return -1;

  // Search for the bin
  for (int i = 0; i < N_bins; ++i) {
    if (x >= bins[i] && x < bins[i + 1])
      return i;
  }
  return -1;
}

inline int parametricHistFindBin(const int N_bins, std::vector<double> const& bins, const double x) {
  return parametricHistFindBin(N_bins, bins.data(), x);
}

inline Double_t parametricHistMorphScale(const double parVal,
                                         const int nMorphs,
                                         const double* morphCoeffs,
                                         const double* morphDiffs,
                                         const double* morphSums,
                                         double smoothRegion) {
  double morphScale = 1.0;
  if (!morphDiffs || !morphSums)
    return morphScale;
  for (int i = 0; i < nMorphs; ++i) {
    double coeff = morphCoeffs[i];
    double a = 0.5 * coeff;
    double b = smoothStepFunc(coeff, smoothRegion);
    morphScale *= 1 + (1.0 / parVal) * a * (morphDiffs[i] + b * morphSums[i]);
  }
  return morphScale;
}

inline Double_t parametricHistEvaluate(const int bin_i,
                                       const double* parVals,
                                       const double* bins,
                                       const int N_bins,
                                       const double* morphCoeffs,
                                       const int nMorphs,
                                       const double* morphDiffs,
                                       const double* morphSums,
                                       const double* widths,
                                       const double smoothRegion) {
  if (bin_i < 0)
    return 0.0;
  // Morphing case
  if (morphCoeffs != nullptr && nMorphs > 0) {
    // morphDiffs and morphSums are flattened arrays of size N_bins * nMorphs
    const double* binMorphDiffs = nullptr;
    const double* binMorphSums = nullptr;
    if (morphDiffs) {
      binMorphDiffs = morphDiffs + bin_i * nMorphs;
    }
    if (morphSums) {
      binMorphSums = morphSums + bin_i * nMorphs;
    }
    double parVal = parVals[bin_i];
    double scale = parametricHistMorphScale(parVal, nMorphs, morphCoeffs, binMorphDiffs, binMorphSums, smoothRegion);
    return (parVal * scale) / widths[bin_i];
  }
  // No morphing case
  return parVals[bin_i] / widths[bin_i];
}

inline Double_t parametricMorphFunction(const int j,
                                        const double parVal,
                                        const bool hasMorphs,
                                        const int nMorphs,
                                        const double* morphCoeffs,
                                        const double* morphDiffs,
                                        const double* morphSums,
                                        double smoothRegion) {
  double morphScale = 1.0;
  if (!hasMorphs)
    return morphScale;

  int ndim = nMorphs;
  // apply all morphs one by one to the bin
  // almost certainly a faster way to do this in a vectorized way ....
  for (int i = 0; i < ndim; ++i) {
    double x = morphCoeffs[i];
    double a = 0.5 * x, b = smoothStepFunc(x, smoothRegion);
    morphScale *= 1 + (1. / parVal) * a * (morphDiffs[j * nMorphs + i] + b * morphSums[j * nMorphs + i]);
  }
  return morphScale;
}

inline Double_t parametricHistFullSum(const double* parVals,
                                      const int nBins,
                                      const bool hasMorphs,
                                      const int nMorphs,
                                      const double* morphCoeffs,
                                      const double* morphDiffs,
                                      const double* morphSums,
                                      double smoothRegion) {
  double sum = 0;
  for (int i = 0; i < nBins; ++i) {
    double thisVal = parVals[i];
    if (hasMorphs) {
      // Apply morphing to this bin, just like in RooParametricHist::evaluate
      thisVal *=
          parametricMorphFunction(i, thisVal, hasMorphs, nMorphs, morphCoeffs, morphDiffs, morphSums, smoothRegion);
    }
    sum += thisVal;
  }
  return sum;
}

inline Double_t parametricHistIntegral(const double* parVals,
                                       const double* bins,
                                       const int N_bins,
                                       const double* morphCoeffs,
                                       const int nMorphs,
                                       const double* morphDiffs,
                                       const double* morphSums,
                                       const double* widths,
                                       const double smoothRegion,
                                       const char* rangeName,
                                       const double xmin,
                                       const double xmax) {
  // No ranges
  if (!rangeName) {
    return parametricHistFullSum(
        parVals, N_bins, morphCoeffs != nullptr, nMorphs, morphCoeffs, morphDiffs, morphSums, smoothRegion);
  }

  // Case with ranges, calculate integral explicitly
  double sum = 0;
  int i;
  for (i = 1; i <= N_bins; i++) {
    // Get maybe-morphed bin value
    double binVal = parVals[i - 1] / widths[i - 1];
    if (morphCoeffs != nullptr) {
      binVal *= parametricMorphFunction(
          i - 1, parVals[i - 1], true, nMorphs, morphCoeffs, morphDiffs, morphSums, smoothRegion);
    }

    if (bins[i - 1] >= xmin && bins[i] <= xmax) {
      // Bin fully in integration domain
      sum += (bins[i] - bins[i - 1]) * binVal;
    } else if (bins[i - 1] < xmin && bins[i] > xmax) {
      // Domain is fully contained in this bin
      sum += (xmax - xmin) * binVal;
      // Exit here, this is the last bin to be processed by construction
      double fullSum = parametricHistFullSum(
          parVals, N_bins, morphCoeffs != nullptr, nMorphs, morphCoeffs, morphDiffs, morphSums, smoothRegion);
      return sum / fullSum;
    } else if (bins[i - 1] < xmin && bins[i] <= xmax && bins[i] > xmin) {
      // Lower domain boundary is in bin
      sum += (bins[i] - xmin) * binVal;
    } else if (bins[i - 1] >= xmin && bins[i] > xmax && bins[i - 1] < xmax) {
      // Upper domain boundary is in bin
      // Exit here, this is the last bin to be processed by construction
      sum += (xmax - bins[i - 1]) * binVal;
      return sum;
    }
  }
  return sum;
}

/// BEGIN: RooPower
inline Double_t powerEvaluate(const double x, const double c) { return pow(x, c); }

inline Double_t powerIntegral(const double xMin, const double xMax, const double c) {
  if (c == 0.0) {
    return xMax - xMin;
  }

  const double t = c + 1.0;
  if (t == 0.0) {
    return std::log(xMax) - log(xMin);
  }

  if (xMin == 0.0 && t > 0.0) {
    return pow(xMax, t) / t;
  }

  // If we're close to -1, use expm1 to avoid numerical issues
  if (std::abs(t) < 1e-4) {
    const double logMin = log(xMin);
    const double ratio = xMax / xMin;
    const double logRatio = std::isfinite(ratio) ? log(ratio) : log(xMax) - logMin;
    return std::exp(t * logMin) * std::expm1(t * logRatio) / t;
  }

  return (pow(xMax, t) - pow(xMin, t)) / t;
}

// phi(t) = d/dt [(exp(t) - 1) / t]
inline double powerIntegralPhi(const double t) {
  // If we're close to 0 (c = -1), use a Taylor expansion to avoid numerical issues
  if (std::abs(t) < 1e-2) {
    return 0.5 + (t * (1.0 / 3.0 + (t * (1.0 / 8.0 + (t * (1.0 / 30.0 + t / 144.0))))));
  }

  return (t * exp(t) - std::expm1(t)) / (t * t);
}

inline Double_t powerIntegralDc(const double xMin, const double xMax, const double c) {
  // Analytical derivative of the integral with respect to c
  // This is needed to communicate to clad that one can compute
  // this derivative via differentiating under the integral sign.
  // This avoids dropping the c-dependence of this derivative.
  const double t = c + 1.0;
  const double logMax = std::log(xMax);
  if (xMin == 0.0 && t > 0.0) {
    return pow(xMax, t) * (t * logMax - 1.0) / (t * t);
  }
  const double logMin = std::log(xMin);

  return (logMax * logMax * powerIntegralPhi(t * logMax)) - (logMin * logMin * powerIntegralPhi(t * logMin));
}
/// END: RooPower

} // namespace MathFuncs
} // namespace Detail
} // namespace RooFit

namespace clad::custom_derivatives::RooFit::Detail::MathFuncs {

  inline void powerIntegral_pullback(
      double xMin, double xMax, double c, double d_out, double* d_xMin, double* d_xMax, double* d_c) {
    *d_xMin -= d_out * pow(xMin, c);
    *d_xMax += d_out * pow(xMax, c);
    *d_c += d_out * ::RooFit::Detail::MathFuncs::powerIntegralDc(xMin, xMax, c);
  }

} // namespace clad::custom_derivatives::RooFit::Detail::MathFuncs

#endif
