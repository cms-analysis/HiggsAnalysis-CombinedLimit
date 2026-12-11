#ifndef HiggsAnalysis_CombinedLimit_CombineCodegenImpl_h
#define HiggsAnalysis_CombinedLimit_CombineCodegenImpl_h

#include <string>

class AsymPow;
class AsymPowMonotonic;
class FastVerticalInterpHistPdf2;
class FastVerticalInterpHistPdf2D2;
class ProcessNormalization;
class VerticalInterpPdf;
class RooParametricHist;
class RooPower;

namespace RooFit::Experimental {

  class CodegenContext;

  void codegenImpl(AsymPow& arg, CodegenContext& ctx);
  void codegenImpl(AsymPowMonotonic& arg, CodegenContext& ctx);
  void codegenImpl(FastVerticalInterpHistPdf2& arg, CodegenContext& ctx);
  void codegenImpl(FastVerticalInterpHistPdf2D2& arg, CodegenContext& ctx);
  void codegenImpl(ProcessNormalization& arg, CodegenContext& ctx);
  void codegenImpl(VerticalInterpPdf& arg, CodegenContext& ctx);
  void codegenImpl(RooParametricHist& arg, CodegenContext& ctx);
  void codegenImpl(RooPower& arg, CodegenContext& ctx);

  std::string codegenIntegralImpl(VerticalInterpPdf& arg, int code, const char* rangeName, CodegenContext& ctx);
  std::string codegenIntegralImpl(RooParametricHist& arg, int code, const char* rangeName, CodegenContext& ctx);
  std::string codegenIntegralImpl(RooPower& arg, int code, const char* rangeName, CodegenContext& ctx);

}  // namespace RooFit::Experimental

#endif
