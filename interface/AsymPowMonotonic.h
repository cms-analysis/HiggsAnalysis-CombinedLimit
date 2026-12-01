#ifndef HiggsAnalysis_CombinedLimit_AsymPowMonotonic_h
#define HiggsAnalysis_CombinedLimit_AsymPowMonotonic_h

#include <RooAbsReal.h>
#include <RooRealProxy.h>

//_________________________________________________
/*
BEGIN_HTML
<p>
AsymPowMonotonic implements asymmetric log-normal errors like AsymPow, with the same parameters
<i>kappa<sub>Low</sub></i>, <i>kappa<sub>High</sub></i> and variable <i>theta</i>, and the same value for
<i>|theta| &ge; 0.5</i>:
<ul>
<li>for <i>theta &ge; 0.5</i>, it evaluates to <b>pow</b>(<i>kappa<sub>High</sub></i>, <i>theta</i>). </li>
<li>for <i>theta &le; -0.5</i>, it evaluates to <b>pow</b>(<i>kappa<sub>Low</sub></i>, &minus;<i>theta</i>). </li>
</ul>
It differs in how the two branches are joined for <i>|theta| &lt; 0.5</i>: the branch with the smaller
<i>|log kappa|</i> is kept exact down to <i>theta = 0</i> and only the other side is bridged, by a quintic in
<i>log</i> of the result. This keeps the result continuous with continuous first and second derivatives, and
makes it monotonic in <i>theta</i> whenever <i>kappa<sub>Low</sub></i> and <i>kappa<sub>High</sub></i> lie on
opposite sides of 1, which AsymPow is not once one of the two is much closer to 1 than the other.
</p>
END_HTML
*/
//
class AsymPowMonotonic : public RooAbsReal {

   public:
      AsymPowMonotonic() = default;
      AsymPowMonotonic(const char *name, const char *title, RooAbsReal &kappaLow, RooAbsReal &kappaHigh, RooAbsReal &theta) ;
      AsymPowMonotonic(const AsymPowMonotonic &other, const char *newname=nullptr) ;

      TObject * clone(const char *newname) const override { return new AsymPowMonotonic(*this, newname); }

      RooAbsReal const &kappaLow() const { return kappaLow_.arg(); }
      RooAbsReal const &kappaHigh() const { return kappaHigh_.arg(); }
      RooAbsReal const &theta() const { return theta_.arg(); }

    protected:
        double evaluate() const override;

    private:
        RooRealProxy kappaLow_, kappaHigh_;
        RooRealProxy theta_;

  ClassDefOverride(AsymPowMonotonic,1) // Asymmetric power with a monotonic interpolation
};

#endif
