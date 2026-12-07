#ifndef CombineTools_Parameter_h
#define CombineTools_Parameter_h
#include <algorithm>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include "TH1.h"
#include "RooRealVar.h"
#include "HiggsAnalysis/CombinedLimit/interface/CombineHarvester/MakeUnique.h"

namespace ch {

  class Parameter {
  public:
    Parameter();
    ~Parameter();
    Parameter(Parameter const& other);
    Parameter(Parameter&& other);
    Parameter& operator=(Parameter other);

    void set_name(std::string const& name) { name_ = name; }
    std::string const& name() const { return name_; }

    void set_val(double const& val) {
      if (frozen_)
        return;
      val_ = val;
      // A value outside the range of a RooRealVar, e.g. a value sampled from a
      // fit result or shifted by an uncertainty, widens the range to the
      // value, as setVal() would clip it with ROOT < 6.38 and throw with
      // ROOT >= 6.38. A value inside the original range of the RooRealVar,
      // recorded the first time, restores this range. The range of a
      // RooRealVar with the attribute "uniformPrior" (lnU and shapeU
      // nuisances) is the support of its prior and is never widened.
      for (unsigned i = var_ranges_.size(); i < vars_.size(); ++i) {
        var_ranges_.emplace_back(vars_[i]->getMin(), vars_[i]->getMax());
      }
      for (unsigned i = 0; i < vars_.size(); ++i) {
        if (!vars_[i]->getAttribute("uniformPrior"))
          vars_[i]->setRange(std::min(var_ranges_[i].first, val), std::max(var_ranges_[i].second, val));
        vars_[i]->setVal(val);
      }
    }

    double val() const { return val_; }

    void set_err_u(double const& err_u) {
      err_u_ = err_u;
      err_from_ws_ = false;
    }
    double err_u() const { return err_u_; }

    void set_err_d(double const& err_d) {
      err_d_ = err_d;
      err_from_ws_ = false;
    }
    double err_d() const { return err_d_; }

    // True when the errors are those of the RooRealVar the parameter was
    // imported from, and haven't been set since. Such errors are used to
    // evaluate uncertainties, but WriteDatacard doesn't turn them into param
    // constraints, which the parsed datacards didn't have either.
    void set_err_from_ws(bool const& err_from_ws) { err_from_ws_ = err_from_ws; }
    bool err_from_ws() const { return err_from_ws_; }

    void set_range_u(double const& range_u) { range_u_ = range_u; }
    double range_u() const { return range_u_; }

    void set_range_d(double const& range_d) { range_d_ = range_d; }
    double range_d() const { return range_d_; }

    void set_range(double const& range_d, double const& range_u) {
      set_range_d(range_d);
      set_range_u(range_u);
    }

    void set_frozen(bool const& frozen) { frozen_ = frozen; }
    bool frozen() const { return frozen_; }

    std::vector<RooRealVar*>& vars() { return vars_; }
    std::set<std::string>& groups() { return groups_; }

    friend std::ostream& operator<<(std::ostream& out, Parameter& val);
    static std::ostream& PrintHeader(std::ostream& out);

  private:
    std::string name_;
    double val_;
    double err_u_;
    double err_d_;
    double range_u_;
    double range_d_;
    bool frozen_;
    bool err_from_ws_;
    std::vector<RooRealVar*> vars_;
    // The ranges of vars_ before set_val() widened them
    std::vector<std::pair<double, double>> var_ranges_;
    std::set<std::string> groups_;
    friend void swap(Parameter& first, Parameter& second);
  };
}  // namespace ch

#endif
