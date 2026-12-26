#!/usr/bin/env python3
"""Check the bin and graph positions saved by diffNuisances.py."""

import subprocess
import sys
import tempfile
from pathlib import Path

import ROOT

ROOT.gROOT.SetBatch(True)
script = Path(__file__).with_name("diffNuisances.py").resolve()

# RooFitResult's parameter setters are protected in older ROOT releases.
ROOT.gInterpreter.Declare("""
    struct PlotTestFit : RooFitResult {
        PlotTestFit(const char *name, const RooArgList &params) : RooFitResult(name, name) {
            setConstParList(RooArgList());
            setInitParList(params);
            setFinalParList(params);
            TMatrixDSym covariance(params.getSize());
            for (int i = 0; i < params.getSize(); ++i) covariance(i, i) = 0.25;
            setCovarianceMatrix(covariance);
        }
    };
    """)


def make_vars(values, error):
    variables = [ROOT.RooRealVar(key, key, value, -10, 10) for key, value in values.items()]
    for var in variables:
        var.setError(error)
    return variables


def write_fit(name, values):
    variables = make_vars(values, 0.5)
    fit = ROOT.RooFitResult(ROOT.PlotTestFit(name, ROOT.RooArgList(*variables)))
    fit.Write()


with tempfile.TemporaryDirectory() as tmp:
    f = ROOT.TFile(str(Path(tmp) / "fit.root"), "RECREATE")
    try:
        prefit = make_vars(dict(a=0, b=0, c=0), 1)
        ROOT.RooArgSet(*prefit).Write("nuisances_prefit")
        # r and rate have no prefit constraint. Only the signal fit contains b.
        write_fit("fit_s", dict(r=1, a=0.4, rate=1, b=0.5, c=0.6))
        write_fit("fit_b", dict(a=-0.4, rate=1, c=-0.6))
    finally:
        f.Close()

    for args, expected in [(["--abs"], ["a", "b", "c"]), (["--regex", "a|c|rate"], ["a", "c"]), (["--regex", "rate"], [])]:
        subprocess.run([sys.executable, str(script), "fit.root", "-g", "plots.root", *args], cwd=tmp, check=True)
        f = ROOT.TFile(str(Path(tmp) / "plots.root"))
        try:
            nuisances = f.Get("nuisances")
            errors = f.Get("post_fit_errs")
            assert f.Get("asdf").GetPrimitive("pulls").GetEntries() == (2 if expected else 0)
            if not expected:
                assert not nuisances and not errors
                continue
            for hist in (nuisances.GetPrimitive("prefit_nuisancs"), errors.GetPrimitive("errors_b"), errors.GetPrimitive("errors_s")):
                labels = [hist.GetXaxis().GetBinLabel(i + 1) for i in range(hist.GetNbinsX())]
                assert labels == expected, labels
            graphs = [obj for obj in nuisances.GetListOfPrimitives() if obj.InheritsFrom("TGraph")]
            assert len(graphs) == 2
            for graph, labels, sign in zip(graphs, (["a", "c"], expected), (-1, 1)):
                assert graph.GetN() == len(labels)
                for i, label in enumerate(labels):
                    assert int(graph.GetPointX(i)) == expected.index(label)
                    assert graph.GetPointY(i) == sign * {"a": 0.4, "b": 0.5, "c": 0.6}[label]
        finally:
            f.Close()
