#!/usr/bin/env python3
"""Check the bin and graph positions saved by diffNuisances.py."""

import subprocess
import sys
import tempfile
from pathlib import Path

import ROOT

ROOT.gROOT.SetBatch(True)
script = Path(__file__).with_name("diffNuisances.py").resolve()


def write_fit(name, values):
    params = ROOT.RooArgList()
    for key, value in values.items():
        var = ROOT.RooRealVar(key, key, value, -10, 10)
        var.setError(0.5)
        params.addClone(var)
    fit = ROOT.RooFitResult(name, name)
    fit.setConstParList(ROOT.RooArgList())
    fit.setInitParList(params)
    fit.setFinalParList(params)
    covariance = ROOT.TMatrixDSym(params.getSize())
    for i in range(params.getSize()):
        covariance[i][i] = 0.25
    fit.setCovarianceMatrix(covariance)
    fit.Write()


with tempfile.TemporaryDirectory() as tmp:
    with ROOT.TFile(str(Path(tmp) / "fit.root"), "RECREATE") as f:
        prefit = ROOT.RooArgSet()
        for name in ("a", "b", "c"):
            var = ROOT.RooRealVar(name, name, 0, -10, 10)
            var.setError(1)
            prefit.addClone(var)
        prefit.Write("nuisances_prefit")
        # r and rate have no prefit constraint. Only the signal fit contains b.
        write_fit("fit_s", dict(r=1, a=0.4, rate=1, b=0.5, c=0.6))
        write_fit("fit_b", dict(a=-0.4, rate=1, c=-0.6))

    for args, expected in [(["--abs"], ["a", "b", "c"]), (["--regex", "a|c|rate"], ["a", "c"]), (["--regex", "rate"], [])]:
        subprocess.run([sys.executable, str(script), "fit.root", "-g", "plots.root", *args], cwd=tmp, check=True)
        with ROOT.TFile(str(Path(tmp) / "plots.root")) as f:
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
