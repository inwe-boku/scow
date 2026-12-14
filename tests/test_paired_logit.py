"""The fast method must give the results of the general one wherever it applies."""
import os
import subprocess

import numpy as np
import pandas as pd
import pytest
from conftest import ROOT, ensure_stage2_runtime

from scow import utils
from scow.study import ScowStudy
from scow.utils import METHOD_SCRIPTS

TERMS = ["protected", "min_lcoe", "slope", "protected:slope"]


def _design(path, separated=False):
    rng = np.random.default_rng(1)
    frame = pd.DataFrame({"min_lcoe": rng.normal(50, 8, 4000), "slope": rng.gamma(2, 3, 4000), "protected": rng.binomial(1, 0.3, 4000)})
    utility = -0.08 * frame.min_lcoe - 0.1 * frame.slope - 1.0 * frame.protected + rng.gumbel(size=4000)
    frame["zoning"] = (utility > utility.quantile(0.9)).astype(int)
    if separated:
        frame.loc[frame.zoning == 1, "protected"] = 0
    path.parent.mkdir(parents=True)
    frame.to_csv(path, index=False)


def _run(method, work_dir, name, integers="1", terms=TERMS):
    command = ["Rscript", "--vanilla", METHOD_SCRIPTS[method], str(work_dir), "test", "6", name, integers, "42", *terms]
    return subprocess.run(command, cwd=ROOT, capture_output=True, text=True, env={**os.environ, "OPENBLAS_NUM_THREADS": "1"})


def test_fast_method_matches_the_general_one(tmp_path, monkeypatch):
    ensure_stage2_runtime()
    _design(tmp_path / "data/processed/dc_data_test.csv")
    for method in METHOD_SCRIPTS:
        result = _run(method, tmp_path, method)
        assert result.returncode == 0, result.stderr
    read = lambda kind, method: pd.read_csv(tmp_path / f"data/results/spatialdc_{kind}_test_{method}.csv")
    general, fast = read("coefs", "mnl_logitr"), read("coefs", "paired_logit")
    assert list(fast.columns) == list(general.columns)
    assert fast[["mod", "term"]].equals(general[["mod", "term"]])
    # logitr stops a little before the optimum, hence the tolerance of a fraction of a standard error.
    assert ((fast.estimate - general.estimate).abs() / fast["std.error"]).max() < 0.2
    assert np.allclose(fast["std.error"], general["std.error"], rtol=0.05)
    monkeypatch.setattr(utils, "coefs_path", lambda *args, **kwargs: tmp_path / "data/results/spatialdc_coefs_test_paired_logit.csv")
    monkeypatch.setattr(utils, "loglik_path", lambda *args, **kwargs: tmp_path / "data/results/spatialdc_loglik_test_paired_logit.csv")
    coefs, _ = utils.postprocess_spatialdc(tmp_path, "test", "paired_logit")  # as stage 3 reads it, without naming a method
    assert set(coefs.index) == set(TERMS)
    general, fast = read("loglik", "mnl_logitr"), read("loglik", "paired_logit")
    assert list(fast.columns) == list(general.columns)
    assert np.allclose(fast, general, rtol=1e-3)
    assert (fast.logLik >= general.logLik - 1e-6).all()


def test_fast_method_works_with_a_single_variable(tmp_path):
    ensure_stage2_runtime()
    _design(tmp_path / "data/processed/dc_data_test.csv")
    result = _run("paired_logit", tmp_path, "single", "0", ["min_lcoe"])
    assert result.returncode == 0, result.stderr
    assert (pd.read_csv(tmp_path / "data/results/spatialdc_coefs_test_single.csv").estimate < 0).all()


def test_fast_method_stops_without_a_finite_solution(tmp_path):
    ensure_stage2_runtime()
    _design(tmp_path / "data/processed/dc_data_test.csv", separated=True)
    result = _run("paired_logit", tmp_path, "separated")
    assert result.returncode != 0
    assert "no reliable solution" in result.stderr
    assert not (tmp_path / "data/results/spatialdc_coefs_test_separated.csv").exists()


def test_method_is_selectable():
    study = ScowStudy.from_study_id("lower_austria_wind_2024")
    assert study.estimation_spec().method == "paired_logit"
    spec = ScowStudy.from_study_id("lower_austria_wind_2024", method="mnl_logitr").estimation_spec()
    assert spec.method == "mnl_logitr"


@pytest.mark.parametrize("metadata", [None, '{"run_name": "full"}', '{"method": "mnl_logitr"}'])
def test_results_of_two_methods_are_never_mixed(tmp_path, monkeypatch, metadata):
    monkeypatch.setattr(utils, "coefs_path", lambda *args, **kwargs: tmp_path / "coefs.csv")
    monkeypatch.setattr(utils, "stage2_metadata_path", lambda *args, **kwargs: tmp_path / "meta.json")
    utils.check_method("x", "full", "paired_logit")  # nothing stored yet
    (tmp_path / "coefs.csv").touch()
    if metadata:
        (tmp_path / "meta.json").write_text(metadata)
    utils.check_method("x", "full", "mnl_logitr")
    for call in (
        lambda: utils.subprocess_rscript(tmp_path, "x", "2", "full", "0", ["min_lcoe"], method="paired_logit"),
        lambda: utils.postprocess_spatialdc(tmp_path, "x", "full", method="paired_logit"),
    ):
        with pytest.raises(FileExistsError, match="mnl_logitr"):
            call()
