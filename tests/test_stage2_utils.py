from pathlib import Path

import pandas as pd

from scow import utils


def test_leave_one_out_forwards_seed_and_method(monkeypatch):
    calls = []

    def fake_subprocess_rscript(*args, **kwargs):
        calls.append((kwargs["seed"], kwargs["method"]))

    def fake_postprocess_spatialdc(*args, **kwargs):
        coeff = pd.DataFrame(
            {
                "estimate": [1.0],
                "std": [0.1],
                "tstat": [10.0],
                "pval": [0.01],
                "valuation": [1.0],
            },
            index=["min_lcoe"],
        )
        loglik = pd.Series(
            {
                "logLik": -1.0,
                "null.logLik": -2.0,
                "AIC": 10.0,
                "BIC": 11.0,
                "r.squared": 0.1,
                "adj.r.squared": 0.1,
                "nobs": 2.0,
            }
        )
        return coeff, loglik

    monkeypatch.setattr(utils, "subprocess_rscript", fake_subprocess_rscript)
    monkeypatch.setattr(utils, "postprocess_spatialdc", fake_postprocess_spatialdc)

    utils.leave_one_out(
        variables=("min_lcoe", "distance_roads"),
        integer_variables=(),
        name="exclude_1",
        work_dir=Path("."),
        data_file="2014",
        num_runs="2",
        seed=123,
        compute=True,
        protected_variables=(),
        method="paired_logit",
    )

    assert calls == [(123, "paired_logit")] * 2
