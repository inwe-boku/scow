from __future__ import annotations

from dataclasses import dataclass

from social_cost_inference.optimization import OptimizationRequest
from social_cost_inference.reporting import ReportingRequest
from social_cost_inference.studies import SpatialDecisionStudy
from scow.studies import STUDIES, TURBINES_2014, WIND

AREA_NAME = "Niederösterreich"

SUPPORTED_SCENARIOS = {"2014", "modern"}
SUPPORTED_EXPLICIT_STUDIES = set(STUDIES)

# 2014 constants, kept for the stage-2 presets. The study definitions live in scow/studies.py.
BASELINE_BINARY_VARIABLES = STUDIES["lower_austria_wind_2014"]["binary"]
BASELINE_FLOAT_VARIABLES = STUDIES["lower_austria_wind_2014"]["continuous"]
BASELINE_RESTRICTED_DATA_VARIABLES = (
    "important_bird_areas",
    "overnight_stays",
    "protected_areas:important_bird_areas",
)
BASELINE_PROTECTED_VARIABLES = WIND["protected"]

STAGE4_OBJECTIVES = ("loco", "lcoe", "soco")


@dataclass(frozen=True)
class ScowStudy(SpatialDecisionStudy):
    """Project-local study definition for the current SCOW workflow."""

    scenario: str
    study_id: str | None = None
    # Minimum distance between turbines, centre to centre (owner decision 2026-12-21: 450 m, sensitivity 600 m).
    # Existing Lower Austrian parks: median nearest neighbour 381-428 m; 450 m allows about 3 turbines/km2,
    # the 90th percentile of local park density.
    min_distance_m: float = 450.0
    num_runs: int = 500
    selection_criterion: str = "BIC"
    seed: int = 42
    method: str = "paired_logit"  # or "mnl_logitr"; see METHOD_SCRIPTS in scow/utils.py
    area_name: str = AREA_NAME
    generation_target: float = 8.0

    def __post_init__(self) -> None:
        if self.scenario not in SUPPORTED_SCENARIOS:
            raise ValueError(f"Unsupported scenario: {self.scenario}")
        if self.study_id is not None:
            if self.study_id not in SUPPORTED_EXPLICIT_STUDIES:
                raise ValueError(f"Unsupported explicit study id for ScowStudy: {self.study_id}")
            expected_scenario = _runtime_scenario(self.study_id)
            if self.scenario != expected_scenario:
                raise ValueError(
                    f"Explicit study {self.study_id} requires scenario {expected_scenario!r}, "
                    f"got {self.scenario!r}"
                )

    @classmethod
    def from_study_id(cls, study_id: str, **overrides) -> "ScowStudy":
        """Build a runtime configuration from one study in scow/studies.py."""
        if study_id not in STUDIES:
            raise NotImplementedError(f"Unknown study {study_id!r}")
        return cls(scenario=_runtime_scenario(study_id), study_id=study_id, **overrides)

    @property
    def definition(self) -> dict:
        return STUDIES[self.study_id] if self.study_id else STUDIES[_LEGACY_STUDY[self.scenario]]

    @property
    def turbines(self) -> tuple[str, ...]:
        return self.definition["turbines"]

    @property
    def resolved_study_id(self) -> str | None:
        """Return the explicit study id when one is selected."""

        return self.study_id

    @property
    def artifact_key(self) -> str:
        """Return the shared artifact namespace for this study."""
        return self.definition["output_key"]

    @property
    def social_cost_key(self) -> str:
        """Compatibility alias for the shared artifact namespace."""

        return self.artifact_key

    @property
    def stage4_key(self) -> str:
        """Compatibility alias for the shared artifact namespace."""

        return self.artifact_key

    @property
    def objective_family(self) -> tuple[str, ...]:
        return STAGE4_OBJECTIVES

    def estimation_spec(self):
        from scow.estimation import EstimationSpec

        return EstimationSpec(
            scenario=self.scenario,
            method=self.method,
            search_mode="gts_leave_one_out",
            num_runs=self.num_runs,
            selection_criterion=self.selection_criterion,
            seed=self.seed,
            binary_variables=self.definition["binary"],
            float_variables=self.definition["continuous"],
            protected_variables=self.definition["protected"],
            restricted_data_variables=tuple(
                term
                for term in BASELINE_RESTRICTED_DATA_VARIABLES
                if term in self.definition["binary"] + self.definition["continuous"]
            ),
            artifact_key=self.artifact_key,
            tag=None,
        )

    def optimization_request(self, objective: str) -> OptimizationRequest:
        """Return the current stage-4 request for one named objective."""

        return OptimizationRequest(
            scenario=self.scenario,
            artifact_key=self.artifact_key,
            objective=objective,
            min_distance_m=self.min_distance_m,
            generation_target_twh=self.generation_target,
        )

    def reporting_request(self) -> ReportingRequest:
        """Return the current stage-5 reporting request for this study."""

        return ReportingRequest(
            scenario=self.scenario,
            artifact_key=self.artifact_key,
            area_name=self.area_name,
            generation_target=self.generation_target,
        )


_LEGACY_STUDY = {"2014": "lower_austria_wind_2014", "modern": "lower_austria_wind_2014_modern"}


def _runtime_scenario(study_id: str) -> str:
    """Legacy runtime label: "2014" for the 2014 turbine set, "modern" otherwise."""
    return "2014" if STUDIES[study_id]["turbines"] == TURBINES_2014 else "modern"
