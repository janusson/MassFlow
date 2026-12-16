"""
Tests for MassFlow configuration.
"""

from pathlib import Path

import pytest
import yaml
from pydantic import ValidationError

from MassFlow.config import (
    InputConfig,
    MassFlowConfig,
    ProcessingConfig,
    SimilarityConfig,
    SolventConfig,
)


def test_default_config():
    """Test default configuration values."""
    config = MassFlowConfig(input=InputConfig(input_path=Path("test.mgf")))
    # Check Project defaults
    assert config.project.name == "MassFlow_Project"
    assert config.project.output_directory == Path("results")

    # Check Processing defaults
    assert config.processing.min_intensity == 0.0
    assert config.processing.min_peaks == 5

    # Check Similarity defaults
    assert config.similarity.ms1_tolerance == 0.02
    assert config.similarity.ms2_tolerance == 0.02

    assert config.processing.noise_threshold == 1000.0
    assert config.processing.instrument is None

    # Check Similarity defaults
    assert config.similarity.algorithm == "modified_cosine"
    # Omitted search_domain keeps the modified-cosine compatibility policy.
    assert config.similarity.search_domain is None
    assert config.similarity.effective_search_domain == "hybrid"

    # Check Workflow config exists (reserved for future pipeline stages)
    assert config.workflow is not None

    # Check Export defaults
    assert config.export.format == "csv"

    # Check Property mapping
    assert config.output_directory == Path("results")


def test_load_from_yaml(tmp_path):
    """Test loading configuration from a YAML file."""
    config_data = {
        "project": {"name": "Test_Project", "output_directory": "/tmp/results"},
        "input": {"input_path": "/path/to/data.mgf", "format": "mgf"},
        "processing": {
            "min_intensity": 100.0,
            "noise_threshold": 500.0,
            "instrument": "QTOF",
            "mode": "positive",
            "solvents": [
                {"name": "Water", "formula": "H2O"},
                {"name": "Methanol", "formula": "CH4O"},
            ],
        },
        "similarity": {"algorithm": "modified_cosine", "min_score": 0.8},
        "export": {"format": "csv"},
    }

    config_file = tmp_path / "config.yaml"
    with open(config_file, "w") as f:
        yaml.dump(config_data, f)

    config = MassFlowConfig.from_yaml(config_file)

    assert config.project.name == "Test_Project"
    assert str(config.project.output_directory) == "/tmp/results"
    assert str(config.input.input_path) == "/path/to/data.mgf"

    assert config.processing.min_intensity == 100.0
    assert config.processing.noise_threshold == 500.0
    assert config.processing.instrument == "QTOF"
    assert config.processing.mode == "positive"
    assert len(config.processing.solvents) == 2
    assert config.processing.solvents[0].name == "Water"
    # Mass auto-derived from formula "H2O" by pyteomics
    assert abs(config.processing.solvents[0].mz - 18.010565) < 0.001
    assert config.processing.solvents[1].name == "Methanol"
    assert abs(config.processing.solvents[1].mz - 32.026215) < 0.001

    assert config.similarity.algorithm == "modified_cosine"
    assert config.export.format == "csv"


def test_load_file_not_found():
    """Test that FileNotFoundError is raised for missing config file."""
    with pytest.raises(FileNotFoundError):
        MassFlowConfig.from_yaml("nonexistent_config.yaml")


def test_invalid_yaml(tmp_path):
    """Test validation error for invalid YAML."""
    # Missing required 'input' field
    config_data = {"processing": {}}
    config_file = tmp_path / "invalid.yaml"
    with open(config_file, "w") as f:
        yaml.dump(config_data, f)

    with pytest.raises(ValueError):
        MassFlowConfig.from_yaml(config_file)


def test_input_path_validation():
    """Test input_path validation logic."""
    # Valid existing directory
    config = MassFlowConfig(input=InputConfig(input_path=Path(".")))
    assert config.input.input_path == Path(".")

    # Non-existing directory (should pass but might log warning in real usage, validator currently allows it)
    config = MassFlowConfig(input=InputConfig(input_path=Path("nonexistent")))
    assert config.input.input_path == Path("nonexistent")


def test_input_config_accepts_library_path_keyword():
    """Preferred library_path keyword should populate the library field."""
    config = InputConfig(
        input_path=Path("query.mgf"),
        library_path=Path("library.msp"),
        format="mgf",
    )

    assert config.library_path == Path("library.msp")


def test_input_config_accepts_reference_library_keyword_for_backward_compatibility():
    """Legacy reference_library keyword should still populate the library field."""
    config = InputConfig.model_validate(
        {
            "input_path": Path("query.mgf"),
            "reference_library": Path("library.msp"),
            "format": "mgf",
        }
    )

    assert config.library_path == Path("library.msp")


def test_load_from_yaml_accepts_library_path_alias(tmp_path):
    """YAML using library_path should load into the same input field."""
    config_data = {
        "project": {"name": "Alias_Test", "output_directory": "/tmp/results"},
        "input": {
            "input_path": "/path/to/data.mgf",
            "library_path": "/path/to/library.msp",
            "format": "mgf",
        },
    }

    config_file = tmp_path / "config_with_library_path.yaml"
    with open(config_file, "w") as f:
        yaml.dump(config_data, f)

    config = MassFlowConfig.from_yaml(config_file)

    assert str(config.input.input_path) == "/path/to/data.mgf"
    assert str(config.input.library_path) == "/path/to/library.msp"


def test_scientifically_impossible_values():
    """Test validation errors for scientifically impossible values."""
    with pytest.raises(ValidationError, match="ms1_tolerance cannot be negative"):
        MassFlowConfig(
            input=InputConfig(input_path=Path("test.mgf")),
            similarity={"algorithm": "cosine", "ms1_tolerance": -5.0},
        )

    with pytest.raises(ValidationError, match="min_intensity cannot be negative"):
        MassFlowConfig(
            input=InputConfig(input_path=Path("test.mgf")),
            processing={"min_intensity": -10.0},
        )

    with pytest.raises(ValidationError, match="min_score must be between 0.0 and 1.0"):
        MassFlowConfig(
            input=InputConfig(input_path=Path("test.mgf")),
            similarity={"algorithm": "cosine", "min_score": 1.5},
        )


@pytest.mark.parametrize("field_name", ["ms1_tolerance", "ms2_tolerance"])
@pytest.mark.parametrize("bad_value", [float("nan"), float("inf"), float("-inf")])
def test_nonfinite_mass_tolerances_rejected(field_name, bad_value):
    """Non-finite tolerances would otherwise silently empty candidate lists."""
    with pytest.raises(ValidationError, match=f"{field_name} must be finite"):
        MassFlowConfig(
            input=InputConfig(input_path=Path("test.mgf")),
            similarity={"algorithm": "cosine", field_name: bad_value},
        )


@pytest.mark.parametrize(
    ("bad_value", "message"),
    [
        (float("nan"), "resolution_ppm must be finite"),
        (float("inf"), "resolution_ppm must be finite"),
        (float("-inf"), "resolution_ppm must be finite"),
        (-5.0, "resolution_ppm cannot be negative"),
    ],
)
def test_invalid_resolution_ppm_rejected(bad_value, message):
    """Invalid ppm windows must fail validation instead of dropping all pairs."""
    with pytest.raises(ValidationError, match=message):
        MassFlowConfig(
            input=InputConfig(input_path=Path("test.mgf")),
            similarity={"algorithm": "cosine", "resolution_ppm": bad_value},
        )


def test_resolution_ppm_zero_and_positive_accepted():
    """Retain the supported exact (0 ppm) and positive ppm window semantics."""
    zero = MassFlowConfig(
        input=InputConfig(input_path=Path("test.mgf")),
        similarity={"algorithm": "cosine", "resolution_ppm": 0.0},
    )
    positive = MassFlowConfig(
        input=InputConfig(input_path=Path("test.mgf")),
        similarity={"algorithm": "cosine", "resolution_ppm": 10.0},
    )
    assert zero.similarity.resolution_ppm == 0.0
    assert positive.similarity.resolution_ppm == 10.0


@pytest.mark.parametrize("field_name", ["min_intensity", "noise_threshold"])
@pytest.mark.parametrize("bad_value", [float("nan"), float("inf"), float("-inf")])
def test_nonfinite_processing_intensity_thresholds_rejected(field_name, bad_value):
    """Non-finite thresholds would silently drop or mishandle every peak."""
    with pytest.raises(ValidationError, match=f"{field_name} must be finite"):
        MassFlowConfig(
            input=InputConfig(input_path=Path("test.mgf")),
            processing={field_name: bad_value},
        )


@pytest.mark.parametrize(
    ("field_name", "bad_value"),
    [
        ("mz_min", float("inf")),
        ("mz_max", float("nan")),
        ("mz_max", float("inf")),
        ("mz_max", float("-inf")),
        ("precursor_mz", float("nan")),
        ("precursor_mz", float("inf")),
        ("retention_time", float("nan")),
        ("retention_time", float("-inf")),
        ("decoy_mz_shift_da", float("inf")),
    ],
)
def test_nonfinite_processing_bounds_rejected(field_name, bad_value):
    """Non-finite m/z, time, and decoy bounds must fail validation."""
    with pytest.raises(ValidationError, match=f"{field_name} must be finite"):
        MassFlowConfig(
            input=InputConfig(input_path=Path("test.mgf")),
            processing={field_name: bad_value},
        )


@pytest.mark.parametrize("bad_value", [float("nan"), float("inf"), float("-inf")])
def test_nonfinite_solvent_mz_rejected(bad_value):
    """A non-finite solvent m/z is not a physical mass."""
    with pytest.raises(ValidationError, match="Solvent m/z must be finite"):
        SolventConfig(name="water", mz=bad_value)


@pytest.mark.parametrize("bad_value", [float("nan"), float("inf"), float("-inf")])
def test_nonfinite_legacy_tolerance_rejected(bad_value):
    """Legacy tolerance maps onto ms2_tolerance, so it must be finite too."""
    with pytest.raises(ValidationError, match="tolerance must be finite"):
        SimilarityConfig(tolerance=bad_value)


@pytest.mark.parametrize("bad_value", [float("nan"), float("inf")])
def test_nonfinite_consensus_weight_rejected(bad_value):
    """Non-finite consensus weights would poison the weighted score."""
    with pytest.raises(ValueError, match="finite positive weight"):
        SimilarityConfig(consensus_weights={"cosine": bad_value})


@pytest.mark.parametrize("field_name", ["hnsw_bin_width", "hnsw_mz_min", "hnsw_mz_max"])
def test_nonfinite_hnsw_bounds_rejected(field_name):
    """Infinite HNSW binning bounds cannot define a usable index range."""
    with pytest.raises(ValueError, match=f"{field_name} must be finite"):
        SimilarityConfig(**{field_name: float("inf")})


def test_finite_processing_and_similarity_bounds_accepted():
    """Retain zero and positive finite configuration values."""
    processing = ProcessingConfig(
        min_intensity=0.0,
        noise_threshold=0.0,
        mz_min=0.0,
        mz_max=2000.0,
        precursor_mz=195.087652,
        retention_time=12.5,
        decoy_mz_shift_da=1.0,
    )
    similarity = SimilarityConfig(
        ms1_tolerance=0.02,
        ms2_tolerance=0.02,
        consensus_weights={"cosine": 0.5, "modified_cosine": 0.5},
        hnsw_bin_width=1.0,
        hnsw_mz_min=0.0,
        hnsw_mz_max=2000.0,
    )
    solvent = SolventConfig(name="water", mz=18.010565)

    assert processing.mz_max == 2000.0
    assert similarity.ms2_tolerance == 0.02
    assert solvent.mz == 18.010565
