"""Observe the existing annotation pipeline; do not implement alternative matching."""

from __future__ import annotations

import argparse
import copy
import hashlib
import importlib.metadata
import json
import logging
import platform

import numpy as np
import resource
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any
from unittest.mock import patch

from MassFlow import io, processing, workflow
from MassFlow.config import MassFlowConfig
from MassFlow.similarity import SimilarityEngine
from scripts.validation_benchmark import dataset, dataset_validation, metrics
from scripts.benchmark_reporting import attribute_truth_candidates


def _scalar(value: Any) -> Any:
    """Convert production NumPy scalars, preserving strict JSON nonfinite rejection."""
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"Unsupported result type: {type(value).__name__}")


def _dump(path: Path, value: Any) -> None:
    """Write strict JSON; missing scientific values must be null, not NaN."""
    path.write_text(
        json.dumps(value, indent=2, allow_nan=False, sort_keys=True, default=_scalar)
        + "\n"
    )


def verify_parameters(parameters: dict[str, Any], expected: str) -> None:
    """Reject unsupported or altered frozen algorithm configuration.

    Parameters
    ----------
    parameters : dict
        Frozen benchmark configuration.
    expected : str
        Independently recorded canonical SHA256.

    Returns
    -------
    None
        Raises ValueError on schema drift or tampering.

    Examples
    --------
    >>> # verify_parameters(parameters, recorded_digest)
    """
    if parameters.get("schema_version") not in (1, 2):
        raise ValueError("Frozen parameters schema/digest mismatch")
    if parameters.get("schema_version") == 2:
        methods = parameters.get("methods")
        if not isinstance(methods, list) or not methods:
            raise ValueError("Frozen parameters schema 2 requires 'methods'")
        for method in methods:
            if not isinstance(method, dict) or not method.get("name"):
                raise ValueError("Every benchmark method needs a unique name")
            if method.get("algorithm") not in (
                "cosine",
                "modified_cosine",
                "spectral_entropy",
            ):
                raise ValueError(
                    f"Unsupported benchmark algorithm: {method.get('algorithm')!r}"
                )
        if len({method["name"] for method in methods}) != len(methods):
            raise ValueError("Benchmark method names must be unique")
    if dataset.manifest_digest(parameters) != expected:
        raise ValueError("Frozen parameters schema/digest mismatch")


def _git(*arguments: str) -> str:
    """Read local source identity without modifying Git state."""
    return subprocess.check_output(["git", *arguments], text=True).strip()


def _environment() -> dict[str, Any]:
    """Resolve distribution names correctly instead of looking up requirement strings."""
    versions: dict[str, str | None] = {}
    # ``massflow`` is the public/provenance key; the installable distribution is
    # ``massflow-msms`` because the PyPI name ``massflow`` is owned by an
    # unrelated project.
    distributions = {
        "massflow": "massflow-msms",
        "matchms": "matchms",
        "numpy": "numpy",
        "scipy": "scipy",
        "polars": "polars",
        "pyteomics": "pyteomics",
        "pydantic": "pydantic",
        "rdkit": "rdkit",
    }
    for key, name in distributions.items():
        try:
            versions[key] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[key] = None
    source_root = Path(__file__).resolve().parents[2]
    return {
        "application_commit": _git("rev-parse", "HEAD"),
        "dirty": bool(_git("status", "--porcelain")),
        "tracked_diff_sha256": hashlib.sha256(
            subprocess.check_output(["git", "diff", "HEAD"])
        ).hexdigest(),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "dependencies": versions,
        "lock_sha256": hashlib.sha256(
            (source_root / "uv.lock").read_bytes()
        ).hexdigest(),
        "pipeline": "MassFlow.workflow.run_annotation_pipeline",
        "seed": 42,
        "harness_source_sha256": {
            str(path.relative_to(source_root)): hashlib.sha256(
                path.read_bytes()
            ).hexdigest()
            for path in sorted(Path(__file__).parent.glob("*.py"))
        },
    }


def run_arm(
    queries: list[dataset.Record],
    library: list[dataset.Record],
    settings: dict[str, Any],
    output: Path,
    *,
    absent: set[str],
    excluded_accessions: set[str] | None = None,
    processing_settings: dict[str, Any] | None = None,
    query_identifiers: list[str] | None = None,
    reference_identifiers: list[str] | None = None,
    input_paths: tuple[Path, Path] | None = None,
    input_provenance: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Run production ingestion, processing, matching, estimation and native export.

    Parameters
    ----------
    queries : list[Record]
        Blinded queries selected before scoring.
    library : list[Record]
        Reference records with frozen source accessions and declared labels.
    settings : dict
        Exact production SimilarityConfig overrides.
    output : Path
        New empty output directory; existing results are never overwritten.
    absent : set[str]
        Connectivity groups deliberately absent from this library.

    Returns
    -------
    dict
        Machine-readable results, per-query outcomes and actual run metadata.

    Examples
    --------
    >>> # run_arm(queries, references, settings, Path('new-run'), absent=set())
    """
    output = output.resolve()
    if output.exists():
        raise ValueError(f"Refusing to overwrite benchmark run: {output}")
    if query_identifiers is None:
        query_identifiers = [f"query_{i:04d}" for i in range(len(queries))]
    if reference_identifiers is None:
        reference_identifiers = [record.accession for record in library]
    if len(query_identifiers) != len(queries) or len(set(query_identifiers)) != len(
        queries
    ):
        raise ValueError("Query identifiers must be unique and match query records")
    if len(reference_identifiers) != len(library) or len(
        set(reference_identifiers)
    ) != len(library):
        raise ValueError(
            "Reference identifiers must be unique and match library records"
        )
    leaked_absent = sorted(
        {record.connectivity for record in library if record.connectivity in absent}
    )
    if leaked_absent:
        raise ValueError(
            "Truth-absent connectivity groups remain in the library: "
            + ", ".join(leaked_absent)
        )
    output.mkdir(parents=True)
    if input_paths is None:
        query_spectra = [
            record.spectrum(identifier, blind=True)
            for record, identifier in zip(queries, query_identifiers)
        ]
        references = [record.spectrum(record.accession) for record in library]
        query_input_path = output / "query.mgf"
        library_input_path = output / "library.msp"
        io.save_spectra_to_mgf(query_spectra, query_input_path)
        io.save_spectra_to_msp(references, library_input_path)
    else:
        query_input_path = Path(input_paths[0]).resolve()
        library_input_path = Path(input_paths[1]).resolve()
    config = MassFlowConfig.model_validate(
        {
            "project": {"name": output.name, "output_directory": output / "native"},
            "input": {
                "input_path": query_input_path,
                "library_path": library_input_path,
                "format": "mgf",
            },
            "processing": processing_settings
            or {
                "filter_by_mz": False,
                "filter_min_peaks": True,
                "min_peaks": 3,
                "repair_inchi_inchikey_smiles": False,
            },
            "similarity": {
                **settings,
                "collect_retrieval_diagnostics": True,
            },
            "export": {"format": "csv"},
        }
    )
    # Disabling chemical-string repair prevents answer inference from blinded names;
    # real formula/adduct/5-ppm validation still executes on reference records.
    _dump(output / "effective_config.json", config.model_dump(mode="json"))
    captured: list[dict[str, Any]] = []
    seen: dict[str, set[str]] = defaultdict(set)
    reasons: dict[str, list[str]] = defaultdict(list)
    depth = 0
    original_search = SimilarityEngine.search
    original_load = io.load_spectra
    original_process = processing.process_spectra
    original_metadata = processing.metadata_processing
    original_peak = processing.peak_processing
    original_physics = processing.physical_integrity_reason

    def observe_search(engine: Any, *args: Any, **kwargs: Any) -> Any:
        nonlocal depth
        depth += 1
        try:
            result = original_search(engine, *args, **kwargs)
            if depth == 1:
                captured.extend(copy.deepcopy(result))
            return result
        finally:
            depth -= 1

    def observe_load(*args: Any, **kwargs: Any) -> Any:
        for spectrum in original_load(*args, **kwargs):
            seen["loaded"].add(str(spectrum.get("id")))
            yield spectrum

    def observe_process(*args: Any, **kwargs: Any) -> Any:
        for spectrum in original_process(*args, **kwargs):
            seen["processed"].add(str(spectrum.get("id")))
            yield spectrum

    def observe_metadata(spectrum: Any, *args: Any, **kwargs: Any) -> Any:
        result = original_metadata(spectrum, *args, **kwargs)
        if result is None and spectrum is not None:
            reasons[str(spectrum.get("id"))].append("metadata_processing")
        return result

    def observe_peak(spectrum: Any, *args: Any, **kwargs: Any) -> Any:
        result = original_peak(spectrum, *args, **kwargs)
        if result is None and spectrum is not None:
            reasons[str(spectrum.get("id"))].append("peak_processing")
        return result

    def observe_physics(spectrum: Any, *args: Any, **kwargs: Any) -> Any:
        result = original_physics(spectrum, *args, **kwargs)
        if result:
            reasons[str(spectrum.get("id"))].append("physical_integrity:" + result)
        return result

    begin = time.perf_counter()
    error = None
    results = []
    try:
        with (
            patch.object(SimilarityEngine, "search", observe_search),
            patch.object(io, "load_spectra", observe_load),
            patch.object(processing, "process_spectra", observe_process),
            patch.object(processing, "metadata_processing", observe_metadata),
            patch.object(processing, "peak_processing", observe_peak),
            patch.object(processing, "physical_integrity_reason", observe_physics),
        ):
            results = workflow.run_annotation_pipeline(config)
    except Exception as exception:
        error = f"{type(exception).__name__}: {exception}"
    elapsed = time.perf_counter() - begin
    processed = results[0].query_spectra if results else []
    scored_ids = (
        {str(s.get("id")) for s in processed}
        if results and results[0].status != "failed"
        else set()
    )
    reference_map = {
        identifier: record for identifier, record in zip(reference_identifiers, library)
    }
    for row in captured:
        reference_id = row["reference_id"]
        base = (
            reference_id[:-6]
            if row.get("is_decoy") and reference_id.endswith("_decoy")
            else reference_id
        )
        if base not in reference_map:
            raise ValueError(f"Untraceable reference ID: {reference_id}")
        row["inchikey"] = reference_map[base].inchikey
        # Q values are attached by the workflow to copies, not the observed search rows.
    exported = {
        r["query_id"]: r.get("q_value") for result in results for r in result.results
    }
    for row in captured:
        row["q_value"] = exported.get(row["query_id"])
    accounting = []
    target_query_ids = {
        str(row["query_id"]) for row in captured if not bool(row.get("is_decoy", False))
    }
    for i, record in enumerate(queries):
        identifier = query_identifiers[i]
        why = list(reasons.get(identifier, []))
        if identifier in scored_ids:
            state = "scored"
        elif identifier in seen["loaded"] and identifier not in seen["processed"]:
            state = "processing_rejected"
            if not why:
                why.append(
                    "minimum_peak_count"
                    if record.mz.size < config.processing.min_peaks
                    else "processing_drop_unclassified"
                )
        elif error or (results and results[0].status == "failed"):
            state = "pipeline_failed"
        elif identifier not in seen["loaded"]:
            state = "io_validation_rejected"
            why.append("io_validation")
        else:
            state = "processing_rejected"
            if not why:
                why.append(
                    "minimum_peak_count"
                    if record.mz.size < 3
                    else "processing_drop_unclassified"
                )
        if state == "scored":
            terminal_state = (
                "searched_with_qualified_target"
                if identifier in target_query_ids
                else "searched_without_qualified_target"
            )
        else:
            terminal_state = "processing_failed_or_rejected"
        if terminal_state == "searched_with_qualified_target":
            first_loss_stage = "not_applicable"
        elif terminal_state == "searched_without_qualified_target":
            first_loss_stage = "candidate_generation_or_gates_unresolved"
        elif state == "pipeline_failed":
            first_loss_stage = "pipeline_execution"
        elif why:
            first_reason = str(why[0])
            if first_reason.startswith("physical_integrity:"):
                first_loss_stage = "physical_integrity"
            elif first_reason in {
                "io_validation",
                "metadata_processing",
                "peak_processing",
                "minimum_peak_count",
                "processing_drop_unclassified",
            }:
                first_loss_stage = first_reason
            else:
                first_loss_stage = "processing_unclassified"
        else:
            first_loss_stage = "processing_unclassified"
        accounting.append(
            {
                "query_id": identifier,
                "accession": record.accession,
                "inchikey": record.inchikey,
                "connectivity": record.connectivity,
                "eligible": record.accession not in (excluded_accessions or set()),
                "present": record.connectivity not in absent,
                "state": state,
                "terminal_state": terminal_state,
                "first_loss_stage": first_loss_stage,
                "reasons": why
                + (
                    ["potential_spectral_leakage"]
                    if record.accession in (excluded_accessions or set())
                    else []
                ),
                "stratum": record.metadata["instrument_type"]
                + " | "
                + record.metadata["collision_energy"],
                "polarity": record.metadata["polarity"],
                "adduct": record.metadata["adduct"],
                "peak_count": len(record.mz),
                "source_sha256": record.source_sha256,
            }
        )
    reference_ledger = []
    for record_index, record in enumerate(library):
        identifier = reference_identifiers[record_index]
        why = list(reasons.get(identifier, []))
        if identifier in seen["processed"]:
            state = "processed"
        elif identifier not in seen["loaded"]:
            state = "io_validation_rejected"
            why.append("io_validation")
        else:
            state = "processing_rejected"
            if not why:
                why.append(
                    "minimum_peak_count"
                    if record.mz.size < config.processing.min_peaks
                    else "processing_drop_unclassified"
                )
        reference_ledger.append(
            {
                "record_uid": identifier,
                "accession": record.accession,
                "inchikey": record.inchikey,
                "source_path": record.source_path,
                "source_sha256": record.source_sha256,
                "source_url": f"https://raw.githubusercontent.com/MassBank/MassBank-data/{dataset.SOURCE_COMMIT}/{record.source_path}",
                "metadata": record.metadata,
                "state": state,
                "reasons": why,
            }
        )
    provenance = _environment()
    provenance.update(
        {
            "wall_seconds": elapsed,
            "peak_process_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            * (1 if platform.system() == "Darwin" else 1024),
            "memory_scope": "whole_process_high_water_including_earlier_arms",
            "query_sha256": hashlib.sha256(query_input_path.read_bytes()).hexdigest(),
            "library_sha256": hashlib.sha256(
                library_input_path.read_bytes()
            ).hexdigest(),
            "query_input_path": str(query_input_path),
            "library_input_path": str(library_input_path),
            "effective_config": config.model_dump(mode="json"),
            "input_mode": "frozen_dataset" if input_paths is not None else "generated",
        }
    )
    if input_provenance:
        provenance.update(input_provenance)
    fdr = results[0].fdr_summary if results else None
    calibration: dict[str, Any] = {
        "state": "estimated_uncalibrated"
        if fdr
        and fdr.get("n_decoy_competitions", 0) > 0
        and fdr.get("n_target_competitions", 0) > 0
        else "unavailable",
        "empirical_calibration": "pending",
        "counts": fdr,
        "method": "actual_production_pooled_query_maxima",
        "limitations": [
            "source_standard_labels_not_independently_authenticated",
            "no_independent_deployment_validation",
            "decoy_exchangeability_unvalidated",
            "query_q_not_candidate_specific",
        ],
        "threshold_diagnostics": [],
    }
    diagnostic_queries = [
        {
            key: value
            for key, value in query.items()
            if key not in {"terminal_state", "first_loss_stage"}
        }
        for query in accounting
    ]
    for threshold in (0.01, 0.05, 0.1, 1.0):
        accepted = [
            r
            for r in captured
            if r.get("q_value") is not None and r["q_value"] <= threshold
        ]
        diagnostic_metrics = metrics.evaluate(diagnostic_queries, accepted)
        calibration["threshold_diagnostics"].append(
            {
                "legacy_q_threshold": threshold,
                "counts": diagnostic_metrics["counts"],
                "observed_fdp": diagnostic_metrics["observed_fdp"],
                "interpretation": "descriptive_observed_FDP_only_not_error_control",
            }
        )
    reference_rejection_reasons: dict[str, list[str]] = {
        key: value for key, value in reasons.items() if key in reference_map
    }
    payload = {
        "schema_version": 1,
        "metrics": metrics.evaluate(accounting, captured),
        "queries": accounting,
        "calibration": calibration,
        "provenance": provenance,
        "error": error,
        "file_status": results[0].status if results else "failed",
        "fatal_errors": (
            results[0].fatal_errors
            if results
            else [error]
            if error is not None
            else ["No per-file result was returned."]
        ),
        "warnings": results[0].warnings if results else [],
        "candidate_rows": len(captured),
        "retrieval_diagnostics": (
            results[0].retrieval_diagnostics if results else None
        ),
        "reference_records_after_processing": len(
            seen["processed"] & set(reference_map)
        ),
        "reference_accounting": {
            "attempted": len(library),
            "states": dict(Counter(r["state"] for r in reference_ledger)),
            "rejection_reasons": dict(
                Counter(reason for r in reference_ledger for reason in r["reasons"])
            ),
        },
        "filter_observability": {
            "measured": [
                "io_validation",
                "metadata_processing",
                "peak_processing",
                "physical_integrity",
                "minimum_peak_count",
                "qualified_candidate_presence",
            ],
            "not_separately_observed": [
                "all_precursor_candidate_pairs",
                "all_adduct_candidate_pairs",
                "score_only_vs_matched_peak_only_rejections",
            ],
            "limitation": "Search exports qualified hits only. Empty candidate sets cannot distinguish precursor, score and peak-gate losses; no per-gate counts are inferred.",
        },
        "reference_rejection_reasons": reference_rejection_reasons,
    }
    truth_labels = {
        query_identifiers[query_index]: {
            "inchikey": record.inchikey,
            "connectivity": record.connectivity,
            "source": str(record.metadata.get("instrument_type", "unknown")),
            "peak_count": int(record.mz.size),
            "true_lib_records": [
                reference_identifiers[reference_index]
                for reference_index, reference in enumerate(library)
                if reference.inchikey == record.inchikey
            ],
        }
        for query_index, record in enumerate(queries)
    }
    truth_attribution = attribute_truth_candidates(
        truth_labels,
        results[0].results if results else [],
        config=config,
        prepared_library_path=str(output / "native" / "library_library.db"),
        run_diagnostics=(results[0].retrieval_diagnostics if results else None),
        identity_endpoint="inchikey",
    )
    accounting_by_id = {row["query_id"]: row for row in accounting}
    eligible_attributions: Counter[str] = Counter()
    for query_id, query_attribution in truth_attribution.get("by_query", {}).items():
        query_accounting = accounting_by_id[query_id]
        query_attribution["truth_identity_endpoint"] = "full InChIKey"
        query_attribution["benchmark_eligible"] = query_accounting["eligible"]
        query_attribution["truth_library_present_by_connectivity"] = query_accounting[
            "present"
        ]
        query_attribution["truth_reference_preparation_rejections"] = {
            reference_id: reference_rejection_reasons.get(reference_id, [])
            for reference_id in query_attribution.get(
                "truth_reference_ids_missing_after_preparation", []
            )
        }
        if query_accounting["eligible"]:
            eligible_attributions[str(query_attribution["attribution"])] += 1
    truth_attribution["primary_eligible_classification_counts"] = dict(
        sorted(eligible_attributions.items())
    )
    payload["truth_attribution"] = truth_attribution

    for name, values in [
        ("queries", accounting),
        ("candidates", captured),
        ("references", reference_ledger),
    ]:
        (output / f"{name}.jsonl").write_text(
            "".join(
                json.dumps(row, allow_nan=False, sort_keys=True, default=_scalar) + "\n"
                for row in values
            )
        )
    _dump(output / "result.json", payload)
    return payload


def _arm_absent_groups(arm: str, selection: dict[str, Any]) -> set[str]:
    """Resolve frozen L0/L50 arm names without inferring labels from outcomes."""
    if arm in {"present", "L0"}:
        return set()
    if arm in {"mixed", "L50"}:
        return set(selection["absent_groups"])
    raise ValueError(f"Unsupported frozen benchmark arm: {arm!r}")


def _record_from_frozen(
    record: dict[str, Any],
    spectrum: Any,
    source_asset: dict[str, Any],
) -> dataset.Record:
    """Create the accounting wrapper for one validated frozen spectrum."""
    measurement = record["measurement"]
    precursor = measurement["precursor_mz"]
    collision_energy = measurement["collision_energy_original"] or (
        f"{measurement['collision_energy_value']} {measurement['collision_energy_unit']}"
        if measurement["collision_energy_value"] is not None
        else ""
    )
    metadata = {
        "name": spectrum.get("compound_name") or record["record_uid"],
        "instrument_type": measurement["analyzer"] or "unknown",
        "collision_energy": collision_energy,
        "polarity": measurement["polarity"],
        "adduct": measurement["adduct"],
        "charge": measurement["charge"],
    }
    accession = record["source"]["accession"] or record["record_uid"]
    return dataset.Record(
        accession=str(accession),
        inchikey=str(record["chemical_identity"]["standardized_inchikey"]),
        precursor_mz=float(precursor) if precursor is not None else float("nan"),
        mz=np.asarray(spectrum.peaks.mz, dtype=np.float64).copy(),
        intensities=np.asarray(spectrum.peaks.intensities, dtype=np.float64).copy(),
        metadata=metadata,
        source_path=f"{record['source']['namespace']}/{accession}",
        source_sha256=str(source_asset["sha256"]),
    )


def _methods_from_parameters(parameters: dict[str, Any]) -> list[dict[str, Any]]:
    """Resolve schema 1/2 method definitions without altering frozen choices."""
    if parameters["schema_version"] == 1:
        return [
            {"name": str(algorithm), "algorithm": str(algorithm)}
            for algorithm in parameters["algorithms"]
        ]
    return list(parameters["methods"])


def run_frozen_dataset(
    dataset_directory: Path,
    parameters: dict[str, Any],
    expected_parameters_sha256: str,
    expected_manifest_sha256: str,
    output: Path,
) -> dict[str, Any]:
    """Run the approved MVB-1 arms only from a validated frozen dataset."""
    output = output.resolve()
    if output.exists():
        raise ValueError(f"Refusing to overwrite benchmark output: {output}")
    if not expected_manifest_sha256:
        raise ValueError("Require an independent frozen manifest SHA-256 pin")
    bundle = dataset_validation.load_validated_dataset_bundle(
        dataset_directory,
        expected_manifest_sha256=expected_manifest_sha256,
    )
    verify_parameters(parameters, expected_parameters_sha256)
    arms = parameters.get("arms")
    if (
        not isinstance(arms, list)
        or not arms
        or any(arm not in {"L0", "L50"} for arm in arms)
        or len(set(arms)) != len(arms)
    ):
        raise ValueError("Frozen MVB-1 parameters require unique L0/L50 arms")
    if not isinstance(parameters.get("processing"), dict) or not isinstance(
        parameters.get("similarity"), dict
    ):
        raise ValueError("Frozen MVB-1 parameters need processing and similarity")
    methods = _methods_from_parameters(parameters)
    records = bundle["records"]
    assets_by_id = bundle["assets_by_id"]
    labels = bundle["labels"]
    query_spectra = bundle["query_spectra"]
    query_ids = [str(spectrum.get("id")) for spectrum in query_spectra]
    query_records = [
        _record_from_frozen(
            records[identifier],
            spectrum,
            assets_by_id[records[identifier]["source"]["asset_id"]],
        )
        for identifier, spectrum in zip(query_ids, query_spectra)
    ]
    dataset_provenance = {
        "dataset_id": bundle["report"]["dataset_id"],
        "dataset_manifest_sha256": bundle["report"]["manifest_sha256"],
        "dataset_counts": bundle["report"]["counts"],
        "dataset_status": bundle["report"]["status"],
    }
    excluded_query_accessions = {
        str(records[identifier]["source"]["accession"] or identifier)
        for identifier in query_ids
        if records[identifier]["selection"]["disposition"] != "eligible"
    }
    output.mkdir(parents=True)
    _dump(output / "dataset_validation_report.json", bundle["report"])
    summaries: dict[str, Any] = {}
    for arm in arms:
        library_spectra = bundle["libraries"][arm]
        reference_ids = [str(spectrum.get("id")) for spectrum in library_spectra]
        reference_records = [
            _record_from_frozen(
                records[identifier],
                spectrum,
                assets_by_id[records[identifier]["source"]["asset_id"]],
            )
            for identifier, spectrum in zip(reference_ids, library_spectra)
        ]
        absent = {
            str(query_record.connectivity)
            for query_identifier, query_record in zip(query_ids, query_records)
            if not labels[query_identifier]["truth_present_by_library"][arm]
        }
        for method in methods:
            name = f"{arm}-{method['name']}"
            settings = {
                **parameters["similarity"],
                "algorithm": method["algorithm"],
                **method.get("overrides", {}),
            }
            summaries[name] = run_arm(
                query_records,
                reference_records,
                settings,
                output / name,
                absent=absent,
                excluded_accessions=excluded_query_accessions,
                processing_settings=parameters["processing"],
                query_identifiers=query_ids,
                reference_identifiers=reference_ids,
                input_paths=(
                    bundle["query_path"],
                    bundle["library_paths"][arm],
                ),
                input_provenance=dataset_provenance,
            )
    summary = {
        "schema_version": 1,
        "dataset_manifest_sha256": expected_manifest_sha256,
        "parameters_digest": expected_parameters_sha256,
        "execution_status": "failed"
        if any(value["file_status"] == "failed" for value in summaries.values())
        else "completed",
        "dataset": dataset_provenance,
        "runs": summaries,
    }
    _dump(output / "summary.json", summary)
    print(
        json.dumps(
            {key: value["metrics"]["counts"] for key, value in summaries.items()},
            indent=2,
        )
    )
    return summary


def _main() -> None:
    """Freeze/run legacy diagnostic or validate/run a validated frozen dataset."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["freeze", "run", "validate", "run-frozen"])
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--dataset", type=Path)
    parser.add_argument("--manifest-sha256", required=False)
    parser.add_argument("--parameters", type=Path)
    parser.add_argument("--parameters-sha256")
    args = parser.parse_args()
    if args.command == "validate":
        if args.dataset is None:
            raise ValueError("validate requires --dataset")
        report = dataset_validation.validate_dataset(
            args.dataset, expected_manifest_sha256=args.manifest_sha256
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        if not report["valid"]:
            raise SystemExit(1)
        return
    if args.command == "run-frozen":
        if (
            args.dataset is None
            or args.output is None
            or args.parameters is None
            or not args.parameters_sha256
            or not args.manifest_sha256
        ):
            raise ValueError(
                "run-frozen requires --dataset, --output, --manifest-sha256, "
                "--parameters and --parameters-sha256"
            )
        parameters = json.loads(args.parameters.read_text())
        summary = run_frozen_dataset(
            args.dataset,
            parameters,
            args.parameters_sha256,
            args.manifest_sha256,
            args.output,
        )
        if summary["execution_status"] == "failed":
            raise SystemExit(1)
        return
    if args.cache is None or args.output is None or args.manifest is None:
        raise ValueError("freeze/run require --cache, --output and --manifest")
    records, inventory = dataset._load_archive(dataset._fetch(args.cache))
    queries, library, selection = dataset._select(records, 20, 100)
    if args.command == "freeze":
        if args.manifest.exists():
            raise ValueError("Refusing to overwrite frozen manifest")
        args.manifest.parent.mkdir(parents=True, exist_ok=True)
        manifest = {
            "schema_version": 1,
            "dataset_id": "massbank-ae-diagnostic-v1",
            "source": {
                "url": dataset.SOURCE_URL,
                "commit": dataset.SOURCE_COMMIT,
                "sha256": dataset.SOURCE_SHA256,
                "license": "CC BY or CC0 per included record",
                "accessed_on_utc": time.strftime("%Y-%m-%d", time.gmtime()),
            },
            "selection": selection,
            "criteria": {
                "query_source": "Athens_Univ",
                "reference_source": "Eawag",
                "confidence": "standard compound",
                "polarity": "POSITIVE",
                "adduct": "[M+H]+",
                "ms_level": "MS2",
                "split_unit": "connectivity",
                "selection_order": "SHA256(massflow-mvb1-v1|connectivity)",
                "study_state": "diagnostic_not_confirmatory",
                "protocol_amendments": [
                    "Restrict source laboratories prospectively to Athens queries and Eawag references.",
                    "Deposited processed centroid peak lists; raw centroiding and independent standard identity are not universally verifiable.",
                    "Numba prefilter disabled because main has known mixed-frame defect; no thresholds tuned to outcomes.",
                    "Diagnostic data execution is allowed despite unresolved release qualification.",
                ],
            },
            "queries": [
                {
                    "accession": r.accession,
                    "inchikey": r.inchikey,
                    "source_path": r.source_path,
                    "sha256": r.source_sha256,
                    "metadata": r.metadata,
                }
                for r in queries
            ],
            "reference_accessions": [r.accession for r in library],
            "inventory_counts": inventory["counts"],
        }
        _dump(args.manifest, manifest)
        print(dataset.manifest_digest(manifest))
        return
    if not args.parameters or not args.parameters_sha256:
        raise ValueError(
            "Require frozen --parameters and independent --parameters-sha256"
        )
    parameters = json.loads(args.parameters.read_text())
    verify_parameters(parameters, args.parameters_sha256)
    manifest = json.loads(args.manifest.read_text())
    if not args.manifest_sha256:
        raise ValueError("Require independent --manifest-sha256 pin")
    dataset.verify_manifest(manifest, args.manifest_sha256)
    if [r.accession for r in queries] != [q["accession"] for q in manifest["queries"]]:
        raise ValueError("Source selection changed")
    if [r.accession for r in library] != manifest["reference_accessions"]:
        raise ValueError("Library membership changed")
    if args.output.exists():
        raise ValueError("Refusing to overwrite benchmark output")
    args.output.mkdir(parents=True)
    _dump(args.output / "inventory.json", inventory)
    leakage = dataset.audit_leakage(queries, library)
    _dump(args.output / "leakage.json", leakage)
    excluded = {
        pair["query_accession"]
        for pair in leakage["exact_cross_pairs"] + leakage["near_cross_pairs"]
    }
    summaries = {}
    for arm in parameters["arms"]:
        absent = _arm_absent_groups(str(arm), selection)
        selected_library = [r for r in library if r.connectivity not in absent]
        methods = _methods_from_parameters(parameters)
        for method in methods:
            name = f"{arm}-{method['name']}"
            settings = {
                **parameters["similarity"],
                "algorithm": method["algorithm"],
                **method.get("overrides", {}),
            }
            summaries[name] = run_arm(
                queries,
                selected_library,
                settings,
                args.output / name,
                absent=absent,
                excluded_accessions=excluded,
                processing_settings=parameters["processing"],
            )
    _dump(
        args.output / "summary.json",
        {
            "schema_version": 1,
            "manifest_digest": args.manifest_sha256,
            "parameters_digest": args.parameters_sha256,
            "execution_status": "failed"
            if any(v["file_status"] == "failed" for v in summaries.values())
            else "completed",
            "runs": summaries,
        },
    )
    print(
        json.dumps({k: v["metrics"]["counts"] for k, v in summaries.items()}, indent=2)
    )

    if any(v["file_status"] == "failed" for v in summaries.values()):
        raise SystemExit(1)


if __name__ == "__main__":
    logging.basicConfig(level=logging.WARNING)
    _main()
