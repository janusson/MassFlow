"""Semantic validation of a frozen MVB-1 dataset directory.

JSON-schema validity is necessary but not sufficient: this module checks asset
byte integrity, record references, inventory accounting, split/acquisition/
duplicate leakage, truth-present independence, truth-absent library removal,
rights and explicit adjudication states. It validates an already-frozen dataset;
it never promotes a draft or treats a schema-valid manifest as scientific
evidence.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np

from scripts.validation_benchmark import dataset

SCHEMA_DIRECTORY = (
    Path(__file__).resolve().parents[2] / "docs" / "validation" / "program"
)
REQUIRED_SIDECAR_KINDS = {
    "structures": "structures.jsonl",
    "acquisitions": "acquisitions.jsonl",
    "duplicates": "duplicates.jsonl",
    "selection": "selection.jsonl",
    "licenses": "licenses.jsonl",
    "labels": "labels.private.jsonl",
}
SEARCH_INPUT_FILENAMES = (
    "queries.mgf",
    "library-L0.msp",
    "library-L50.msp",
)
PEAK_HASH_POLICY_ID = "sorted-float64-mz-intensity-le-v1"
QUERY_FORBIDDEN_METADATA_KEYS = {
    "accession",
    "cas",
    "formula",
    "hmdb",
    "inchikey",
    "inchi",
    "iupac_name",
    "kegg",
    "library",
    "name",
    "original_inchikey",
    "pubchem",
    "smiles",
    "source_accession",
    "standardized_inchikey",
    "synonym",
    "synonyms",
    "title",
}
FULL_INCHIKEY = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
CONNECTIVITY_KEY = re.compile(r"^[A-Z]{14}$")
SHA256_HEX = re.compile(r"^[0-9a-f]{64}$")
URI = re.compile(r"^[A-Za-z][A-Za-z0-9+.-]*:")


class DatasetValidationError(ValueError):
    """Raised when a dataset fails required semantic validation."""

    def __init__(self, report: dict[str, Any]) -> None:
        self.report = report
        first = report["errors"][0]["message"] if report["errors"] else "unknown"
        super().__init__(f"Frozen dataset validation failed: {first}")


def _issue(code: str, message: str, **context: Any) -> dict[str, Any]:
    """Build one machine-readable validation error record."""
    return {"code": code, "message": message, **context}


def _strict_json_loads(text: str, *, source: str) -> Any:
    """Parse strict JSON without duplicate object keys or NaN constants."""

    def reject_constants(value: str) -> Any:
        raise ValueError(f"Non-finite JSON constant {value!r} in {source}")

    def reject_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        result: dict[str, Any] = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"Duplicate JSON object key {key!r} in {source}")
            result[key] = value
        return result

    return json.loads(
        text,
        parse_constant=reject_constants,
        object_pairs_hook=reject_duplicates,
    )


def _load_json(path: Path, errors: list[dict[str, Any]], code: str) -> Any:
    """Load strict JSON, recording a structured error instead of raising."""
    try:
        return _strict_json_loads(path.read_text(encoding="utf-8"), source=str(path))
    except (OSError, ValueError) as error:
        errors.append(_issue(code, f"Cannot read {path}: {error}", path=str(path)))
        return None


def _load_jsonl(
    path: Path, errors: list[dict[str, Any]], code: str
) -> list[dict[str, Any]]:
    """Load JSONL rows, rejecting blank or malformed lines."""
    if not path.is_file():
        errors.append(_issue(code, f"Required JSONL file is missing: {path}"))
        return []
    rows: list[dict[str, Any]] = []
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError as error:
        errors.append(_issue(code, f"Cannot read {path}: {error}"))
        return []
    for line_number, line in enumerate(lines, 1):
        if not line.strip():
            errors.append(_issue(code, f"Blank JSONL line at {path}:{line_number}"))
            continue
        try:
            row = _strict_json_loads(line, source=f"{path}:{line_number}")
        except ValueError as error:
            errors.append(
                _issue(code, f"Invalid JSONL row at {path}:{line_number}: {error}")
            )
            continue
        if not isinstance(row, dict):
            errors.append(
                _issue(
                    code,
                    f"JSONL row at {path}:{line_number} is not an object",
                )
            )
            continue
        rows.append(row)
    return rows


def _is_type(value: Any, expected: str) -> bool:
    """Check JSON schema primitive types, keeping booleans out of numbers."""
    if expected == "object":
        return isinstance(value, dict)
    if expected == "array":
        return isinstance(value, list)
    if expected == "string":
        return isinstance(value, str)
    if expected == "integer":
        return isinstance(value, int) and not isinstance(value, bool)
    if expected == "number":
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    if expected == "boolean":
        return isinstance(value, bool)
    if expected == "null":
        return value is None
    return False


def _matches_schema(value: Any, schema: dict[str, Any]) -> bool:
    """Return whether a value satisfies the supported JSON-schema subset."""
    if "const" in schema and value != schema["const"]:
        return False
    if "enum" in schema and value not in schema["enum"]:
        return False
    if "type" in schema:
        types = schema["type"]
        expected = types if isinstance(types, list) else [types]
        if not any(_is_type(value, item) for item in expected):
            return False
    if isinstance(value, str):
        if "minLength" in schema and len(value) < schema["minLength"]:
            return False
        if "pattern" in schema and re.search(schema["pattern"], value) is None:
            return False
        if schema.get("format") == "uri" and URI.search(value) is None:
            return False
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        if "minimum" in schema and value < schema["minimum"]:
            return False
        if "exclusiveMinimum" in schema and value <= schema["exclusiveMinimum"]:
            return False
    if isinstance(value, list):
        if "minItems" in schema and len(value) < schema["minItems"]:
            return False
        if schema.get("uniqueItems") and len(
            {json.dumps(item, sort_keys=True) for item in value}
        ) != len(value):
            return False
        if "items" in schema:
            if not all(_matches_schema(item, schema["items"]) for item in value):
                return False
    if isinstance(value, dict):
        required = schema.get("required", [])
        if any(key not in value for key in required):
            return False
        properties = schema.get("properties", {})
        if any(key not in properties for key in value):
            if schema.get("additionalProperties") is False:
                return False
        for key, subschema in properties.items():
            if key in value and not _matches_schema(value[key], subschema):
                return False
    for subschema in schema.get("allOf", []):
        if not _matches_schema(value, subschema):
            return False
    for subschema in schema.get("anyOf", []):
        if _matches_schema(value, subschema):
            break
    else:
        if "anyOf" in schema:
            return False
    if "if" in schema and _matches_schema(value, schema["if"]):
        if "then" in schema and not _matches_schema(value, schema["then"]):
            return False
    return True


def _validate_schema(
    value: Any,
    schema: dict[str, Any],
    path: str,
    errors: list[dict[str, Any]],
    code: str,
) -> None:
    """Validate against an existing repository JSON schema."""
    if not _matches_schema(value, schema):
        errors.append(_issue(code, f"{path} does not satisfy the recorded JSON schema"))


def _resolve_inside(root: Path, relative: str) -> Path | None:
    """Resolve a dataset-relative path and reject escapes outside the freeze."""
    candidate = Path(relative)
    if candidate.is_absolute():
        return None
    resolved = (root / candidate).resolve()
    try:
        resolved.relative_to(root.resolve())
    except ValueError:
        return None
    return resolved


def _sha256_file(path: Path) -> str:
    """Hash a file's exact bytes."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _assets_by_id(
    assets: list[dict[str, Any]],
    root: Path,
    errors: list[dict[str, Any]],
) -> tuple[dict[str, dict[str, Any]], dict[str, list[dict[str, Any]]]]:
    """Verify every declared asset's bytes and index assets by ID and kind."""
    by_id: dict[str, dict[str, Any]] = {}
    by_kind: dict[str, list[dict[str, Any]]] = {}
    for index, asset in enumerate(assets):
        asset_id = asset["asset_id"]
        if asset_id in by_id:
            errors.append(
                _issue(
                    "duplicate_asset_id",
                    f"Duplicate asset_id {asset_id!r}",
                    asset_id=asset_id,
                )
            )
        resolved = _resolve_inside(root, str(asset["local_path"]))
        if resolved is None:
            errors.append(
                _issue(
                    "asset_path_invalid",
                    f"Asset {asset_id!r} path escapes the dataset directory",
                    asset_id=asset_id,
                )
            )
        elif not resolved.is_file():
            errors.append(
                _issue(
                    "asset_missing",
                    f"Asset {asset_id!r} is missing: {asset['local_path']}",
                    asset_id=asset_id,
                )
            )
        else:
            actual_bytes = resolved.stat().st_size
            actual_sha256 = _sha256_file(resolved)
            if actual_bytes != int(asset["bytes"]):
                errors.append(
                    _issue(
                        "asset_byte_length_mismatch",
                        f"Asset {asset_id!r} has {actual_bytes} bytes, "
                        f"manifest declares {asset['bytes']}",
                        asset_id=asset_id,
                    )
                )
            if actual_sha256 != asset["sha256"]:
                errors.append(
                    _issue(
                        "asset_sha256_mismatch",
                        f"Asset {asset_id!r} SHA-256 differs from manifest",
                        asset_id=asset_id,
                    )
                )
        by_id[asset_id] = asset
        by_kind.setdefault(str(asset["kind"]), []).append(asset)
    return by_id, by_kind


def canonical_peak_sha256(
    mz: np.ndarray, intensities: np.ndarray, policy_id: str
) -> str:
    """Hash raw float64 peaks with the declared MVB-1 peak-hash policy."""
    if policy_id != PEAK_HASH_POLICY_ID:
        raise ValueError(f"Unsupported peak hash policy: {policy_id!r}")
    mz_array = np.asarray(mz, dtype="<f8")
    intensity_array = np.asarray(intensities, dtype="<f8")
    if mz_array.ndim != 1 or intensity_array.ndim != 1:
        raise ValueError("Peak arrays must be one-dimensional")
    if mz_array.size != intensity_array.size:
        raise ValueError("Peak arrays must have equal length")
    return hashlib.sha256(mz_array.tobytes() + intensity_array.tobytes()).hexdigest()


def _required_asset_path(
    root: Path,
    by_kind: dict[str, list[dict[str, Any]]],
    kind: str,
    filename: str,
    errors: list[dict[str, Any]],
) -> Path | None:
    """Resolve the single mandatory sidecar asset of a declared kind."""
    candidates = by_kind.get(kind, [])
    if not candidates:
        errors.append(
            _issue(
                "missing_manifest_asset",
                f"Frozen manifest needs an asset of kind {kind!r} ({filename})",
            )
        )
        return None
    if len(candidates) != 1:
        errors.append(
            _issue(
                "ambiguous_manifest_asset",
                f"Frozen manifest has {len(candidates)} assets of kind {kind!r}",
            )
        )
    asset = candidates[0]
    if Path(str(asset["local_path"])).name != filename:
        errors.append(
            _issue(
                "sidecar_name_mismatch",
                f"Asset kind {kind!r} must point at {filename}",
                asset_id=asset["asset_id"],
            )
        )
    resolved = _resolve_inside(root, str(asset["local_path"]))
    if resolved is None or not resolved.is_file():
        return None
    return resolved


def _check_record_references(
    records: dict[str, dict[str, Any]],
    assets: dict[str, dict[str, Any]],
    errors: list[dict[str, Any]],
) -> None:
    """Verify source assets, parser ordinals and derivative-parent references."""
    source_ordinals: dict[tuple[str, int], str] = {}
    for uid, record in records.items():
        source = record["source"]
        asset_id = source["asset_id"]
        if asset_id not in assets:
            errors.append(
                _issue(
                    "unresolved_source_asset",
                    f"Record {uid} references unknown source asset {asset_id}",
                    record_uid=uid,
                )
            )
        ordinal_key = (str(asset_id), int(source["parser_ordinal"]))
        if ordinal_key in source_ordinals:
            errors.append(
                _issue(
                    "duplicate_parser_ordinal",
                    f"Records {source_ordinals[ordinal_key]} and {uid} share "
                    f"source asset/ordinal {ordinal_key}",
                    record_uid=uid,
                )
            )
        source_ordinals[ordinal_key] = uid
        for parent in record["lineage"]["derivative_parent_uids"]:
            if parent == uid or parent not in records:
                errors.append(
                    _issue(
                        "unresolved_derivative_parent",
                        f"Record {uid} has invalid derivative parent {parent}",
                        record_uid=uid,
                    )
                )


def _check_structures_and_adjudication(
    records: dict[str, dict[str, Any]],
    rows: list[dict[str, Any]],
    errors: list[dict[str, Any]],
) -> None:
    """Require one consistent structure row per record with explicit adjudication."""
    seen: set[str] = set()
    for row in rows:
        uid = row.get("record_uid")
        if not isinstance(uid, str) or uid not in records:
            errors.append(
                _issue(
                    "unresolved_structure_record",
                    f"Structure row references unknown record {uid!r}",
                )
            )
            continue
        if uid in seen:
            errors.append(
                _issue(
                    "duplicate_structure_row",
                    f"Multiple structure rows for record {uid}",
                    record_uid=uid,
                )
            )
            continue
        seen.add(uid)
        record_identity = records[uid]["chemical_identity"]
        for field in (
            "original_inchikey",
            "standardized_inchikey",
            "connectivity_key",
            "standardization_policy_id",
            "truth_tier",
            "truth_evidence",
        ):
            if row.get(field) != record_identity.get(field):
                errors.append(
                    _issue(
                        "structure_record_mismatch",
                        f"Structure row for {uid} disagrees with record field {field}",
                        record_uid=uid,
                    )
                )
        standardized = row.get("standardized_inchikey")
        connectivity = row.get("connectivity_key")
        if isinstance(standardized, str) and FULL_INCHIKEY.fullmatch(standardized):
            if connectivity != standardized.split("-")[0]:
                errors.append(
                    _issue(
                        "inconsistent_connectivity_key",
                        f"Structure row for {uid} has mismatched connectivity key",
                        record_uid=uid,
                    )
                )
        adjudication = row.get("adjudication")
        if not isinstance(adjudication, dict):
            errors.append(
                _issue(
                    "missing_adjudication",
                    f"Structure row for {uid} needs explicit adjudication state",
                    record_uid=uid,
                )
            )
            continue
        status = adjudication.get("status")
        adjudicator = adjudication.get("adjudicator")
        evidence = adjudication.get("evidence")
        if status not in {"adjudicated", "unresolved"}:
            errors.append(
                _issue(
                    "invalid_adjudication",
                    f"Structure row for {uid} has invalid adjudication status",
                    record_uid=uid,
                )
            )
        if status == "adjudicated" and (
            not isinstance(adjudicator, str)
            or not adjudicator.strip()
            or not isinstance(evidence, list)
            or not any(isinstance(item, str) and item.strip() for item in evidence)
        ):
            errors.append(
                _issue(
                    "unsupported_adjudication",
                    f"Adjudicated structure row for {uid} needs adjudicator and evidence",
                    record_uid=uid,
                )
            )
        record = records[uid]
        selection = record["selection"]
        primary = selection["disposition"] == "eligible" and any(
            role in selection["roles"] for role in ("query", "reference")
        )
        if (primary or record_identity["truth_tier"] == "verified_standard") and (
            status != "adjudicated"
        ):
            errors.append(
                _issue(
                    "unresolved_adjudication",
                    f"Primary/verified record {uid} has unresolved structure adjudication",
                    record_uid=uid,
                )
            )
        if primary and (
            not isinstance(standardized, str)
            or FULL_INCHIKEY.fullmatch(standardized) is None
            or not isinstance(connectivity, str)
            or CONNECTIVITY_KEY.fullmatch(connectivity) is None
            or standardized.split("-")[0] != connectivity
        ):
            errors.append(
                _issue(
                    "invalid_primary_structure_identity",
                    f"Primary record {uid} needs valid full and connectivity keys",
                    record_uid=uid,
                )
            )
    missing = sorted(set(records) - seen)
    for uid in missing:
        errors.append(
            _issue(
                "missing_structure_row",
                f"Record {uid} has no structures.jsonl row",
                record_uid=uid,
            )
        )


def _check_acquisitions(
    records: dict[str, dict[str, Any]],
    rows: list[dict[str, Any]],
    errors: list[dict[str, Any]],
) -> None:
    """Require acquisition groups for primary records and consistent membership."""
    rows_by_group: dict[str, dict[str, Any]] = {}
    members_by_group: dict[str, list[str]] = {}
    for row in rows:
        group_id = row.get("acquisition_group_id")
        if not isinstance(group_id, str) or not group_id:
            errors.append(
                _issue("invalid_acquisition_row", "Acquisition row lacks group ID")
            )
            continue
        if group_id in rows_by_group:
            errors.append(
                _issue(
                    "duplicate_acquisition_group",
                    f"Multiple acquisition rows for {group_id}",
                    acquisition_group_id=group_id,
                )
            )
            continue
        rows_by_group[group_id] = row
        members = row.get("record_uids")
        if not isinstance(members, list) or not members:
            errors.append(
                _issue(
                    "invalid_acquisition_row",
                    f"Acquisition group {group_id} needs record_uids",
                    acquisition_group_id=group_id,
                )
            )
            continue
        seen_members: set[str] = set()
        for uid in members:
            if not isinstance(uid, str) or uid not in records:
                errors.append(
                    _issue(
                        "unresolved_acquisition_record",
                        f"Acquisition group {group_id} references unknown record {uid!r}",
                        acquisition_group_id=group_id,
                    )
                )
                continue
            if uid in seen_members:
                errors.append(
                    _issue(
                        "duplicate_acquisition_member",
                        f"Acquisition group {group_id} repeats record {uid}",
                        acquisition_group_id=group_id,
                    )
                )
            seen_members.add(uid)
            membership = members_by_group.setdefault(uid, [])
            membership.append(group_id)
            lineage = records[uid]["lineage"]
            if lineage["acquisition_group_id"] != group_id:
                errors.append(
                    _issue(
                        "acquisition_membership_mismatch",
                        f"Record {uid} lineage disagrees with acquisition group {group_id}",
                        record_uid=uid,
                    )
                )
            if (
                lineage["raw_file_sha256"] is not None
                and row.get("raw_file_sha256") is not None
                and lineage["raw_file_sha256"] != row.get("raw_file_sha256")
            ):
                errors.append(
                    _issue(
                        "acquisition_raw_hash_mismatch",
                        f"Record {uid} raw-file hash disagrees with acquisition group",
                        record_uid=uid,
                    )
                )
    for uid, record in records.items():
        lineage = record["lineage"]
        selection = record["selection"]
        primary = selection["disposition"] == "eligible" and any(
            role in selection["roles"] for role in ("query", "reference")
        )
        group_id = lineage["acquisition_group_id"]
        if group_id is None:
            if primary:
                errors.append(
                    _issue(
                        "missing_acquisition_group",
                        f"Primary record {uid} has no acquisition group",
                        record_uid=uid,
                    )
                )
            continue
        if group_id not in rows_by_group:
            errors.append(
                _issue(
                    "unresolved_acquisition_group",
                    f"Record {uid} references unknown acquisition group {group_id}",
                    record_uid=uid,
                )
            )
        elif members_by_group.get(uid) != [group_id]:
            if not members_by_group.get(uid):
                errors.append(
                    _issue(
                        "missing_acquisition_membership",
                        f"Acquisition group {group_id} omits record {uid}",
                        record_uid=uid,
                    )
                )
        if primary and not lineage["independence_evidence"]:
            errors.append(
                _issue(
                    "missing_independence_evidence",
                    f"Primary record {uid} has no acquisition lineage evidence",
                    record_uid=uid,
                )
            )


def _check_duplicates(
    records: dict[str, dict[str, Any]],
    rows: list[dict[str, Any]],
    errors: list[dict[str, Any]],
) -> None:
    """Require explicit duplicate-component decisions and consistent membership."""
    by_component: dict[str, dict[str, Any]] = {}
    for row in rows:
        component_id = row.get("duplicate_component_id")
        if not isinstance(component_id, str) or not component_id:
            errors.append(
                _issue("invalid_duplicate_row", "Duplicate row lacks component ID")
            )
            continue
        if component_id in by_component:
            errors.append(
                _issue(
                    "duplicate_duplicate_component",
                    f"Multiple duplicate rows for {component_id}",
                    duplicate_component_id=component_id,
                )
            )
            continue
        by_component[component_id] = row
        members = row.get("record_uids")
        if (
            not isinstance(members, list)
            or not members
            or not all(isinstance(item, str) for item in members)
        ):
            errors.append(
                _issue(
                    "invalid_duplicate_row",
                    f"Duplicate component {component_id} needs record_uids",
                    duplicate_component_id=component_id,
                )
            )
            continue
        if set(members) != {
            uid
            for uid, record in records.items()
            if record["lineage"]["duplicate_component_id"] == component_id
        }:
            errors.append(
                _issue(
                    "duplicate_component_membership_mismatch",
                    f"Duplicate component {component_id} membership disagrees with records",
                    duplicate_component_id=component_id,
                )
            )
        for uid in members:
            if uid not in records:
                errors.append(
                    _issue(
                        "unresolved_duplicate_record",
                        f"Duplicate component {component_id} references unknown record {uid!r}",
                        duplicate_component_id=component_id,
                    )
                )
        for field in ("rule_id", "rule_version"):
            if not isinstance(row.get(field), str) or not row[field].strip():
                errors.append(
                    _issue(
                        "invalid_duplicate_row",
                        f"Duplicate component {component_id} lacks {field}",
                        duplicate_component_id=component_id,
                    )
                )
        if not isinstance(row.get("evidence"), list) or not any(
            isinstance(item, str) and item.strip() for item in row.get("evidence", [])
        ):
            errors.append(
                _issue(
                    "invalid_duplicate_row",
                    f"Duplicate component {component_id} lacks source evidence",
                    duplicate_component_id=component_id,
                )
            )
        decision = row.get("decision")
        adjudication = row.get("adjudication")
        if decision not in {"retained", "excluded"}:
            errors.append(
                _issue(
                    "invalid_duplicate_decision",
                    f"Duplicate component {component_id} has invalid decision",
                    duplicate_component_id=component_id,
                )
            )
        if not isinstance(adjudication, dict) or adjudication.get("status") not in {
            "adjudicated",
            "unresolved",
        }:
            errors.append(
                _issue(
                    "missing_duplicate_adjudication",
                    f"Duplicate component {component_id} lacks explicit adjudication",
                    duplicate_component_id=component_id,
                )
            )
        elif adjudication.get("status") != "adjudicated" or not (
            isinstance(adjudication.get("adjudicator"), str)
            and adjudication["adjudicator"].strip()
            and isinstance(adjudication.get("evidence"), list)
            and any(
                isinstance(item, str) and item.strip()
                for item in adjudication["evidence"]
            )
        ):
            errors.append(
                _issue(
                    "unresolved_duplicate_adjudication",
                    f"Duplicate component {component_id} is not explicitly adjudicated",
                    duplicate_component_id=component_id,
                )
            )
        if decision == "excluded":
            for uid in members:
                if (
                    uid in records
                    and records[uid]["selection"]["disposition"] == "eligible"
                ):
                    errors.append(
                        _issue(
                            "eligible_excluded_duplicate",
                            f"Eligible record {uid} belongs to excluded duplicate component",
                            record_uid=uid,
                        )
                    )
    for uid, record in records.items():
        component_id = record["lineage"]["duplicate_component_id"]
        if component_id not in by_component:
            errors.append(
                _issue(
                    "unresolved_duplicate_component",
                    f"Record {uid} references unknown duplicate component {component_id}",
                    record_uid=uid,
                )
            )


def _check_selection(
    records: dict[str, dict[str, Any]],
    rows: list[dict[str, Any]],
    errors: list[dict[str, Any]],
) -> tuple[dict[str, set[str]], set[str], int]:
    """Reconcile inventory counts, selection splits and library membership."""
    inventory = [row for row in rows if row.get("kind") == "inventory"]
    record_rows = [row for row in rows if row.get("kind") == "record"]
    if any(row.get("kind") not in {"inventory", "record"} for row in rows):
        errors.append(
            _issue(
                "invalid_selection_row",
                "selection.jsonl rows must declare kind 'inventory' or 'record'",
            )
        )
    if len(inventory) != 1:
        errors.append(
            _issue(
                "invalid_inventory_summary",
                f"selection.jsonl needs exactly one inventory row, found {len(inventory)}",
            )
        )
    counts: dict[str, Any] = {}
    if inventory:
        raw_counts = inventory[0].get("counts")
        if not isinstance(raw_counts, dict):
            errors.append(
                _issue("invalid_inventory_summary", "Inventory row lacks counts object")
            )
        else:
            counts = raw_counts
        for key in (
            "imported",
            "eligible",
            "excluded",
            "challenge",
            "queries_selected",
        ):
            value = counts.get(key)
            if not isinstance(value, int) or isinstance(value, bool) or value < 0:
                errors.append(
                    _issue(
                        "invalid_inventory_count",
                        f"Inventory count {key!r} must be a non-negative integer",
                    )
                )
        if not isinstance(inventory[0].get("recorded_at"), str) or not inventory[0].get(
            "recorded_at"
        ):
            errors.append(
                _issue("invalid_inventory_summary", "Inventory row lacks recorded_at")
            )
    actual_dispositions = Counter(
        record["selection"]["disposition"] for record in records.values()
    )
    expected_counts = {
        "imported": len(records),
        "eligible": actual_dispositions["eligible"],
        "excluded": actual_dispositions["excluded"],
        "challenge": actual_dispositions["challenge"],
    }
    if counts:
        for key, expected in expected_counts.items():
            if counts.get(key) != expected:
                errors.append(
                    _issue(
                        "inventory_count_mismatch",
                        f"Inventory {key} is {counts.get(key)!r}, ledger has {expected}",
                    )
                )
        if counts.get("eligible", 0) + counts.get("excluded", 0) + counts.get(
            "challenge", 0
        ) != counts.get("imported"):
            errors.append(
                _issue(
                    "inventory_partition_mismatch",
                    "eligible + excluded + challenge must equal imported",
                )
            )
    selected_queries = {
        uid
        for uid, record in records.items()
        if record["selection"]["disposition"] in {"eligible", "challenge"}
        and "query" in record["selection"]["roles"]
    }
    if counts and counts.get("queries_selected") != len(selected_queries):
        errors.append(
            _issue(
                "inventory_query_count_mismatch",
                f"Inventory queries_selected is {counts.get('queries_selected')!r}, "
                f"ledger has {len(selected_queries)}",
            )
        )
    seen: set[str] = set()
    ranks: set[int] = set()
    membership: dict[str, set[str]] = {}
    variants: set[str] = set()
    for row in record_rows:
        uid = row.get("record_uid")
        if not isinstance(uid, str) or uid not in records:
            errors.append(
                _issue(
                    "unresolved_selection_record",
                    f"Selection row references unknown record {uid!r}",
                )
            )
            continue
        if uid in seen:
            errors.append(
                _issue(
                    "duplicate_selection_row",
                    f"Multiple selection rows for record {uid}",
                    record_uid=uid,
                )
            )
            continue
        seen.add(uid)
        rank = row.get("selection_rank")
        if not isinstance(rank, int) or isinstance(rank, bool) or rank < 0:
            errors.append(
                _issue(
                    "invalid_selection_rank",
                    f"Selection row for {uid} has invalid rank",
                    record_uid=uid,
                )
            )
        elif rank in ranks:
            errors.append(
                _issue(
                    "duplicate_selection_rank",
                    f"Selection rank {rank} is repeated",
                    record_uid=uid,
                )
            )
        else:
            ranks.add(rank)
        record = records[uid]
        selection = record["selection"]
        if row.get("split") != selection["split"]:
            errors.append(
                _issue(
                    "selection_split_mismatch",
                    f"Selection split for {uid} disagrees with record",
                    record_uid=uid,
                )
            )
        if not isinstance(row.get("recorded_at"), str) or not row.get("recorded_at"):
            errors.append(
                _issue(
                    "missing_selection_timestamp",
                    f"Selection row for {uid} lacks recorded_at",
                    record_uid=uid,
                )
            )
        included = row.get("included_in_libraries")
        if not isinstance(included, list) or any(
            not isinstance(item, str) or not item for item in included
        ):
            errors.append(
                _issue(
                    "invalid_library_membership",
                    f"Selection row for {uid} needs included_in_libraries strings",
                    record_uid=uid,
                )
            )
            included = []
        if len(set(included)) != len(included):
            errors.append(
                _issue(
                    "invalid_library_membership",
                    f"Selection row for {uid} repeats a library variant",
                    record_uid=uid,
                )
            )
        membership[uid] = set(included)
        variants.update(included)
        if selection["disposition"] in {"excluded", "challenge"}:
            reason = row.get("exclusion_reason")
            if not isinstance(reason, str) or not reason.strip():
                errors.append(
                    _issue(
                        "missing_exclusion_reason",
                        f"Non-eligible record {uid} lacks exclusion_reason",
                        record_uid=uid,
                    )
                )
            if not selection["reasons"]:
                errors.append(
                    _issue(
                        "missing_exclusion_reason",
                        f"Non-eligible record {uid} has no record-level reason",
                        record_uid=uid,
                    )
                )
        else:
            if row.get("exclusion_reason") is not None:
                errors.append(
                    _issue(
                        "unexpected_exclusion_reason",
                        f"Eligible record {uid} carries an exclusion_reason",
                        record_uid=uid,
                    )
                )
        if "query" in selection["roles"]:
            if selection["split"] not in {"development", "test"}:
                errors.append(
                    _issue(
                        "invalid_query_split",
                        f"Query record {uid} must be development or test",
                        record_uid=uid,
                    )
                )
            if included:
                errors.append(
                    _issue(
                        "query_in_library",
                        f"Query record {uid} must not be included in a library variant",
                        record_uid=uid,
                    )
                )
        if included and (
            selection["disposition"] != "eligible"
            or "reference" not in selection["roles"]
        ):
            errors.append(
                _issue(
                    "noneligible_record_in_library",
                    f"Record {uid} in included_in_libraries is not an eligible reference",
                    record_uid=uid,
                )
            )
        if "reference" in selection["roles"] and selection["disposition"] == "eligible":
            if selection["split"] != "reference_only":
                errors.append(
                    _issue(
                        "invalid_reference_split",
                        f"Reference record {uid} must be reference_only",
                        record_uid=uid,
                    )
                )
            if not included:
                errors.append(
                    _issue(
                        "reference_missing_from_libraries",
                        f"Eligible reference {uid} is in no library variant",
                        record_uid=uid,
                    )
                )
    for uid in sorted(set(records) - seen):
        errors.append(
            _issue(
                "missing_selection_row",
                f"Record {uid} has no selection.jsonl row",
                record_uid=uid,
            )
        )
    if not variants:
        errors.append(
            _issue(
                "missing_library_variants",
                "No frozen library variants are recorded in selection.jsonl",
            )
        )
    if len(selected_queries) == 0:
        errors.append(
            _issue("empty_query_population", "Frozen dataset has no selected queries")
        )
    return membership, variants, len(selected_queries)


def _check_leakage(
    records: dict[str, dict[str, Any]],
    membership: dict[str, set[str]],
    errors: list[dict[str, Any]],
) -> None:
    """Detect development/test and query/reference leakage by all linkage types."""
    query_records = {
        uid: record
        for uid, record in records.items()
        if record["selection"]["disposition"] in {"eligible", "challenge"}
        and "query" in record["selection"]["roles"]
    }
    groups: dict[str, list[tuple[str, dict[str, Any]]]] = {
        "development": [],
        "test": [],
    }
    for uid, record in query_records.items():
        split = record["selection"]["split"]
        if split in groups:
            groups[split].append((uid, record))

    def values(pair: tuple[str, dict[str, Any]]) -> dict[str, str | None]:
        uid, record = pair
        identity = record["chemical_identity"]
        lineage = record["lineage"]
        return {
            "structure_key": identity["structure_key"],
            "standardized_inchikey": identity["standardized_inchikey"],
            "connectivity_key": identity["connectivity_key"],
            "acquisition_group_id": lineage["acquisition_group_id"],
            "duplicate_component_id": lineage["duplicate_component_id"],
            "raw_file_sha256": lineage["raw_file_sha256"],
        }

    dev_values = [values(item) for item in groups["development"]]
    test_values = [values(item) for item in groups["test"]]
    for field, code in (
        ("structure_key", "development_test_structure_leakage"),
        ("standardized_inchikey", "development_test_structure_leakage"),
        ("connectivity_key", "development_test_connectivity_leakage"),
        ("acquisition_group_id", "development_test_acquisition_leakage"),
        ("raw_file_sha256", "development_test_acquisition_leakage"),
        ("duplicate_component_id", "development_test_duplicate_leakage"),
    ):
        dev_set = {
            value[field] for value in dev_values if value[field] not in (None, "")
        }
        for test_value in test_values:
            candidate = test_value[field]
            if candidate not in (None, "") and candidate in dev_set:
                errors.append(
                    _issue(
                        code,
                        f"Development and test queries share {field}={candidate!r}",
                    )
                )

    query_acquisitions = {
        record["lineage"]["acquisition_group_id"]: uid
        for uid, record in query_records.items()
        if record["lineage"]["acquisition_group_id"] is not None
    }
    query_duplicates = {
        record["lineage"]["duplicate_component_id"]: uid
        for uid, record in query_records.items()
    }
    query_raw_hashes = {
        record["lineage"]["raw_file_sha256"]: uid
        for uid, record in query_records.items()
        if record["lineage"]["raw_file_sha256"] is not None
    }
    for uid, record in records.items():
        if (
            not record["selection"]["roles"]
            or "reference" not in record["selection"]["roles"]
        ):
            continue
        # Only records entering a library variant can leak into retrieval.
        if not membership.get(uid):
            continue
        lineage = record["lineage"]
        acquisition = lineage["acquisition_group_id"]
        if acquisition in query_acquisitions:
            errors.append(
                _issue(
                    "query_reference_acquisition_leakage",
                    f"Reference {uid} shares acquisition group {acquisition!r} "
                    f"with query {query_acquisitions[acquisition]}",
                    record_uid=uid,
                )
            )
        component = lineage["duplicate_component_id"]
        if component in query_duplicates:
            errors.append(
                _issue(
                    "query_reference_duplicate_leakage",
                    f"Reference {uid} shares duplicate component {component!r} "
                    f"with query {query_duplicates[component]}",
                    record_uid=uid,
                )
            )
        raw_hash = lineage["raw_file_sha256"]
        if raw_hash is not None and raw_hash in query_raw_hashes:
            errors.append(
                _issue(
                    "query_reference_raw_file_leakage",
                    f"Reference {uid} shares raw-file hash with query "
                    f"{query_raw_hashes[raw_hash]}",
                    record_uid=uid,
                )
            )


def _check_rights(
    records: dict[str, dict[str, Any]],
    rows: list[dict[str, Any]],
    errors: list[dict[str, Any]],
) -> None:
    """Require per-record rights evidence and a consistent redistribution verdict."""
    seen: set[str] = set()
    for row in rows:
        uid = row.get("record_uid")
        if not isinstance(uid, str) or uid not in records:
            errors.append(
                _issue(
                    "unresolved_license_record",
                    f"License row references unknown record {uid!r}",
                )
            )
            continue
        if uid in seen:
            errors.append(
                _issue(
                    "duplicate_license_row",
                    f"Multiple license rows for record {uid}",
                    record_uid=uid,
                )
            )
            continue
        seen.add(uid)
        rights = records[uid]["rights"]
        for field in ("license_id", "attribution", "evidence_urls", "redistribute"):
            if row.get(field) != rights.get(field):
                errors.append(
                    _issue(
                        "rights_record_mismatch",
                        f"License row for {uid} disagrees with record field {field}",
                        record_uid=uid,
                    )
                )
        if row.get("access") not in {"available", "restricted", "unresolved"}:
            errors.append(
                _issue(
                    "missing_rights_state",
                    f"License row for {uid} lacks valid access state",
                    record_uid=uid,
                )
            )
        if not isinstance(row.get("authors"), list) or not all(
            isinstance(author, str) and author for author in row["authors"]
        ):
            errors.append(
                _issue(
                    "missing_authors",
                    f"License row for {uid} lacks authors list",
                    record_uid=uid,
                )
            )
        if (
            not isinstance(row.get("attribution"), str)
            or not row["attribution"].strip()
        ):
            errors.append(
                _issue(
                    "missing_attribution",
                    f"License row for {uid} lacks attribution",
                    record_uid=uid,
                )
            )
        redistribute = row.get("redistribute")
        if redistribute != "allowed":
            errors.append(
                _issue(
                    "unresolved_or_restricted_rights",
                    f"Record {uid} has redistribution verdict {redistribute!r}",
                    record_uid=uid,
                )
            )
        elif (
            not isinstance(row.get("license_id"), str)
            or not row["license_id"].strip()
            or not isinstance(row.get("license_text_locator"), str)
            or not row["license_text_locator"].strip()
            or not isinstance(row.get("evidence_urls"), list)
            or not row["evidence_urls"]
            or row.get("access") != "available"
        ):
            errors.append(
                _issue(
                    "incomplete_rights_evidence",
                    f"Redistributable record {uid} lacks license/evidence/access",
                    record_uid=uid,
                )
            )
    for uid in sorted(set(records) - seen):
        errors.append(
            _issue(
                "missing_rights_record",
                f"Record {uid} has no licenses.jsonl row",
                record_uid=uid,
            )
        )


def _check_primary_measurements(
    records: dict[str, dict[str, Any]],
    errors: list[dict[str, Any]],
) -> None:
    """Verify the frozen MVB-1 physical/measurement eligibility domain."""
    for uid, record in records.items():
        selection = record["selection"]
        if selection["disposition"] not in {"eligible", "challenge"} or not any(
            role in selection["roles"] for role in ("query", "reference")
        ):
            continue
        measurement = record["measurement"]
        precursor = measurement["precursor_mz"]
        problems: list[str] = []
        if measurement["spectrum_kind"] != "experimental_ms2":
            problems.append("not_experimental_ms2")
        if measurement["ms_level"] != 2:
            problems.append("ms_level_not_2")
        if (
            not isinstance(precursor, (int, float))
            or isinstance(precursor, bool)
            or not np.isfinite(precursor)
            or precursor <= 0
        ):
            problems.append("invalid_precursor_mz")
        if measurement["spectrum_representation"] != "centroid":
            problems.append("not_centroid")
        if measurement["ionization_method"] != "ESI":
            problems.append("not_ESI")
        if measurement["polarity"] != "positive":
            problems.append("not_positive")
        if measurement["adduct"] != "[M+H]+":
            problems.append("not_protonated_adduct")
        if measurement["charge"] != 1:
            problems.append("not_singly_charged")
        if not measurement["instrument_model"]:
            problems.append("missing_instrument_model")
        if not measurement["analyzer"]:
            problems.append("missing_analyzer")
        if measurement["collision_energy_unit"] == "unknown":
            problems.append("unknown_collision_energy_unit")
        if (
            measurement["collision_energy_value"] is None
            and not measurement["collision_energy_original"]
        ):
            problems.append("missing_collision_energy")
        if problems:
            errors.append(
                _issue(
                    "ineligible_primary_measurement",
                    f"Primary record {uid} fails MVB-1 measurement domain: "
                    + ", ".join(problems),
                    record_uid=uid,
                )
            )


def _check_truth_labels(
    records: dict[str, dict[str, Any]],
    membership: dict[str, set[str]],
    variants: set[str],
    rows: list[dict[str, Any]],
    errors: list[dict[str, Any]],
) -> int:
    """Verify truth-present independent references and truth-absent removals."""
    selected_queries = {
        uid
        for uid, record in records.items()
        if record["selection"]["disposition"] in {"eligible", "challenge"}
        and "query" in record["selection"]["roles"]
    }
    seen: set[str] = set()
    for row in rows:
        uid = row.get("query_uid")
        if not isinstance(uid, str) or uid not in selected_queries:
            errors.append(
                _issue(
                    "unresolved_label_query",
                    f"Private label references unknown/non-query record {uid!r}",
                )
            )
            continue
        if uid in seen:
            errors.append(
                _issue(
                    "duplicate_label_row",
                    f"Multiple private labels for query {uid}",
                    record_uid=uid,
                )
            )
            continue
        seen.add(uid)
        query = records[uid]
        identity = query["chemical_identity"]
        if row.get("full_inchikey") != identity["standardized_inchikey"] or not (
            isinstance(row.get("full_inchikey"), str)
            and FULL_INCHIKEY.fullmatch(row["full_inchikey"])
        ):
            errors.append(
                _issue(
                    "label_identity_mismatch",
                    f"Private label full key disagrees with query {uid}",
                    record_uid=uid,
                )
            )
        if (
            row.get("connectivity_key") != identity["connectivity_key"]
            or not isinstance(row.get("connectivity_key"), str)
            or CONNECTIVITY_KEY.fullmatch(row["connectivity_key"]) is None
        ):
            errors.append(
                _issue(
                    "label_connectivity_mismatch",
                    f"Private label connectivity disagrees with query {uid}",
                    record_uid=uid,
                )
            )
        adjudication = row.get("adjudication")
        if not isinstance(adjudication, dict):
            errors.append(
                _issue(
                    "missing_label_adjudication",
                    f"Private label for {uid} needs adjudication state",
                    record_uid=uid,
                )
            )
        else:
            status = adjudication.get("status")
            adjudicator = adjudication.get("adjudicator")
            evidence = adjudication.get("evidence")
            if status != "adjudicated":
                errors.append(
                    _issue(
                        "unresolved_label_adjudication",
                        f"Private label for {uid} is not adjudicated",
                        record_uid=uid,
                    )
                )
            elif (
                not isinstance(adjudicator, str)
                or not adjudicator.strip()
                or not isinstance(evidence, list)
                or not any(isinstance(item, str) and item.strip() for item in evidence)
            ):
                errors.append(
                    _issue(
                        "unsupported_label_adjudication",
                        f"Label for {uid} lacks explicit adjudicator/evidence",
                        record_uid=uid,
                    )
                )
        presence = row.get("truth_present_by_library")
        if not isinstance(presence, dict) or not presence:
            errors.append(
                _issue(
                    "missing_truth_presence_map",
                    f"Private label for {uid} lacks truth_present_by_library",
                    record_uid=uid,
                )
            )
            continue
        if set(presence) != variants:
            errors.append(
                _issue(
                    "truth_presence_variant_mismatch",
                    f"Private label for {uid} does not cover exactly the library variants",
                    record_uid=uid,
                )
            )
        if any(not isinstance(value, bool) for value in presence.values()):
            errors.append(
                _issue(
                    "invalid_truth_presence_value",
                    f"Private label for {uid} has a non-boolean truth presence",
                    record_uid=uid,
                )
            )
            continue
        reference_uids = row.get("independent_reference_record_uids")
        if (
            not isinstance(reference_uids, list)
            or not all(isinstance(item, str) for item in reference_uids)
            or len(set(reference_uids)) != len(reference_uids)
        ):
            errors.append(
                _issue(
                    "invalid_independent_references",
                    f"Private label for {uid} needs unique independent_reference_record_uids",
                    record_uid=uid,
                )
            )
            reference_uids = []
        query_lineage = query["lineage"]
        qualified_references: list[str] = []
        for reference_uid in reference_uids:
            reference = records.get(reference_uid)
            if reference is None:
                errors.append(
                    _issue(
                        "unresolved_label_reference",
                        f"Private label for {uid} references unknown record {reference_uid!r}",
                        record_uid=uid,
                    )
                )
                continue
            ref_identity = reference["chemical_identity"]
            ref_lineage = reference["lineage"]
            if (
                reference["selection"]["disposition"] != "eligible"
                or "reference" not in reference["selection"]["roles"]
                or ref_identity["standardized_inchikey"]
                != identity["standardized_inchikey"]
            ):
                errors.append(
                    _issue(
                        "label_reference_not_matching_truth",
                        f"Independent reference {reference_uid} does not match truth {uid}",
                        record_uid=uid,
                    )
                )
                continue
            same_acquisition = (
                query_lineage["acquisition_group_id"] is not None
                and query_lineage["acquisition_group_id"]
                == ref_lineage["acquisition_group_id"]
            )
            same_component = (
                query_lineage["duplicate_component_id"]
                == ref_lineage["duplicate_component_id"]
            )
            same_raw = (
                query_lineage["raw_file_sha256"] is not None
                and query_lineage["raw_file_sha256"] == ref_lineage["raw_file_sha256"]
            )
            if (
                same_acquisition
                or same_component
                or same_raw
                or ref_lineage["independence"] != "verified"
                or not ref_lineage["independence_evidence"]
            ):
                errors.append(
                    _issue(
                        "non_independent_truth_reference",
                        f"Reference {reference_uid} is not independent of query {uid}",
                        record_uid=uid,
                    )
                )
                continue
            qualified_references.append(reference_uid)
        for variant, present in sorted(presence.items()):
            included_references = {
                candidate_uid: records[candidate_uid]
                for candidate_uid in records
                if "reference" in records[candidate_uid]["selection"]["roles"]
                and records[candidate_uid]["selection"]["disposition"] == "eligible"
                and variant in membership.get(candidate_uid, set())
            }
            if present:
                candidate_independent = [
                    reference_uid
                    for reference_uid in qualified_references
                    if variant in membership.get(reference_uid, set())
                ]
                full_key_references = [
                    candidate_uid
                    for candidate_uid, candidate in included_references.items()
                    if candidate["chemical_identity"]["standardized_inchikey"]
                    == identity["standardized_inchikey"]
                ]
                if not full_key_references:
                    errors.append(
                        _issue(
                            "truth_present_missing_reference",
                            f"Query {uid} is labeled truth-present in {variant} "
                            "but no matching reference is included",
                            record_uid=uid,
                        )
                    )
                elif not candidate_independent:
                    errors.append(
                        _issue(
                            "truth_present_missing_independent_reference",
                            f"Query {uid} is labeled truth-present in {variant} "
                            "but has no verified independent reference",
                            record_uid=uid,
                        )
                    )
            else:
                removed_key = identity["connectivity_key"]
                leaked = sorted(
                    candidate_uid
                    for candidate_uid, candidate in included_references.items()
                    if candidate["chemical_identity"]["connectivity_key"] == removed_key
                )
                if leaked:
                    errors.append(
                        _issue(
                            "truth_absent_connectivity_leakage",
                            f"Query {uid} is labeled truth-absent in {variant}, "
                            f"but connectivity-equivalent references remain: {leaked}",
                            record_uid=uid,
                        )
                    )
    for uid in sorted(selected_queries - seen):
        errors.append(
            _issue(
                "missing_label_row",
                f"Selected query {uid} has no labels.private.jsonl row",
                record_uid=uid,
            )
        )
    return len(selected_queries)


def _scalar_value(value: Any) -> Any:
    """Unwrap matchms list-valued metadata or return None for ambiguity."""
    if isinstance(value, list):
        return value[0] if len(value) == 1 else None
    return value


def _parse_int(value: Any) -> int | None:
    """Convert scalar/list/charge-string metadata values to an integer."""
    scalar = _scalar_value(value)
    if scalar is None or isinstance(scalar, bool):
        return None
    if isinstance(scalar, (int, float)):
        return int(scalar)
    text = str(scalar).strip()
    sign = 1
    if text.endswith("+"):
        text = text[:-1]
    elif text.endswith("-"):
        text = text[:-1]
        sign = -1
    elif text.startswith("+"):
        text = text[1:]
    elif text.startswith("-"):
        text = text[1:]
        sign = -1
    try:
        return int(float(text)) * sign
    except (TypeError, ValueError):
        return None


def _parse_float(value: Any) -> float | None:
    """Convert scalar/list metadata numeric values to a finite float."""
    scalar = _scalar_value(value)
    if scalar is None or isinstance(scalar, bool):
        return None
    try:
        parsed = float(str(scalar))
    except (TypeError, ValueError):
        return None
    return parsed if np.isfinite(parsed) else None


def _check_search_spectrum_metadata(
    spectrum: Any,
    record: dict[str, Any],
    *,
    query: bool,
    errors: list[dict[str, Any]],
) -> None:
    """Bind one parsed search spectrum to its frozen record metadata and peaks."""
    uid = str(record["record_uid"])
    metadata = {str(key).lower(): value for key, value in spectrum.metadata.items()}
    if str(spectrum.get("id") or "") != uid:
        errors.append(
            _issue(
                "search_input_record_id_mismatch",
                f"Search spectrum ID does not match record {uid}",
                record_uid=uid,
            )
        )
    peak_arrays = (spectrum.peaks.mz, spectrum.peaks.intensities)
    if any(np.asarray(array).dtype != np.float64 for array in peak_arrays):
        errors.append(
            _issue(
                "search_input_peak_dtype",
                f"Search spectrum for {uid} does not use float64 peaks",
                record_uid=uid,
            )
        )
    spectral_content = record["spectral_content"]
    if spectral_content["hash_policy_id"] != PEAK_HASH_POLICY_ID:
        errors.append(
            _issue(
                "unsupported_peak_hash_policy",
                f"Record {uid} uses unsupported peak hash policy "
                f"{spectral_content['hash_policy_id']!r}",
                record_uid=uid,
            )
        )
    else:
        computed = canonical_peak_sha256(
            spectrum.peaks.mz,
            spectrum.peaks.intensities,
            PEAK_HASH_POLICY_ID,
        )
        if computed != spectral_content["raw_peak_sha256"]:
            errors.append(
                _issue(
                    "search_input_peak_hash_mismatch",
                    f"Search peaks for {uid} do not match raw_peak_sha256",
                    record_uid=uid,
                )
            )
    if int(len(spectrum.peaks.mz)) != int(spectral_content["peak_count"]):
        errors.append(
            _issue(
                "search_input_peak_count_mismatch",
                f"Search spectrum for {uid} peak count differs from record",
                record_uid=uid,
            )
        )
    measurement = record["measurement"]
    expected_precursor = measurement["precursor_mz"]
    loaded_precursor = _parse_float(metadata.get("precursor_mz"))
    if (
        expected_precursor is None
        or loaded_precursor is None
        or float(loaded_precursor) != float(expected_precursor)
    ):
        errors.append(
            _issue(
                "search_input_measurement_mismatch",
                f"Search precursor m/z for {uid} differs from record",
                record_uid=uid,
            )
        )
    expected_adduct = measurement["adduct"]
    loaded_adduct = _scalar_value(metadata.get("adduct"))
    if expected_adduct is None:
        if loaded_adduct not in (None, ""):
            errors.append(
                _issue(
                    "search_input_measurement_mismatch",
                    f"Search metadata invents an adduct for {uid}",
                    record_uid=uid,
                )
            )
    elif str(loaded_adduct) != str(expected_adduct):
        errors.append(
            _issue(
                "search_input_measurement_mismatch",
                f"Search adduct for {uid} differs from record",
                record_uid=uid,
            )
        )
    expected_charge = measurement["charge"]
    loaded_charge = _parse_int(metadata.get("charge"))
    if expected_charge is None:
        if loaded_charge is not None:
            errors.append(
                _issue(
                    "search_input_measurement_mismatch",
                    f"Search metadata invents a charge for {uid}",
                    record_uid=uid,
                )
            )
    elif loaded_charge != expected_charge:
        errors.append(
            _issue(
                "search_input_measurement_mismatch",
                f"Search charge for {uid} differs from record",
                record_uid=uid,
            )
        )
    expected_polarity = measurement["polarity"]
    loaded_polarity = _scalar_value(metadata.get("ionmode"))
    if expected_polarity == "unknown":
        if str(loaded_polarity or "").lower() not in ("", "unknown"):
            errors.append(
                _issue(
                    "search_input_measurement_mismatch",
                    f"Search metadata invents polarity for {uid}",
                    record_uid=uid,
                )
            )
    elif str(loaded_polarity or "").lower() != expected_polarity:
        errors.append(
            _issue(
                "search_input_measurement_mismatch",
                f"Search polarity for {uid} differs from record",
                record_uid=uid,
            )
        )
    for record_field, metadata_key in (
        ("instrument_model", "instrument"),
        ("collision_energy_original", "collision_energy"),
    ):
        expected_text = measurement[record_field]
        loaded_text = _scalar_value(metadata.get(metadata_key))
        if expected_text is None:
            if loaded_text not in (None, ""):
                errors.append(
                    _issue(
                        "search_input_measurement_mismatch",
                        f"Search metadata invents {metadata_key} for {uid}",
                        record_uid=uid,
                    )
                )
        elif str(loaded_text) != str(expected_text):
            errors.append(
                _issue(
                    "search_input_measurement_mismatch",
                    f"Search {metadata_key} for {uid} differs from record",
                    record_uid=uid,
                )
            )
    source_accession = record["source"]["accession"]
    loaded_accession = _scalar_value(metadata.get("source_accession"))
    if query:
        if loaded_accession not in (None, ""):
            errors.append(
                _issue(
                    "query_search_answer_leakage",
                    f"Query search spectrum {uid} contains source_accession",
                    record_uid=uid,
                )
            )
        for key in sorted(QUERY_FORBIDDEN_METADATA_KEYS):
            if key in metadata:
                errors.append(
                    _issue(
                        "query_search_answer_leakage",
                        f"Query search spectrum {uid} contains forbidden field {key!r}",
                        record_uid=uid,
                    )
                )
        compound_name = metadata.get("compound_name")
        if compound_name not in (None, uid):
            errors.append(
                _issue(
                    "query_search_answer_leakage",
                    f"Query search spectrum {uid} exposes compound_name",
                    record_uid=uid,
                )
            )
        identity = record["chemical_identity"]
        answer_tokens = {
            str(value)
            for value in (
                source_accession,
                identity["structure_key"],
                identity["original_inchikey"],
                identity["standardized_inchikey"],
                identity["connectivity_key"],
            )
            if value not in (None, "") and str(value) != uid
        }
        for key, value in metadata.items():
            for token in answer_tokens:
                if token in str(value):
                    errors.append(
                        _issue(
                            "query_search_answer_leakage",
                            f"Query search spectrum {uid} field {key!r} contains "
                            "an answer-bearing identity token",
                            record_uid=uid,
                        )
                    )
    else:
        if source_accession is not None and str(loaded_accession) != str(
            source_accession
        ):
            errors.append(
                _issue(
                    "reference_search_provenance_missing",
                    f"Reference search spectrum {uid} does not retain source accession",
                    record_uid=uid,
                )
            )
        standardized = record["chemical_identity"]["standardized_inchikey"]
        loaded_inchikey = _scalar_value(metadata.get("inchikey"))
        if standardized is not None and str(loaded_inchikey) != str(standardized):
            errors.append(
                _issue(
                    "reference_search_provenance_missing",
                    f"Reference search spectrum {uid} does not retain InChIKey",
                    record_uid=uid,
                )
            )


def _load_search_spectra(
    path: Path, label: str, errors: list[dict[str, Any]]
) -> list[Any]:
    """Parse a frozen search input using the production raw loader."""
    from MassFlow import io

    try:
        spectra = list(io.load_spectra(path))
    except Exception as error:  # invalid search inputs are validation failures
        errors.append(
            _issue(
                "search_input_parse_error",
                f"Cannot parse {label} search input {path.name}: {error}",
            )
        )
        return []
    if not spectra:
        errors.append(
            _issue(
                "search_input_empty",
                f"Frozen search input {path.name} contains no spectra",
            )
        )
    return spectra


def _check_search_inputs(
    root: Path,
    by_kind: dict[str, list[dict[str, Any]]],
    records: dict[str, dict[str, Any]],
    membership: dict[str, set[str]],
    variants: set[str],
    errors: list[dict[str, Any]],
) -> dict[str, int]:
    """Verify frozen query/library files, IDs, metadata and variant membership."""
    derivative_assets = by_kind.get("derivative", [])
    paths: dict[str, Path] = {}
    for filename in (
        "queries.mgf",
        *(f"library-{variant}.msp" for variant in sorted(variants)),
    ):
        matches = [
            asset
            for asset in derivative_assets
            if Path(str(asset["local_path"])).name == filename
        ]
        if not matches:
            errors.append(
                _issue(
                    "missing_search_input",
                    f"Frozen manifest needs derivative asset {filename}",
                )
            )
            continue
        if len(matches) != 1:
            errors.append(
                _issue(
                    "ambiguous_search_input",
                    f"Frozen manifest repeats derivative asset {filename}",
                )
            )
        resolved = _resolve_inside(root, str(matches[0]["local_path"]))
        if resolved is None or not resolved.is_file():
            errors.append(
                _issue(
                    "missing_search_input",
                    f"Frozen search input file is missing: {filename}",
                )
            )
            continue
        paths[filename] = resolved
    expected_queries = {
        uid
        for uid, record in records.items()
        if record["selection"]["disposition"] in {"eligible", "challenge"}
        and "query" in record["selection"]["roles"]
    }
    counts: dict[str, int] = {}
    if "queries.mgf" in paths:
        spectra = _load_search_spectra(paths["queries.mgf"], "query", errors)
        seen: set[str] = set()
        for spectrum in spectra:
            identifier = str(spectrum.get("id") or "")
            if identifier in seen:
                errors.append(
                    _issue(
                        "duplicate_search_input_id",
                        f"Query search input repeats id {identifier!r}",
                    )
                )
                continue
            seen.add(identifier)
            record = records.get(identifier)
            if record is None or identifier not in expected_queries:
                errors.append(
                    _issue(
                        "unexpected_query_search_record",
                        f"Query search input contains unexpected id {identifier!r}",
                    )
                )
                continue
            _check_search_spectrum_metadata(spectrum, record, query=True, errors=errors)
        for missing in sorted(expected_queries - seen):
            errors.append(
                _issue(
                    "missing_query_search_record",
                    f"Query search input omits eligible query {missing}",
                    record_uid=missing,
                )
            )
        counts["queries"] = len(spectra)
    for variant in sorted(variants):
        filename = f"library-{variant}.msp"
        if filename not in paths:
            continue
        expected_references = {
            uid
            for uid, record in records.items()
            if record["selection"]["disposition"] == "eligible"
            and "reference" in record["selection"]["roles"]
            and variant in membership.get(uid, set())
        }
        spectra = _load_search_spectra(paths[filename], f"library {variant}", errors)
        seen = set()
        for spectrum in spectra:
            identifier = str(spectrum.get("id") or "")
            if identifier in seen:
                errors.append(
                    _issue(
                        "duplicate_search_input_id",
                        f"Library {variant} search input repeats id {identifier!r}",
                    )
                )
                continue
            seen.add(identifier)
            record = records.get(identifier)
            if record is None or identifier not in expected_references:
                errors.append(
                    _issue(
                        "unexpected_library_search_record",
                        f"Library {variant} contains unexpected record id {identifier!r}",
                    )
                )
                continue
            _check_search_spectrum_metadata(
                spectrum, record, query=False, errors=errors
            )
        for missing in sorted(expected_references - seen):
            errors.append(
                _issue(
                    "missing_library_search_record",
                    f"Library {variant} omits frozen reference {missing}",
                    record_uid=missing,
                )
            )
        counts[f"library_{variant}"] = len(spectra)
    return counts


def validate_dataset(
    dataset_directory: Path,
    *,
    expected_manifest_sha256: str | None = None,
    require_search_inputs: bool = True,
) -> dict[str, Any]:
    """Validate a frozen dataset directory against schema and semantic contracts.

    Parameters
    ----------
    dataset_directory : Path
        Directory containing ``manifest.json``, the record ledger and mandatory
        sidecar ledgers.
    expected_manifest_sha256 : str or None
        Optional independently recorded canonical manifest digest.
    require_search_inputs : bool, default True
        Also parse and bind the frozen query/library search files to the ledger.

    Returns
    -------
    dict
        Machine-readable report with ``valid``, ``errors`` and reconciled counts.
        Invalid datasets are reported, not partially accepted.

    Examples
    --------
    >>> # report = validate_dataset(Path("frozen-mvb1"))
    >>> # assert report["valid"] and not report["errors"]
    """
    root = dataset_directory.resolve()
    errors: list[dict[str, Any]] = []
    manifest_path = root / "manifest.json"
    manifest = _load_json(manifest_path, errors, "invalid_manifest_json")
    if not isinstance(manifest, dict):
        return {
            "valid": False,
            "errors": errors,
            "dataset_id": None,
            "status": None,
            "manifest_sha256": None,
            "counts": {},
        }
    manifest_schema = _load_json(
        SCHEMA_DIRECTORY / "manifest.schema.json",
        errors,
        "missing_manifest_schema",
    )
    record_schema = _load_json(
        SCHEMA_DIRECTORY / "record.schema.json",
        errors,
        "missing_record_schema",
    )
    schema_valid = True
    if isinstance(manifest_schema, dict):
        if not _matches_schema(manifest, manifest_schema):
            errors.append(
                _issue(
                    "manifest_schema_invalid",
                    "manifest.json does not satisfy the recorded JSON schema",
                )
            )
            schema_valid = False
    if manifest.get("status") != "frozen":
        errors.append(
            _issue(
                "manifest_not_frozen",
                "Only a complete frozen manifest can be validated for execution; "
                "draft promotion is refused until every semantic check passes",
            )
        )
    manifest_digest: str | None = None
    try:
        manifest_digest = dataset.manifest_digest(manifest)
    except (TypeError, ValueError) as error:
        errors.append(_issue("manifest_digest_invalid", str(error)))
    if expected_manifest_sha256 is not None and manifest_digest is not None:
        if manifest_digest != expected_manifest_sha256:
            errors.append(
                _issue(
                    "manifest_sha256_mismatch",
                    "Frozen manifest digest differs from the independent pin",
                )
            )
    if not schema_valid or not isinstance(manifest.get("assets"), list):
        return {
            "valid": False,
            "errors": errors,
            "dataset_id": manifest.get("dataset_id"),
            "status": manifest.get("status"),
            "manifest_sha256": manifest_digest,
            "counts": {},
        }
    assets_by_id, by_kind = _assets_by_id(manifest["assets"], root, errors)
    if not by_kind.get("source"):
        errors.append(
            _issue("missing_source_asset", "Frozen dataset needs a source asset")
        )
    ledger = manifest.get("record_ledger")
    records: dict[str, dict[str, Any]] = {}
    if not isinstance(ledger, dict):
        errors.append(
            _issue("missing_record_ledger", "Frozen manifest lacks record_ledger")
        )
    else:
        ledger_path = _resolve_inside(root, str(ledger.get("path", "")))
        if ledger_path is None or not ledger_path.is_file():
            errors.append(
                _issue(
                    "missing_record_ledger_file",
                    f"Record ledger file is missing: {ledger.get('path')!r}",
                )
            )
        else:
            if _sha256_file(ledger_path) != ledger.get("sha256"):
                errors.append(
                    _issue(
                        "record_ledger_sha256_mismatch",
                        "Record ledger bytes do not match manifest sha256",
                    )
                )
            record_rows = _load_jsonl(ledger_path, errors, "invalid_record_jsonl")
            if len(record_rows) != ledger.get("record_count"):
                errors.append(
                    _issue(
                        "record_count_mismatch",
                        f"Record ledger has {len(record_rows)} rows, manifest "
                        f"declares {ledger.get('record_count')}",
                    )
                )
            for index, row in enumerate(record_rows):
                if isinstance(record_schema, dict) and not _matches_schema(
                    row, record_schema
                ):
                    errors.append(
                        _issue(
                            "record_schema_invalid",
                            f"records.jsonl row {index} does not satisfy the "
                            "recorded JSON schema",
                        )
                    )
                    continue
                uid = row.get("record_uid")
                if not isinstance(uid, str) or not uid:
                    continue
                if uid in records:
                    errors.append(
                        _issue(
                            "duplicate_record_uid",
                            f"Duplicate record_uid {uid!r}",
                            record_uid=uid,
                        )
                    )
                else:
                    records[uid] = row
    sidecar_paths: dict[str, Path | None] = {}
    for kind, filename in REQUIRED_SIDECAR_KINDS.items():
        sidecar_paths[kind] = _required_asset_path(
            root, by_kind, kind, filename, errors
        )
    sidecar_rows: dict[str, list[dict[str, Any]]] = {}
    for kind, path in sidecar_paths.items():
        sidecar_rows[kind] = (
            _load_jsonl(path, errors, f"invalid_{kind}_jsonl")
            if path is not None
            else []
        )
    search_counts: dict[str, int] = {}
    if records:
        _check_record_references(records, assets_by_id, errors)
        _check_primary_measurements(records, errors)
        _check_structures_and_adjudication(records, sidecar_rows["structures"], errors)
        _check_acquisitions(records, sidecar_rows["acquisitions"], errors)
        _check_duplicates(records, sidecar_rows["duplicates"], errors)
        membership, variants, eligible_query_count = _check_selection(
            records, sidecar_rows["selection"], errors
        )
        _check_leakage(records, membership, errors)
        _check_rights(records, sidecar_rows["licenses"], errors)
        label_count = _check_truth_labels(
            records, membership, variants, sidecar_rows["labels"], errors
        )
        if label_count != eligible_query_count:
            errors.append(
                _issue(
                    "label_population_mismatch",
                    f"Private labels cover {label_count} queries, selection has "
                    f"{eligible_query_count}",
                )
            )
        if require_search_inputs:
            search_counts = _check_search_inputs(
                root,
                by_kind,
                records,
                membership,
                variants,
                errors,
            )
    counts = {
        "records": len(records),
        "eligible": sum(
            1
            for record in records.values()
            if record.get("selection", {}).get("disposition") == "eligible"
        ),
        "excluded": sum(
            1
            for record in records.values()
            if record.get("selection", {}).get("disposition") == "excluded"
        ),
        "challenge": sum(
            1
            for record in records.values()
            if record.get("selection", {}).get("disposition") == "challenge"
        ),
        "queries": sum(
            1
            for record in records.values()
            if record.get("selection", {}).get("disposition")
            in {"eligible", "challenge"}
            and "query" in record.get("selection", {}).get("roles", [])
        ),
        "reference_records": sum(
            1
            for record in records.values()
            if record.get("selection", {}).get("disposition") == "eligible"
            and "reference" in record.get("selection", {}).get("roles", [])
        ),
        "labels": len(sidecar_rows["labels"]),
        **{f"search_{key}": value for key, value in search_counts.items()},
    }
    return {
        "valid": not errors,
        "dataset_id": manifest.get("dataset_id"),
        "status": manifest.get("status"),
        "manifest_sha256": manifest_digest,
        "counts": counts,
        "errors": errors,
    }


def require_valid_dataset(
    dataset_directory: Path,
    *,
    expected_manifest_sha256: str | None = None,
    require_search_inputs: bool = True,
) -> dict[str, Any]:
    """Validate a frozen dataset and raise :class:`DatasetValidationError` if invalid."""
    report = validate_dataset(
        dataset_directory,
        expected_manifest_sha256=expected_manifest_sha256,
        require_search_inputs=require_search_inputs,
    )
    if not report["valid"]:
        raise DatasetValidationError(report)
    return report


def load_validated_dataset_bundle(
    dataset_directory: Path,
    *,
    expected_manifest_sha256: str | None = None,
) -> dict[str, Any]:
    """Validate and return the frozen ledger, sidecars and parsed search inputs."""
    report = require_valid_dataset(
        dataset_directory,
        expected_manifest_sha256=expected_manifest_sha256,
        require_search_inputs=True,
    )
    root = dataset_directory.resolve()
    errors: list[dict[str, Any]] = []
    manifest = _strict_json_loads(
        (root / "manifest.json").read_text(encoding="utf-8"),
        source=str(root / "manifest.json"),
    )
    assets_by_id, by_kind = _assets_by_id(manifest["assets"], root, errors)
    ledger_path = _resolve_inside(root, str(manifest["record_ledger"]["path"]))
    if ledger_path is None:
        raise DatasetValidationError(
            {"errors": [_issue("missing_record_ledger_file", "Ledger escape")]}
        )
    records = {
        str(row["record_uid"]): row
        for row in _load_jsonl(ledger_path, errors, "invalid_record_jsonl")
    }
    selection_path = _required_asset_path(
        root, by_kind, "selection", "selection.jsonl", errors
    )
    labels_path = _required_asset_path(
        root, by_kind, "labels", "labels.private.jsonl", errors
    )
    if selection_path is None or labels_path is None:
        raise DatasetValidationError({"errors": errors})
    selection_rows = _load_jsonl(selection_path, errors, "invalid_selection_jsonl")
    membership: dict[str, set[str]] = {}
    variants: set[str] = set()
    for row in selection_rows:
        if row.get("kind") != "record":
            continue
        included = {str(item) for item in row.get("included_in_libraries", [])}
        membership[str(row["record_uid"])] = included
        variants.update(included)
    label_rows = _load_jsonl(labels_path, errors, "invalid_labels_jsonl")
    labels = {str(row["query_uid"]): row for row in label_rows}
    derivative_assets = by_kind.get("derivative", [])

    def _search_path(filename: str) -> Path:
        matches = [
            asset
            for asset in derivative_assets
            if Path(str(asset["local_path"])).name == filename
        ]
        if len(matches) != 1:
            errors.append(
                _issue(
                    "missing_search_input",
                    f"Cannot locate validated frozen input {filename}",
                )
            )
            return root / filename
        resolved = _resolve_inside(root, str(matches[0]["local_path"]))
        if resolved is None:
            errors.append(
                _issue(
                    "missing_search_input",
                    f"Frozen input escapes dataset root: {filename}",
                )
            )
            return root / filename
        return resolved

    query_path = _search_path("queries.mgf")
    query_spectra = _load_search_spectra(query_path, "query", errors)
    libraries: dict[str, list[Any]] = {}
    library_paths: dict[str, Path] = {}
    for variant in sorted(variants):
        path = _search_path(f"library-{variant}.msp")
        library_paths[variant] = path
        libraries[variant] = _load_search_spectra(path, f"library {variant}", errors)
    if errors:
        report["errors"] = errors
        report["valid"] = False
        raise DatasetValidationError(report)
    return {
        "report": report,
        "manifest": manifest,
        "assets_by_id": assets_by_id,
        "records": records,
        "membership": membership,
        "variants": variants,
        "labels": labels,
        "query_path": query_path,
        "library_paths": library_paths,
        "query_spectra": query_spectra,
        "libraries": libraries,
    }


def main() -> None:
    """CLI entry point for offline frozen-dataset validation."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", type=Path, required=True)
    parser.add_argument("--manifest-sha256", required=False)
    args = parser.parse_args()
    report = validate_dataset(
        args.dataset, expected_manifest_sha256=args.manifest_sha256
    )
    print(json.dumps(report, indent=2, sort_keys=True))
    if not report["valid"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
