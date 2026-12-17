"""Prepare a candidate MassBank MVB-1 dataset ledger and adjudication package.

The generated dataset is deliberately a *draft*: automated metadata processing,
repository labels and different declared laboratories are recorded as evidence,
not as independent scientific adjudication. Owner approval is required before a
frozen manifest can be promoted or searched. No scoring is executed here.
"""

from __future__ import annotations

import argparse
import copy
import gzip
import hashlib
import io
import json
import re
import shutil
import subprocess
import tarfile
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, cast

import numpy as np
from matchms import Spectrum

from MassFlow import io as massflow_io
from scripts.validation_benchmark import dataset, dataset_validation

PROTOCOL_RELATIVE_PATH = Path("docs/validation/owner-review-validation-protocol.md")
MASSBANK_RELEASE_URL = "https://github.com/MassBank/MassBank-data/releases/tag/2026.03"
MASSBANK_COMMIT_URL = (
    f"https://github.com/MassBank/MassBank-data/tree/{dataset.SOURCE_COMMIT}"
)
SOURCE_PREFIX = f"MassBank-data-{dataset.SOURCE_COMMIT}"
# The release contains multiple record-level licenses; only eligible CC BY/CC0
# records enter the ledger and the redistribution-allowed filtered source bundle.
FULL_ARCHIVE_REDISTRIBUTION = "restricted"
FILTERED_BUNDLE_REDISTRIBUTION = "allowed"
DEVELOPMENT_GROUPS = 20
TEST_GROUPS = 100
L50_REMOVED_TEST_GROUPS = 50
PENDING_VALIDATION_CODES = {
    "manifest_not_frozen",
    "non_independent_truth_reference",
    "truth_present_missing_independent_reference",
    "unresolved_adjudication",
    "unresolved_duplicate_adjudication",
    "unresolved_label_adjudication",
}


def canonical_json_sha256(value: Any) -> str:
    """Hash canonical JSON for a policy or parameter record."""
    return hashlib.sha256(
        json.dumps(
            value, sort_keys=True, separators=(",", ":"), allow_nan=False
        ).encode("utf-8")
    ).hexdigest()


def file_sha256(path: Path) -> str:
    """Hash exact file bytes."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_collision_energy(text: str) -> tuple[float | None, str, str]:
    """Parse MassBank CE text without inventing units for bare nominal values."""
    original = text.strip()
    if not original:
        return None, "unknown", original
    ev_match = re.search(
        r"(?P<low>\d+(?:\.\d+)?)(?:\s*-\s*(?P<high>\d+(?:\.\d+)?))?\s*eV\b",
        original,
        flags=re.IGNORECASE,
    )
    if ev_match:
        value = float(ev_match.group("low")) if ev_match.group("high") is None else None
        return value, "eV", original
    percent_match = re.search(r"(?P<value>\d+(?:\.\d+)?)\s*%", original)
    if percent_match:
        return float(percent_match.group("value")), "percent", original
    nce_match = re.search(
        r"(?P<value>\d+(?:\.\d+)?)\s*NCE\b", original, flags=re.IGNORECASE
    )
    if nce_match:
        return float(nce_match.group("value")), "NCE", original
    if original.lower() in {"0", "0 eV"}:
        return 0.0, "eV", original
    return None, "unknown", original


def classify_analyzer(instrument: str, instrument_type: str) -> str:
    """Map MassBank instrument fields to a conservative analyzer label."""
    combined = f"{instrument} {instrument_type}".lower()
    if "qtof" in combined or "q-tof" in combined or "q-tof" in combined:
        return "QTOF"
    if "orbitrap" in combined:
        return "Orbitrap"
    if "itft" in combined or "qft" in combined or "ft-ms" in combined:
        return "FT"
    if "tof" in combined:
        return "TOF"
    if "ion trap" in combined or "itms" in combined or "ltq" in combined:
        return "IonTrap"
    return instrument_type.strip() or "unknown"


def parse_retention_time_seconds(text: str) -> float | None:
    """Parse a MassBank RETENTION_TIME value with explicit unit to seconds."""
    match = re.search(
        r"RETENTION_TIME\s+([0-9]+(?:\.[0-9]+)?)\s*(min|s|sec|seconds?)\b",
        text,
        flags=re.IGNORECASE,
    )
    if match is None:
        return None
    value = float(match.group(1))
    unit = match.group(2).lower()
    return value * 60.0 if unit.startswith("min") else value


def classify_inlet(raw_text: str, instrument_type: str) -> str:
    """Infer inlet type only from explicit MassBank tags."""
    text = raw_text.lower()
    if "flow_injection" in text or "flow injection" in text or "fia" in text:
        return "FIA"
    if "direct_infusion" in text or "direct infusion" in text:
        return "direct_infusion"
    if instrument_type.upper().startswith("GC") or "gc-" in text:
        return "GC"
    if (
        "ac$chromatography: column_name" in text
        or "ac$chromatography: flow_gradient" in text
        or "ac$chromatography: flow_rate" in text
        or "lc-" in instrument_type.lower()
    ):
        return "LC"
    return "unknown"


def _split_authors(authors: str) -> list[str]:
    """Preserve contributor names from the MassBank AUTHORS field."""
    parts = [part.strip() for part in authors.split(",") if part.strip()]
    return parts or ["Unknown contributor"]


def _archive_exclusion_reasons(record: dataset.Record, raw_text: str) -> list[str]:
    """Apply the protocol's strict metadata eligibility before selection."""
    reasons = list(dataset._eligibility(record))
    if parse_collision_energy(record.metadata["collision_energy"])[1] == "unknown":
        reasons.append("ambiguous_collision_energy_unit")
    if not record.metadata.get("instrument") or not record.metadata.get(
        "instrument_type"
    ):
        reasons.append("missing_instrument_or_analyzer")
    if classify_inlet(raw_text, record.metadata["instrument_type"]) == "unknown":
        reasons.append("unknown_inlet_type")
    if not record.metadata.get("authors"):
        reasons.append("missing_authors")
    return reasons


def _record_uid(record: dataset.Record) -> str:
    """Opaque stable record UID independent of source accession or chemical answer."""
    digest = hashlib.sha256(
        f"{SOURCE_PREFIX}|{record.source_path}|{record.accession}".encode()
    ).hexdigest()
    return f"mvb1_{digest[:20]}"


def _plain_record_row(
    record: dataset.Record,
    *,
    ordinal: int,
    source_asset_id: str,
    duplicate_component_id: str,
) -> dict[str, Any]:
    """Build one contract-schema record row from strict eligible metadata."""
    m = record.metadata
    ce_value, ce_unit, ce_original = parse_collision_energy(m["collision_energy"])
    retention = m.get("_retention_time_seconds")
    raw_hash = dataset_validation.canonical_peak_sha256(
        record.mz,
        record.intensities,
        dataset_validation.PEAK_HASH_POLICY_ID,
    )
    record_url = (
        f"https://raw.githubusercontent.com/MassBank/MassBank-data/"
        f"{dataset.SOURCE_COMMIT}/{record.source_path}"
    )
    license_id = m["license"]
    license_evidence = (
        "https://creativecommons.org/publicdomain/zero/1.0/"
        if license_id == "CC0"
        else "https://creativecommons.org/licenses/by/4.0/"
    )
    return {
        "record_uid": _record_uid(record),
        "source": {
            "namespace": "MassBank-data-2026.03",
            "accession": record.accession or None,
            "asset_id": source_asset_id,
            "parser_ordinal": ordinal,
            "native_scan": None,
            "annotation_revision": dataset.SOURCE_COMMIT,
        },
        "chemical_identity": {
            "structure_key": record.inchikey,
            "original_inchikey": record.inchikey,
            "standardized_inchikey": record.inchikey,
            "connectivity_key": record.connectivity,
            "standardization_policy_id": "identity-full-inchikey-no-normalization-v1",
            "truth_tier": "repository_asserted",
            "truth_evidence": [record_url],
        },
        "measurement": {
            "spectrum_kind": "experimental_ms2",
            "ms_level": 2,
            "precursor_mz": float(record.precursor_mz),
            "adduct": m["adduct"],
            "charge": 1,
            "polarity": "positive",
            "instrument_model": m["instrument"],
            "analyzer": classify_analyzer(m["instrument"], m["instrument_type"]),
            "collision_energy_value": ce_value,
            "collision_energy_unit": ce_unit,
            "collision_energy_original": ce_original,
            "retention_time_seconds": retention,
            "spectrum_representation": "centroid",
            "ionization_method": "ESI",
            "ionization_method_original": m["ionization"],
            "inlet_type": classify_inlet(m.get("_raw_text", ""), m["instrument_type"]),
        },
        "lineage": {
            "acquisition_group_id": (
                f"acq:MassBank-data:{record.accession or _record_uid(record)}"
            ),
            "raw_file_sha256": None,
            "laboratory": m["laboratory"],
            "sample_or_standard_lot_id": None,
            "derivative_parent_uids": [],
            "duplicate_component_id": duplicate_component_id,
            "independence": "unknown",
            "independence_evidence": [
                f"MassBank repository record {record.accession} from declared "
                f"laboratory {m['laboratory']}; raw-file/scan link unavailable; "
                "cross-laboratory pairing requires owner adjudication"
            ],
        },
        "rights": {
            "license_id": license_id,
            "attribution": f"{m['authors']}; {m['copyright']}",
            "evidence_urls": [record_url, license_evidence],
            "redistribute": "allowed",
        },
        "spectral_content": {
            "raw_peak_sha256": raw_hash,
            "normalized_peak_sha256": None,
            "peak_count": int(len(record.mz)),
            "hash_policy_id": dataset_validation.PEAK_HASH_POLICY_ID,
        },
        "selection": {
            "disposition": "eligible",
            "reasons": [],
            "split": "reference_only",
            "roles": ["reference"],
        },
    }


def _write_jsonl(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for row in rows:
            handle.write(json.dumps(row, sort_keys=True, allow_nan=False) + "\n")


def _write_json(path: Path, value: Any) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def _traceable_pair(
    records_for_key: list[dataset.Record],
) -> tuple[dataset.Record, dataset.Record] | None:
    """Choose the best independent query/reference pair by frozen priorities."""
    candidates: list[tuple[int, str, str, dataset.Record, dataset.Record]] = []
    for query in records_for_key:
        q_analyzer = classify_analyzer(
            query.metadata["instrument"], query.metadata["instrument_type"]
        )
        for reference in records_for_key:
            if query.accession == reference.accession:
                continue
            if query.metadata["laboratory"] == reference.metadata["laboratory"]:
                continue
            r_analyzer = classify_analyzer(
                reference.metadata["instrument"],
                reference.metadata["instrument_type"],
            )
            if q_analyzer == "QTOF" and r_analyzer == "Orbitrap":
                priority = 0
            elif q_analyzer == "Orbitrap" and r_analyzer == "QTOF":
                priority = 1
            elif q_analyzer == r_analyzer and q_analyzer not in {"unknown", "FT"}:
                priority = 2
            else:
                priority = 3
            candidates.append(
                (
                    priority,
                    query.accession,
                    reference.accession,
                    query,
                    reference,
                )
            )
    if not candidates:
        return None
    candidates.sort(key=lambda item: (item[0], item[1], item[2]))
    return candidates[0][3], candidates[0][4]


def select_candidate_panel(
    records: list[dataset.Record],
    *,
    development_groups: int = DEVELOPMENT_GROUPS,
    test_groups: int = TEST_GROUPS,
) -> dict[str, Any]:
    """Select development/test structures and pairs by frozen hash order."""
    by_full_key: dict[str, list[dataset.Record]] = defaultdict(list)
    for record in records:
        by_full_key[record.inchikey].append(record)
    qualifying_keys: dict[str, list[dataset.Record]] = {}
    for full_key, key_records in by_full_key.items():
        if _traceable_pair(key_records) is not None:
            qualifying_keys[full_key] = key_records
    by_connectivity: dict[str, list[str]] = defaultdict(list)
    for full_key in qualifying_keys:
        by_connectivity[full_key.split("-")[0]].append(full_key)
    ordered_connectivities = sorted(
        by_connectivity,
        key=lambda conn: hashlib.sha256(
            ("massflow-mvb1-v1|" + conn).encode()
        ).hexdigest(),
    )
    if len(ordered_connectivities) < development_groups + test_groups:
        raise ValueError(
            f"Only {len(ordered_connectivities)} qualifying connectivity groups; "
            f"need {development_groups + test_groups}"
        )
    development = ordered_connectivities[:development_groups]
    test = ordered_connectivities[development_groups : development_groups + test_groups]
    reserve = ordered_connectivities[development_groups + test_groups :]
    selected: list[dict[str, Any]] = []
    for split, groups in (("development", development), ("test", test)):
        for connectivity in groups:
            full_key = min(
                by_connectivity[connectivity],
                key=lambda key: hashlib.sha256(
                    ("massflow-mvb1-truth-v1|" + key).encode()
                ).hexdigest(),
            )
            pair = _traceable_pair(qualifying_keys[full_key])
            if pair is None:  # pragma: no cover - qualifying keys ensured above
                raise ValueError(f"Qualifying pair vanished for {full_key}")
            query, reference = pair
            selected.append(
                {
                    "split": split,
                    "connectivity_key": connectivity,
                    "full_inchikey": full_key,
                    "query": query,
                    "reference": reference,
                    "full_key_order_sha256": hashlib.sha256(
                        ("massflow-mvb1-truth-v1|" + full_key).encode()
                    ).hexdigest(),
                    "connectivity_order_sha256": hashlib.sha256(
                        ("massflow-mvb1-v1|" + connectivity).encode()
                    ).hexdigest(),
                }
            )
    return {
        "qualifying_full_keys": len(qualifying_keys),
        "qualifying_connectivity_groups": len(ordered_connectivities),
        "ordered_connectivities": ordered_connectivities,
        "development_connectivities": development,
        "test_connectivities": test,
        "reserve_connectivities": reserve,
        "selected": selected,
    }


def _write_filtered_source_bundle(
    path: Path, eligible_raw: list[tuple[str, bytes]]
) -> None:
    """Write a deterministic tar.gz of only the rights-cleared eligible raw files."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as raw_handle:
        with gzip.GzipFile(fileobj=raw_handle, mode="wb", mtime=0) as gzip_handle:
            with tarfile.open(fileobj=cast(Any, gzip_handle), mode="w") as archive:
                for relative, content in sorted(eligible_raw):
                    info = tarfile.TarInfo(f"{SOURCE_PREFIX}/{relative}")
                    info.size = len(content)
                    info.mtime = 0
                    info.mode = 0o644
                    info.uid = 0
                    info.gid = 0
                    info.uname = ""
                    info.gname = ""
                    archive.addfile(info, io.BytesIO(content))


def _search_spectrum(
    record: dataset.Record,
    *,
    query: bool,
) -> Spectrum:
    metadata: dict[str, Any] = {
        "id": _record_uid(record),
        "precursor_mz": float(record.precursor_mz),
        "adduct": record.metadata["adduct"],
        "charge": 1,
        "ionmode": "positive",
        "instrument": record.metadata["instrument"],
        "collision_energy": record.metadata["collision_energy"],
    }
    if query:
        metadata["compound_name"] = _record_uid(record)
    else:
        metadata["compound_name"] = record.metadata.get("name") or _record_uid(record)
        metadata["source_accession"] = record.accession
        metadata["inchikey"] = record.inchikey
        for source_key, target_key in (
            ("formula", "formula"),
            ("smiles", "smiles"),
            ("inchi", "inchi"),
        ):
            value = record.metadata.get(source_key)
            if value:
                metadata[target_key] = value
    return Spectrum(
        np.asarray(record.mz, dtype=np.float64).copy(),
        np.asarray(record.intensities, dtype=np.float64).copy(),
        metadata=metadata,
        metadata_harmonization=False,
    )


def _write_search_files(
    output: Path,
    selected: list[dict[str, Any]],
    l0_records: list[dataset.Record],
    l50_records: list[dataset.Record],
) -> None:
    queries = [_search_spectrum(item["query"], query=True) for item in selected]
    massflow_io.save_spectra_to_mgf(queries, output / "queries.mgf")
    massflow_io.save_spectra_to_msp(
        [_search_spectrum(record, query=False) for record in l0_records],
        output / "library-L0.msp",
    )
    massflow_io.save_spectra_to_msp(
        [_search_spectrum(record, query=False) for record in l50_records],
        output / "library-L50.msp",
    )


def _asset_entry(
    root: Path,
    *,
    asset_id: str,
    kind: str,
    filename: str,
    url: str,
    version: str,
    license_evidence_url: str,
    redistribution: str,
) -> dict[str, Any]:
    path = root / filename
    return {
        "asset_id": asset_id,
        "kind": kind,
        "url": url,
        "version": version,
        "sha256": file_sha256(path),
        "bytes": path.stat().st_size,
        "local_path": filename,
        "license_evidence_url": license_evidence_url,
        "redistribution": redistribution,
    }


def _candidate_parameters() -> dict[str, Any]:
    """Proposed frozen MVB-1 parameters; no scoring is run during preparation."""
    return {
        "schema_version": 2,
        "arms": ["L0", "L50"],
        "methods": [
            {
                "name": "cosine",
                "algorithm": "cosine",
                "overrides": {"search_domain": "identity"},
            },
            {
                "name": "modified_cosine",
                "algorithm": "modified_cosine",
                "overrides": {"search_domain": "identity"},
            },
        ],
        "processing": {
            "filter_by_mz": False,
            "filter_min_peaks": True,
            "min_peaks": 3,
            "repair_inchi_inchikey_smiles": False,
        },
        "similarity": {
            "enable_numba_prefilter": False,
            "fdr_threshold": 1.0,
            "min_matched_peaks": 3,
            "min_score": 0.6,
            "ms1_tolerance": 0.02,
            "ms2_tolerance": 0.02,
            "rt_tolerance": None,
        },
    }


def _git_head() -> str:
    """Read current harness commit without changing Git state."""
    return subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()


def prepare_candidate(
    archive_path: Path,
    output_directory: Path,
    *,
    package_directory: Path | None = None,
    harness_commit: str | None = None,
) -> dict[str, Any]:
    """Generate the staged draft dataset and return the candidate report."""
    archive_path = archive_path.resolve()
    output_directory = output_directory.resolve()
    if output_directory.exists():
        raise ValueError(
            f"Refusing to overwrite candidate dataset directory: {output_directory}"
        )
    if file_sha256(archive_path) != dataset.SOURCE_SHA256:
        raise ValueError("Source archive SHA-256 does not match pinned release")
    output_directory.mkdir(parents=True)
    source_directory = output_directory / "source"
    source_directory.mkdir()

    archive_asset_name = f"source/MassBank-data-{dataset.SOURCE_COMMIT}.tar.gz"
    shutil.copyfile(archive_path, output_directory / archive_asset_name)

    exclusions_path = output_directory / "archive-exclusions.jsonl"
    exclusion_counts: Counter[str] = Counter()
    exclusion_labs: Counter[str] = Counter()
    archive_total = 0
    parse_errors = 0
    strict_records: list[dataset.Record] = []
    strict_raw: list[tuple[str, bytes]] = []
    strict_ordinal: dict[str, int] = {}
    archive_labs: Counter[str] = Counter()
    archive_licenses: Counter[str] = Counter()
    archive_bytes = archive_path.read_bytes()
    with tarfile.open(fileobj=io.BytesIO(archive_bytes), mode="r:gz") as archive:
        ordinal = 0
        with exclusions_path.open("w", encoding="utf-8") as exclusion_handle:
            for member in archive:
                if not member.isfile() or not member.name.endswith(".txt"):
                    continue
                archive_total += 1
                relative = member.name.split("/", 1)[1]
                handle = archive.extractfile(member)
                if handle is None:
                    parse_errors += 1
                    exclusion_handle.write(
                        json.dumps(
                            {
                                "ordinal": ordinal,
                                "source_path": relative,
                                "reasons": ["unreadable_archive_member"],
                            },
                            sort_keys=True,
                        )
                        + "\n"
                    )
                    ordinal += 1
                    continue
                content = handle.read()
                raw_text = content.decode("utf8", errors="replace")
                laboratory = relative.split("/")[0]
                try:
                    record = dataset._parse(content, relative)
                    reasons = _archive_exclusion_reasons(record, raw_text)
                except (ValueError, UnicodeError) as error:
                    parse_errors += 1
                    exclusion_counts["parse_error"] += 1
                    exclusion_handle.write(
                        json.dumps(
                            {
                                "ordinal": ordinal,
                                "source_path": relative,
                                "laboratory": laboratory,
                                "reasons": ["parse_error"],
                                "detail": str(error),
                            },
                            sort_keys=True,
                        )
                        + "\n"
                    )
                    ordinal += 1
                    continue
                archive_labs[laboratory] += 1
                archive_licenses[record.metadata["license"]] += 1
                if reasons:
                    exclusion_counts.update(reasons)
                    exclusion_labs[laboratory] += 1
                    exclusion_handle.write(
                        json.dumps(
                            {
                                "ordinal": ordinal,
                                "source_path": relative,
                                "laboratory": laboratory,
                                "accession": record.accession or None,
                                "license": record.metadata["license"],
                                "reasons": reasons,
                            },
                            sort_keys=True,
                            allow_nan=False,
                        )
                        + "\n"
                    )
                else:
                    record.metadata["_raw_text"] = raw_text
                    record.metadata["_retention_time_seconds"] = (
                        parse_retention_time_seconds(raw_text)
                    )
                    strict_records.append(record)
                    strict_raw.append((relative, content))
                    strict_ordinal[_record_uid(record)] = ordinal
                ordinal += 1
    excluded_count = archive_total - parse_errors - len(strict_records)
    if len(strict_records) < DEVELOPMENT_GROUPS + TEST_GROUPS:
        raise ValueError("Too few strict eligible records for requested panel")

    selection = select_candidate_panel(strict_records)
    selected = selection["selected"]
    selected_query_uids = {_record_uid(item["query"]) for item in selected}

    # Determine proposed L0 membership before the leakage audit: all strict
    # eligible non-query records enter L0, except references later excluded by
    # explicit cross-set duplicate screening.
    query_records = [item["query"] for item in selected]
    candidate_library_records = [
        record
        for record in strict_records
        if _record_uid(record) not in selected_query_uids
    ]
    leakage_audit = dataset.audit_leakage(query_records, candidate_library_records)
    flagged_pairs = [
        *leakage_audit["exact_cross_pairs"],
        *leakage_audit["near_cross_pairs"],
    ]
    flagged_reference_accessions = {
        str(pair["reference_accession"]) for pair in flagged_pairs
    }
    flagged_query_accessions = {str(pair["query_accession"]) for pair in flagged_pairs}

    # Union duplicate components from exact peak hashes and flagged near pairs.
    parent: dict[str, str] = {
        _record_uid(record): _record_uid(record) for record in strict_records
    }

    def find(item: str) -> str:
        while parent[item] != item:
            parent[item] = parent[parent[item]]
            item = parent[item]
        return item

    def union(left: str, right: str) -> None:
        left_root, right_root = sorted((find(left), find(right)))
        if left_root != right_root:
            parent[right_root] = left_root

    records_by_hash: dict[str, list[str]] = defaultdict(list)
    uid_to_record = {_record_uid(record): record for record in strict_records}
    for uid, record in uid_to_record.items():
        peak_hash = dataset_validation.canonical_peak_sha256(
            record.mz,
            record.intensities,
            dataset_validation.PEAK_HASH_POLICY_ID,
        )
        records_by_hash[peak_hash].append(uid)
    for group in records_by_hash.values():
        for uid in group[1:]:
            union(group[0], uid)
    for pair in flagged_pairs:
        query_uid = _record_uid(
            next(
                record
                for record in query_records
                if record.accession == pair["query_accession"]
            )
        )
        reference_uid = _record_uid(
            next(
                record
                for record in candidate_library_records
                if record.accession == pair["reference_accession"]
            )
        )
        union(query_uid, reference_uid)
    component_members: dict[str, list[str]] = defaultdict(list)
    for uid in uid_to_record:
        component_members[find(uid)].append(uid)
    uid_to_component: dict[str, str] = {}
    for root, members in component_members.items():
        component_id = (
            f"dup-{root}" if len(members) == 1 else f"dup-component-{min(members)}"
        )
        for member_uid in members:
            uid_to_component[member_uid] = component_id

    first_half_test_connections = set(
        selection["test_connectivities"][:L50_REMOVED_TEST_GROUPS]
    )
    l0_records = [
        record
        for record in candidate_library_records
        if record.accession not in flagged_reference_accessions
    ]
    l50_records = [
        record
        for record in l0_records
        if record.connectivity not in first_half_test_connections
    ]
    l0_accessions = {record.accession for record in l0_records}
    l50_accessions = {record.accession for record in l50_records}

    record_rows: list[dict[str, Any]] = []
    for record in strict_records:
        uid = _record_uid(record)
        row = _plain_record_row(
            record,
            ordinal=strict_ordinal[uid],
            source_asset_id="source-eligible-bundle",
            duplicate_component_id=uid_to_component[uid],
        )
        if uid in selected_query_uids:
            selection_info = next(
                item for item in selected if _record_uid(item["query"]) == uid
            )
            if record.accession in flagged_query_accessions:
                row["selection"] = {
                    "disposition": "challenge",
                    "reasons": ["potential_spectral_leakage"],
                    "split": selection_info["split"],
                    "roles": ["query"],
                }
            else:
                row["selection"] = {
                    "disposition": "eligible",
                    "reasons": [],
                    "split": selection_info["split"],
                    "roles": ["query"],
                }
        elif record.accession in flagged_reference_accessions:
            row["selection"] = {
                "disposition": "excluded",
                "reasons": ["unresolved_cross_set_duplicate"],
                "split": "excluded",
                "roles": [],
            }
        else:
            row["selection"] = {
                "disposition": "eligible",
                "reasons": [],
                "split": "reference_only",
                "roles": ["reference"],
            }
        record_rows.append(row)

    # Structures, acquisitions, duplicates, licenses and labels are explicit
    # and intentionally unadjudicated in this draft.
    structures_rows = []
    for row in record_rows:
        uid = row["record_uid"]
        structures_rows.append(
            {
                "record_uid": uid,
                **copy.deepcopy(row["chemical_identity"]),
                "adjudication": {
                    "status": "unresolved",
                    "adjudicator": None,
                    "method": "pending-owner-review-v1",
                    "evidence": [
                        row["chemical_identity"]["truth_evidence"][0],
                        "MassBank depositor CONFIDENCE standard compound claim; "
                        "independent authentication not performed",
                    ],
                },
            }
        )
    acquisitions_rows = []
    for row in record_rows:
        uid = row["record_uid"]
        lineage = row["lineage"]
        acquisitions_rows.append(
            {
                "acquisition_group_id": lineage["acquisition_group_id"],
                "record_uids": [uid],
                "raw_file_sha256": None,
                "laboratory": lineage["laboratory"],
                "instrument_model": row["measurement"]["instrument_model"],
                "method": row["measurement"]["analyzer"],
                "independence_evidence": lineage["independence_evidence"],
            }
        )
    duplicates_rows = []
    for component_id, members in sorted(component_members.items()):
        member_uids = sorted(members)
        member_records = [uid_to_record[uid] for uid in member_uids]
        exact = any(
            dataset_validation.canonical_peak_sha256(
                record.mz,
                record.intensities,
                dataset_validation.PEAK_HASH_POLICY_ID,
            )
            == dataset_validation.canonical_peak_sha256(
                member_records[0].mz,
                member_records[0].intensities,
                dataset_validation.PEAK_HASH_POLICY_ID,
            )
            for record in member_records[1:]
        )
        duplicates_rows.append(
            {
                "duplicate_component_id": uid_to_component[member_uids[0]],
                "record_uids": member_uids,
                "rule_id": (
                    "exact-raw-peak-hash-or-near-screening-v1"
                    if len(member_uids) > 1
                    else "singleton-observation-v1"
                ),
                "rule_version": "1.0",
                "evidence": [
                    (
                        "exact raw peak hash match"
                        if exact
                        else "near-rule precursor/cosine screening flag"
                        if len(member_uids) > 1
                        else "no exact/near duplicate link detected"
                    ),
                    f"members={len(member_uids)}",
                ],
                "decision": "retained",
                "adjudication": {
                    "status": "unresolved",
                    "adjudicator": None,
                    "evidence": ["pending owner duplicate adjudication"],
                },
            }
        )
    licenses_rows = []
    for row in record_rows:
        rights = row["rights"]
        uid = row["record_uid"]
        source_url = rights["evidence_urls"][0]
        licenses_rows.append(
            {
                "record_uid": uid,
                "license_id": rights["license_id"],
                "license_text_locator": source_url,
                "authors": _split_authors(uid_to_record[uid].metadata["authors"]),
                "attribution": rights["attribution"],
                "evidence_urls": rights["evidence_urls"],
                "access": "available",
                "redistribute": rights["redistribute"],
            }
        )
    membership: dict[str, list[str]] = {}
    for row in record_rows:
        uid = row["record_uid"]
        if (
            row["selection"]["disposition"] == "eligible"
            and "reference" in row["selection"]["roles"]
        ):
            variants = []
            accession = uid_to_record[uid].accession
            if accession in l0_accessions:
                variants.append("L0")
            if accession in l50_accessions:
                variants.append("L50")
            membership[uid] = variants
        else:
            membership[uid] = []
    inventory_counts = {
        "imported": len(record_rows),
        "eligible": sum(
            row["selection"]["disposition"] == "eligible" for row in record_rows
        ),
        "excluded": sum(
            row["selection"]["disposition"] == "excluded" for row in record_rows
        ),
        "challenge": sum(
            row["selection"]["disposition"] == "challenge" for row in record_rows
        ),
        "queries_selected": len(selected),
    }
    selection_rows: list[dict[str, Any]] = [
        {
            "kind": "inventory",
            "counts": inventory_counts,
            "recorded_at": "2026-12-17T00:00:00Z",
        }
    ]
    for rank, row in enumerate(record_rows):
        uid = row["record_uid"]
        record_selection = row["selection"]
        selection_rows.append(
            {
                "kind": "record",
                "record_uid": uid,
                "selection_rank": rank,
                "split": record_selection["split"],
                "included_in_libraries": membership[uid],
                "exclusion_reason": (
                    record_selection["reasons"][0]
                    if record_selection["reasons"]
                    else None
                ),
                "recorded_at": "2026-12-17T00:00:00Z",
            }
        )
    label_rows = []
    for item in selected:
        query_uid = _record_uid(item["query"])
        reference_uid = _record_uid(item["reference"])
        truth_present_l0 = item["reference"].accession in l0_accessions
        truth_present_l50 = item["reference"].accession in l50_accessions
        label_rows.append(
            {
                "query_uid": query_uid,
                "full_inchikey": item["full_inchikey"],
                "connectivity_key": item["connectivity_key"],
                "truth_present_by_library": {
                    "L0": truth_present_l0,
                    "L50": truth_present_l50,
                },
                "independent_reference_record_uids": [reference_uid],
                "adjudication": {
                    "status": "unresolved",
                    "adjudicator": None,
                    "method": "pending-owner-review-v1",
                    "evidence": [
                        item["query"].metadata["_raw_text"][:0]
                        or "MassBank depositor CONFIDENCE standard compound; "
                        "full-key identity not independently authenticated"
                    ],
                },
            }
        )

    _write_jsonl(output_directory / "records.jsonl", record_rows)
    _write_jsonl(output_directory / "structures.jsonl", structures_rows)
    _write_jsonl(output_directory / "acquisitions.jsonl", acquisitions_rows)
    _write_jsonl(output_directory / "duplicates.jsonl", duplicates_rows)
    _write_jsonl(output_directory / "selection.jsonl", selection_rows)
    _write_jsonl(output_directory / "licenses.jsonl", licenses_rows)
    _write_jsonl(output_directory / "labels.private.jsonl", label_rows)
    _write_filtered_source_bundle(
        output_directory / "source/eligible-records.tar.gz", strict_raw
    )
    _write_search_files(output_directory, selected, l0_records, l50_records)

    parameters = _candidate_parameters()
    parameters_digest = canonical_json_sha256(parameters)
    protocol_path = Path.cwd() / PROTOCOL_RELATIVE_PATH
    protocol_sha = file_sha256(protocol_path) if protocol_path.is_file() else "0" * 64
    identity_policy = {
        "policy_id": "identity-full-inchikey-no-normalization-v1",
        "standardized_inchikey": "MassBank CH$LINK INCHIKEY unchanged",
        "connectivity_key": "first 14 characters of full InChIKey",
        "salt_tautomer_isotope_normalization": "none",
        "truth_tier": "repository_asserted_pending_owner_review",
    }
    split_policy = {
        "policy_id": "mvb1-hash-split-v1",
        "order": "SHA256('massflow-mvb1-v1|'+connectivity)",
        "truth_key_order": "SHA256('massflow-mvb1-truth-v1|'+full_inchikey)",
        "development_groups": DEVELOPMENT_GROUPS,
        "test_groups": TEST_GROUPS,
        "l50_removed_test_groups": L50_REMOVED_TEST_GROUPS,
        "pair_priority": [
            "QTOF query / Orbitrap reference",
            "Orbitrap query / QTOF reference",
            "same analyzer different laboratory",
            "other different-laboratory pairs",
        ],
    }
    assets = [
        _asset_entry(
            output_directory,
            asset_id="source-archive",
            kind="source",
            filename=archive_asset_name,
            url=dataset.SOURCE_URL,
            version=f"MassBank 2026.03 {dataset.SOURCE_COMMIT}",
            license_evidence_url=dataset.SOURCE_URL,
            redistribution=FULL_ARCHIVE_REDISTRIBUTION,
        ),
        _asset_entry(
            output_directory,
            asset_id="source-eligible-bundle",
            kind="source",
            filename="source/eligible-records.tar.gz",
            url=MASSBANK_RELEASE_URL,
            version=f"MassBank 2026.03 {dataset.SOURCE_COMMIT} filtered CC BY/CC0 eligible records",
            license_evidence_url="https://github.com/MassBank/MassBank-web/blob/dev/Documentation/MassBankRecordFormat.md",
            redistribution=FILTERED_BUNDLE_REDISTRIBUTION,
        ),
    ]
    for kind, filename in (
        ("structures", "structures.jsonl"),
        ("acquisitions", "acquisitions.jsonl"),
        ("duplicates", "duplicates.jsonl"),
        ("selection", "selection.jsonl"),
        ("licenses", "licenses.jsonl"),
        ("labels", "labels.private.jsonl"),
    ):
        assets.append(
            _asset_entry(
                output_directory,
                asset_id=f"asset-{kind}",
                kind=kind,
                filename=filename,
                url="https://github.com/janusson/MassFlow",
                version="mvb1-candidate-v1",
                license_evidence_url="https://github.com/janusson/MassFlow/blob/main/LICENSE",
                redistribution="allowed",
            )
        )
    for filename in ("queries.mgf", "library-L0.msp", "library-L50.msp"):
        assets.append(
            _asset_entry(
                output_directory,
                asset_id=f"asset-{Path(filename).stem}",
                kind="derivative",
                filename=filename,
                url="https://github.com/janusson/MassFlow",
                version="mvb1-candidate-v1",
                license_evidence_url="https://github.com/MassBank/MassBank-web/blob/dev/Documentation/MassBankRecordFormat.md",
                redistribution="allowed",
            )
        )
    records_path = output_directory / "records.jsonl"
    manifest = {
        "schema_version": 1,
        "status": "draft",
        "dataset_id": "massbank-ae-mvb1-candidate-v1",
        "protocol_sha256": protocol_sha,
        "identity_policy_sha256": canonical_json_sha256(identity_policy),
        "split_policy_sha256": canonical_json_sha256(split_policy),
        "harness_commit": harness_commit or _git_head(),
        "assets": assets,
        "record_ledger": {
            "path": "records.jsonl",
            "sha256": file_sha256(records_path),
            "record_count": len(record_rows),
        },
        "notes": [
            "DRAFT candidate only: automated metadata processing; not independently adjudicated.",
            "Only repository-asserted MassBank standard-compound labels; no identification or FDR claim.",
            "Full original archive is restricted mixed-license provenance; filtered source bundle contains only eligible CC BY/CC0 raw files.",
            "Search absent/present labels are provisional until owner approval.",
        ],
    }
    _write_json(output_directory / "manifest.json", manifest)
    manifest_digest = dataset.manifest_digest(manifest)

    # Run semantic validation in draft mode: only expected unresolved-owner
    # codes may remain. Any structural/leakage/search-input error is fatal.
    validation_report = dataset_validation.validate_dataset(output_directory)
    unexpected_errors = [
        error
        for error in validation_report["errors"]
        if error["code"] not in PENDING_VALIDATION_CODES
    ]
    if unexpected_errors:
        raise ValueError(
            "Draft candidate has unexpected validation errors: "
            + json.dumps(unexpected_errors[:10], indent=2)
        )

    l50_removed_records = len(l0_records) - len(l50_records)
    analyzer_pairs = Counter(
        (
            classify_analyzer(
                item["query"].metadata["instrument"],
                item["query"].metadata["instrument_type"],
            ),
            classify_analyzer(
                item["reference"].metadata["instrument"],
                item["reference"].metadata["instrument_type"],
            ),
        )
        for item in selected
    )
    strata = Counter(
        (
            item["split"],
            classify_analyzer(
                item["query"].metadata["instrument"],
                item["query"].metadata["instrument_type"],
            ),
            item["query"].metadata["instrument_type"],
            item["query"].metadata["collision_energy"],
        )
        for item in selected
    )
    report: dict[str, Any] = {
        "schema_version": 1,
        "dataset_id": manifest["dataset_id"],
        "status": "draft",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "source": {
            "url": dataset.SOURCE_URL,
            "release_url": MASSBANK_RELEASE_URL,
            "commit": dataset.SOURCE_COMMIT,
            "tag": "2026.03",
            "archive_sha256": dataset.SOURCE_SHA256,
            "archive_bytes": archive_path.stat().st_size,
            "pinned_commit_url": MASSBANK_COMMIT_URL,
            "record_format_license_url": "https://github.com/MassBank/MassBank-web/blob/dev/Documentation/MassBankRecordFormat.md",
            "cc_by_deed": "https://creativecommons.org/licenses/by/4.0/",
            "cc0_deed": "https://creativecommons.org/publicdomain/zero/1.0/",
            "included_record_licenses": sorted(
                {record.metadata["license"] for record in strict_records}
            ),
        },
        "archive_inventory": {
            "text_records": archive_total,
            "parsed_records": archive_total - parse_errors,
            "parse_errors": parse_errors,
            "strict_eligible_records": len(strict_records),
            "strict_excluded_records": excluded_count,
            "reasons_per_record_multilabel_counts": dict(
                sorted(exclusion_counts.items())
            ),
            "excluded_by_laboratory": dict(sorted(exclusion_labs.items())),
            "records_by_laboratory": dict(
                sorted(archive_labs.items(), key=lambda pair: (-pair[1], pair[0]))
            ),
            "licenses_seen": dict(sorted(archive_licenses.items())),
            "exclusions_ledger": {
                "path": str(exclusions_path),
                "sha256": file_sha256(exclusions_path),
                "bytes": exclusions_path.stat().st_size,
            },
        },
        "selection": {
            "qualifying_full_keys": selection["qualifying_full_keys"],
            "qualifying_connectivity_groups": selection[
                "qualifying_connectivity_groups"
            ],
            "development_groups": len(selection["development_connectivities"]),
            "test_groups": len(selection["test_connectivities"]),
            "reserve_groups": len(selection["reserve_connectivities"]),
            "ordered_development_connectivities": selection[
                "development_connectivities"
            ],
            "ordered_test_connectivities": selection["test_connectivities"],
            "reserve_connectivities": selection["reserve_connectivities"],
            "analyzer_pair_counts": {
                f"{query_analyzer} -> {reference_analyzer}": count
                for (query_analyzer, reference_analyzer), count in sorted(
                    analyzer_pairs.items()
                )
            },
            "query_strata": [
                {
                    "split": split,
                    "analyzer": analyzer,
                    "instrument_type": instrument_type,
                    "collision_energy": ce,
                    "count": count,
                }
                for (split, analyzer, instrument_type, ce), count in sorted(
                    strata.items()
                )
            ],
            "selected_pairs": [
                {
                    "split": item["split"],
                    "query_record_uid": _record_uid(item["query"]),
                    "query_accession": item["query"].accession,
                    "query_laboratory": item["query"].metadata["laboratory"],
                    "query_analyzer": classify_analyzer(
                        item["query"].metadata["instrument"],
                        item["query"].metadata["instrument_type"],
                    ),
                    "reference_record_uid": _record_uid(item["reference"]),
                    "reference_accession": item["reference"].accession,
                    "reference_laboratory": item["reference"].metadata["laboratory"],
                    "reference_analyzer": classify_analyzer(
                        item["reference"].metadata["instrument"],
                        item["reference"].metadata["instrument_type"],
                    ),
                    "full_inchikey": item["full_inchikey"],
                    "connectivity_key": item["connectivity_key"],
                    "truth_present_by_library": {
                        "L0": item["reference"].accession in l0_accessions,
                        "L50": item["reference"].accession in l50_accessions,
                    },
                }
                for item in selected
            ],
        },
        "dataset": {
            "record_count": len(record_rows),
            "inventory_counts": inventory_counts,
            "library_L0_records": len(l0_records),
            "library_L50_records": len(l50_records),
            "library_L50_removed_records": l50_removed_records,
            "l50_removed_connectivity_groups": sorted(first_half_test_connections),
            "duplicate_components": len(duplicates_rows),
            "non_singleton_duplicate_components": sum(
                len(row["record_uids"]) > 1 for row in duplicates_rows
            ),
            "flagged_cross_set_pairs": flagged_pairs,
            "flagged_query_accessions": sorted(flagged_query_accessions),
            "removed_flagged_reference_accessions": sorted(
                flagged_reference_accessions
            ),
        },
        "leakage_audit": leakage_audit,
        "validation": {
            "pending_error_codes": dict(
                sorted(
                    Counter(
                        error["code"] for error in validation_report["errors"]
                    ).items()
                )
            ),
            "unexpected_error_count": len(unexpected_errors),
            "frozen": False,
        },
        "digests": {
            "candidate_manifest_sha256": manifest_digest,
            "parameters_sha256": parameters_digest,
            "records_sha256": file_sha256(records_path),
            "queries_mgf_sha256": file_sha256(output_directory / "queries.mgf"),
            "library_l0_msp_sha256": file_sha256(output_directory / "library-L0.msp"),
            "library_l50_msp_sha256": file_sha256(output_directory / "library-L50.msp"),
        },
        "unresolved_owner_decisions": [
            {
                "decision_id": "structure_labels",
                "question": "Accept MassBank repository-asserted standard-compound labels and full InChIKey identity without salt/tautomer/isotope normalization for retrospective L3 retrieval?",
                "recommended": "Accept for repository-asserted L3 retrieval only; do not claim independent authentication or L4 identification.",
                "affected_records": len(record_rows),
            },
            {
                "decision_id": "acquisition_independence",
                "question": "Accept cross-laboratory distinct MassBank repository records as independent acquisitions after duplicate screening, given raw-scan links are unavailable?",
                "recommended": "Accept for this retrospective pilot except records flagged by exact/near-duplicate screening.",
                "affected_records": len(selected),
            },
            {
                "decision_id": "duplicate_adjudication",
                "question": "Approve retained duplicate-component decisions for non-flagged components and the exclusion of flagged cross-set reference records?",
                "recommended": "Approve; retain multiplicity for independent library references and keep flagged queries out of primary denominators.",
                "affected_records": sum(
                    len(row["record_uids"]) > 1 for row in duplicates_rows
                ),
            },
            {
                "decision_id": "sensitivity_cohort",
                "question": "Approve treating flagged queries as a searched sensitivity challenge cohort excluded from primary denominators while retaining their labels and outputs?",
                "recommended": "Approve; report sensitivity outcomes separately and never promote them to primary accuracy.",
                "affected_records": len(flagged_query_accessions),
            },
            {
                "decision_id": "centroiding_and_metadata",
                "question": "Accept deposited MassBank peak lists as centroid spectra and repository metadata (CE, instrument, inlet) for retrospective retrieval, while recording lack of raw centroiding validation?",
                "recommended": "Accept with explicit limitation; no raw centroiding or matrix claim.",
                "affected_records": len(record_rows),
            },
            {
                "decision_id": "rights_redistribution",
                "question": "Confirm included CC BY/CC0 records and preserved attribution are redistributable; keep the mixed-license full archive restricted and publish only the filtered eligible bundle and ledger?",
                "recommended": "Approve; include only the filtered eligible bundle and ledger in any public freeze.",
                "affected_records": len(record_rows),
            },
            {
                "decision_id": "parameters_search_domain",
                "question": "Approve the proposed cosine-modified_cosine identity-domain primary parameters (and retain hybrid/entropy as separate owner-requested exploratory arms)?",
                "recommended": "Approve identity domain for exact-structure retrieval; preserve current production defaults and record parameters digest before scoring.",
                "affected_records": len(selected),
            },
        ],
        "owner_review_estimate": {
            "estimated_minutes": "45-90",
            "rationale": "Review grouped decisions, rights/provenance evidence, strata counts, flagged exceptions; no manual inspection of all unambiguous records required.",
        },
    }
    _write_json(output_directory / "candidate-report.json", report)
    if package_directory is not None:
        package_directory.mkdir(parents=True, exist_ok=True)
        _write_json(package_directory / "candidate-report.json", report)
        _write_json(package_directory / "parameters.json", parameters)
        _write_json(
            package_directory / "candidate-manifest.json",
            {
                "manifest": manifest,
                "manifest_sha256": manifest_digest,
                "parameters_sha256": parameters_digest,
                "staged_dataset": str(output_directory),
                "source_archive_path": str(archive_path),
            },
        )
        decisions_template = {
            "reviewer": None,
            "review_date_utc": None,
            "decisions": [
                {
                    "decision_id": item["decision_id"],
                    "owner_decision": None,
                    "notes": "",
                    "supporting_evidence": [
                        "candidate-report.json",
                        "staged dataset manifest and sidecars",
                    ],
                }
                for item in report["unresolved_owner_decisions"]
            ],
        }
        _write_json(
            package_directory / "adjudication-decisions.template.json",
            decisions_template,
        )
    return report


def _update_manifest_assets(root: Path, manifest: dict[str, Any]) -> None:
    """Recompute declared hashes and byte lengths after adjudication edits."""
    for asset in manifest["assets"]:
        path = root / asset["local_path"]
        asset["sha256"] = file_sha256(path)
        asset["bytes"] = path.stat().st_size
    ledger_path = root / manifest["record_ledger"]["path"]
    manifest["record_ledger"]["sha256"] = file_sha256(ledger_path)
    manifest["record_ledger"]["record_count"] = len(
        [
            line
            for line in ledger_path.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
    )


def finalize_candidate(
    candidate_directory: Path,
    decisions_path: Path,
    frozen_output_directory: Path,
    *,
    expected_candidate_manifest_sha256: str | None = None,
) -> dict[str, Any]:
    """Promote an owner-approved draft candidate to a validated frozen dataset.

    Every grouped decision must be explicitly marked ``"approved"`` with a named
    reviewer and UTC review date. This applies the owner's recorded decisions;
    it does not invent scientific adjudication.
    """
    candidate_directory = candidate_directory.resolve()
    frozen_output_directory = frozen_output_directory.resolve()
    if frozen_output_directory.exists():
        raise ValueError(
            f"Refusing to overwrite frozen dataset directory: {frozen_output_directory}"
        )
    manifest = json.loads(
        (candidate_directory / "manifest.json").read_text(encoding="utf-8")
    )
    candidate_digest = dataset.manifest_digest(manifest)
    if (
        expected_candidate_manifest_sha256 is not None
        and candidate_digest != expected_candidate_manifest_sha256
    ):
        raise ValueError("Candidate manifest digest differs from independent pin")
    if manifest.get("status") != "draft":
        raise ValueError("Only a draft candidate can be finalized")
    candidate_report = json.loads(
        (candidate_directory / "candidate-report.json").read_text(encoding="utf-8")
    )
    decisions = json.loads(decisions_path.read_text(encoding="utf-8"))
    reviewer = decisions.get("reviewer")
    review_date = decisions.get("review_date_utc")
    if not isinstance(reviewer, str) or not reviewer.strip():
        raise ValueError("Owner decisions require a named reviewer")
    if not isinstance(review_date, str) or not review_date.strip():
        raise ValueError("Owner decisions require review_date_utc")
    decision_rows = decisions.get("decisions")
    if not isinstance(decision_rows, list):
        raise ValueError("Owner decisions require a decisions list")
    decision_by_id = {
        str(row.get("decision_id")): row
        for row in decision_rows
        if isinstance(row, dict)
    }
    required_ids = [
        item["decision_id"] for item in candidate_report["unresolved_owner_decisions"]
    ]
    missing_or_unapproved = [
        decision_id
        for decision_id in required_ids
        if decision_by_id.get(decision_id, {}).get("owner_decision") != "approved"
    ]
    if missing_or_unapproved:
        raise ValueError(
            "Every grouped decision must be explicitly owner-approved; "
            f"unapproved: {missing_or_unapproved}"
        )
    shutil.copytree(candidate_directory, frozen_output_directory)

    def approved_evidence(decision_id: str) -> list[str]:
        row = decision_by_id[decision_id]
        note = str(row.get("notes") or "").strip()
        evidence = [f"owner-approved:{decision_id}:{reviewer}:{review_date}"]
        if note:
            evidence.append(f"owner-note:{note}")
        return evidence

    def read_rows(filename: str) -> list[dict[str, Any]]:
        return [
            json.loads(line)
            for line in (frozen_output_directory / filename)
            .read_text(encoding="utf-8")
            .splitlines()
            if line.strip()
        ]

    records = read_rows("records.jsonl")
    structures = read_rows("structures.jsonl")
    acquisitions = read_rows("acquisitions.jsonl")
    duplicates = read_rows("duplicates.jsonl")
    labels = read_rows("labels.private.jsonl")
    records_by_uid = {row["record_uid"]: row for row in records}
    acquisitions_by_group = {row["acquisition_group_id"]: row for row in acquisitions}
    structure_evidence = approved_evidence("structure_labels")
    for row in structures:
        row["adjudication"] = {
            "status": "adjudicated",
            "adjudicator": reviewer,
            "method": "owner-approved-grouped-decisions-v1",
            "evidence": [
                *row["adjudication"].get("evidence", []),
                *structure_evidence,
            ],
        }
    duplicate_evidence = approved_evidence("duplicate_adjudication")
    for row in duplicates:
        row["adjudication"] = {
            "status": "adjudicated",
            "adjudicator": reviewer,
            "evidence": [
                *row["adjudication"].get("evidence", []),
                *duplicate_evidence,
            ],
        }
    label_evidence = approved_evidence("structure_labels")
    independence_evidence = approved_evidence("acquisition_independence")
    for row in labels:
        row["adjudication"] = {
            "status": "adjudicated",
            "adjudicator": reviewer,
            "method": "owner-approved-grouped-decisions-v1",
            "evidence": [
                *row["adjudication"].get("evidence", []),
                *label_evidence,
            ],
        }
        for reference_uid in row["independent_reference_record_uids"]:
            record = records_by_uid.get(reference_uid)
            if record is None:
                raise ValueError(f"Label references missing record {reference_uid}")
            lineage = record["lineage"]
            lineage["independence"] = "verified"
            lineage["independence_evidence"] = [
                *lineage.get("independence_evidence", []),
                *independence_evidence,
            ]
            acquisition = acquisitions_by_group.get(lineage["acquisition_group_id"])
            if acquisition is not None:
                acquisition["independence_evidence"] = [
                    *acquisition.get("independence_evidence", []),
                    *independence_evidence,
                ]
    _write_jsonl(frozen_output_directory / "structures.jsonl", structures)
    _write_jsonl(frozen_output_directory / "acquisitions.jsonl", acquisitions)
    _write_jsonl(frozen_output_directory / "duplicates.jsonl", duplicates)
    _write_jsonl(frozen_output_directory / "labels.private.jsonl", labels)
    _write_jsonl(frozen_output_directory / "records.jsonl", records)
    manifest["status"] = "frozen"
    decisions_digest = canonical_json_sha256(
        {
            "reviewer": reviewer,
            "review_date_utc": review_date,
            "decisions": decision_rows,
        }
    )
    manifest["notes"] = [
        *manifest.get("notes", []),
        "Owner-approved adjudication recorded by "
        f"{reviewer} on {review_date}; decisions_sha256={decisions_digest}",
    ]
    _update_manifest_assets(frozen_output_directory, manifest)
    _write_json(frozen_output_directory / "manifest.json", manifest)
    frozen_digest = dataset.manifest_digest(manifest)
    validation_report = dataset_validation.require_valid_dataset(
        frozen_output_directory,
        expected_manifest_sha256=frozen_digest,
    )
    adjudication_record = {
        "schema_version": 1,
        "reviewer": reviewer,
        "review_date_utc": review_date,
        "decisions": decision_rows,
        "decisions_sha256": decisions_digest,
        "candidate_manifest_sha256": candidate_digest,
        "frozen_manifest_sha256": frozen_digest,
        "parameters_sha256": candidate_report["digests"]["parameters_sha256"],
    }
    _write_json(
        frozen_output_directory / "adjudication-record.json",
        adjudication_record,
    )
    return {
        "frozen_manifest_sha256": frozen_digest,
        "parameters_sha256": candidate_report["digests"]["parameters_sha256"],
        "candidate_manifest_sha256": candidate_digest,
        "validation": validation_report,
        "adjudication_record": adjudication_record,
    }


def main() -> None:
    """CLI entry point for candidate MVB-1 dataset preparation."""
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    generate_parser = subparsers.add_parser("generate")
    generate_parser.add_argument("--archive", type=Path, required=True)
    generate_parser.add_argument("--output", type=Path, required=True)
    generate_parser.add_argument("--package-dir", type=Path)
    generate_parser.add_argument("--harness-commit")
    finalize_parser = subparsers.add_parser("finalize")
    finalize_parser.add_argument("--candidate", type=Path, required=True)
    finalize_parser.add_argument("--decisions", type=Path, required=True)
    finalize_parser.add_argument("--output", type=Path, required=True)
    finalize_parser.add_argument("--candidate-manifest-sha256")
    args = parser.parse_args()
    if args.command == "finalize":
        result = finalize_candidate(
            args.candidate,
            args.decisions,
            args.output,
            expected_candidate_manifest_sha256=args.candidate_manifest_sha256,
        )
        print(
            json.dumps(
                {
                    "frozen_manifest_sha256": result["frozen_manifest_sha256"],
                    "parameters_sha256": result["parameters_sha256"],
                    "valid": result["validation"]["valid"],
                },
                indent=2,
                sort_keys=True,
            )
        )
        return
    report = prepare_candidate(
        args.archive,
        args.output,
        package_directory=args.package_dir,
        harness_commit=args.harness_commit,
    )
    print(json.dumps(report["digests"], indent=2, sort_keys=True))
    print(
        json.dumps(
            {
                "records": report["dataset"]["record_count"],
                "L0": report["dataset"]["library_L0_records"],
                "L50": report["dataset"]["library_L50_records"],
                "pending_validation_codes": report["validation"]["pending_error_codes"],
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
