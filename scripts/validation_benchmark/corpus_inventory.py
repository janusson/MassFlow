#!/usr/bin/env python3
"""Build a non-frozen reference-standard corpus inventory from MassBank records.

This scans *original* MassBank text records (one record per file), reuses the
existing parsing and peak-hash helpers in ``scripts.validation_benchmark.dataset``,
and emits a preliminary record ledger plus duplicate, alias, acquisition and
split-leakage summaries.

What this does **not** do:

* it does not freeze, validate or qualify a corpus;
* it never upgrades a repository assertion to verified standard identity;
* it does not invent missing collision-energy units, adducts, charges, licences
  or acquisition metadata;
* it does not run any retrieval, accuracy or FDR evaluation.

The ledger intentionally extends the v1 record schema in
``docs/validation/program/record.schema.json`` with a small number of additive
fields (see ``docs/validation/corpus-inventory.md``). Every extension is
documented there; the v1 schema is still the base contract.

Examples
--------
Run from the repository root against a local MassBank-data checkout::

    uv run python scripts/validation_benchmark/corpus_inventory.py \
        --massbank-root /path/to/massbank-data \
        --release 2021.12 \
        --release-commit a85e793f7b5ab45583c4d24d8913a44b084db26e \
        --lab Athens_Univ --lab Eawag \
        --out benchmarks/corpus-inventory-2021.12
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
import sys
from typing import Any, Iterable, Iterator

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from scripts.validation_benchmark.dataset import Record, _parse, peak_hash  # noqa: E402

SCHEMA_BASE = "massflow-reference-corpus-record/v1"
SCHEMA_EXTENSION = "massflow-reference-corpus-record/v1.1-proposed"
HASH_POLICY = "exact_mz_float64_basepeak_normalized_round12"
STANDARDIZATION_POLICY = "none-as-deposited-v1"
SPLIT_POLICY_ID = "connectivity-sha256-ordinal-v1"

# The classical engine counts a match only at >= 3 matched peaks by default
# (``SimilarityConfig.min_matched_peaks``). A reference spectrum below that
# threshold cannot support a qualified match, so it is excluded from the
# reference-standard panel and excluded from duplicate claims, where one-peak
# spectra would otherwise collide trivially.
MIN_REFERENCE_PEAKS = 3

# Right-side licence identifiers cleared for the *redistributable* panel by the
# prespecified policy. Everything else stays unresolved/restricted; no licence
# text is interpreted beyond this explicit allow-list.
LICENSE_ALLOWED = {"CC0", "CC BY"}
LICENSE_RESTRICTED = {"CC BY-SA", "CC BY-NC", "CC BY-NC-SA", "CC BY-ND"}

ANALYZER_LABELS = {
    "ITFT": "IT/FT",
    "QFT": "Q-FT",
    "QTOF": "QTOF",
    "TOF": "TOF",
    "IT": "IT",
    "FT": "FT",
    "ORBITRAP": "Orbitrap",
}

_CHARGE_RE = re.compile(r"\](?P<mult>\d*)(?P<sign>[+-])\s*$")
_CE_TAIL = r"\s*(?:\(nominal\))?\s*"
_CE_RE = re.compile(
    rf"^\s*(?:ramp\s*)?(?P<value>\d+(?:\.\d+)?)\s*(?P<unit>eV|NCE|%)?{_CE_TAIL}$",
    re.IGNORECASE,
)
_CE_RANGE_RE = re.compile(
    rf"^\s*(?:ramp\s*)?\d+(?:\.\d+)?\s*-\s*\d+(?:\.\d+)?\s*(?P<unit>eV|NCE|%){_CE_TAIL}$",
    re.IGNORECASE,
)
_RT_RE = re.compile(r"^\s*(?P<value>\d+(?:\.\d+)?)\s*(?P<unit>min|s|sec)\s*$", re.I)


def _field_map(content: bytes) -> dict[str, list[str]]:
    """Return the raw ``KEY: value`` pairs of one MassBank record."""
    fields: dict[str, list[str]] = defaultdict(list)
    for line in content.decode("utf8").splitlines():
        if line.startswith("PK$PEAK:") or line == "//":
            break
        if ": " in line:
            key, value = line.split(": ", 1)
            fields[key].append(value)
    return fields


def _first(fields: dict[str, list[str]], key: str) -> str:
    values = fields.get(key, [])
    return values[0] if values else ""


def _sub(fields: dict[str, list[str]], key: str, name: str) -> str:
    prefix = name + " "
    for value in fields.get(key, []):
        if value.startswith(prefix):
            return value[len(prefix) :]
    return ""


def _charge_from_adduct(adduct: str) -> int | None:
    """Return the signed integer charge declared by an adduct, if unambiguous."""
    match = _CHARGE_RE.search(adduct.strip())
    if match is None:
        return None
    magnitude = int(match.group("mult") or 1)
    return magnitude if match.group("sign") == "+" else -magnitude


def _parse_collision_energy(original: str) -> tuple[float | None, str, list[str]]:
    """Split CE text into numeric value/unit without guessing ranges or units."""
    text = original.strip()
    if not text:
        return None, "unknown", ["missing_collision_energy"]
    range_match = _CE_RANGE_RE.match(text)
    if range_match is not None:
        unit = _normalize_ce_unit(range_match.group("unit"))
        return None, unit, ["collision_energy_range"]
    match = _CE_RE.match(text)
    if match is None:
        return None, "other", ["unparsed_collision_energy"]
    unit = match.group("unit")
    if unit is None:
        # A bare number with no unit (common "15 (nominal)") stays unresolved:
        # it is neither eV nor NCE nor percent, and must not be guessed.
        return None, "unknown", ["collision_energy_unit_missing"]
    return float(match.group("value")), _normalize_ce_unit(unit), []


def _normalize_ce_unit(unit: str) -> str:
    lowered = unit.strip().lower()
    if lowered == "ev":
        return "eV"
    if lowered == "nce":
        return "NCE"
    if lowered == "%":
        return "percent"
    return "other"


def _retention_time_seconds(original: str) -> tuple[float | None, str | None]:
    """Convert a declared RT to seconds, preserving the original text."""
    if not original.strip():
        return None, None
    match = _RT_RE.match(original)
    if match is None:
        return None, original
    value = float(match.group("value"))
    unit = match.group("unit").lower()
    seconds = value * 60.0 if unit == "min" else value
    return seconds, original


def _polarity(ion_mode: str) -> str:
    token = ion_mode.strip().upper()
    if token in {"POSITIVE", "POS", "P", "+"}:
        return "positive"
    if token in {"NEGATIVE", "NEG", "N", "-"}:
        return "negative"
    return "unknown"


def _ionization_method(original: str) -> str:
    token = original.strip().upper()
    for known in ("ESI", "APCI", "APPI", "EI", "MALDI"):
        if token.startswith(known):
            return known
    return "other" if token else "unknown"


def _inlet_type(instrument_type: str) -> str:
    token = instrument_type.upper()
    if "LC" in token:
        return "LC"
    if "FIA" in token:
        return "FIA"
    if "GC" in token:
        return "GC"
    if "DI" in token or "DIRECT" in token:
        return "direct_infusion"
    return "unknown"


def _analyzer(instrument_type: str) -> str:
    """Return the declared analyzer token; never infer one from the precursor."""
    segments = [segment.strip().upper() for segment in instrument_type.split("-")]
    if not segments:
        return "unknown"
    return ANALYZER_LABELS.get(segments[-1], "unknown")


def _ms_level(ms_type: str) -> int | None:
    match = re.fullmatch(r"MS(\d*)", ms_type.strip().upper())
    if match is None:
        return None
    return int(match.group(1) or 1)


def _license_verdict(license_id: str) -> str:
    normalized = " ".join(license_id.split())
    if normalized in LICENSE_ALLOWED:
        return "allowed"
    if normalized in LICENSE_RESTRICTED:
        return "restricted"
    return "unresolved"


def _structure_sources(fields: dict[str, list[str]]) -> list[str]:
    sources: list[str] = []
    if _sub(fields, "CH$LINK", "INCHIKEY"):
        sources.append("inchikey:CH$LINK:INCHIKEY")
    if _first(fields, "CH$SMILES"):
        sources.append("smiles:CH$SMILES")
    if _first(fields, "CH$IUPAC"):
        sources.append("inchi:CH$IUPAC")
    if _first(fields, "CH$FORMULA"):
        sources.append("formula:CH$FORMULA")
    return sources


def _isisedeclared_simulated(fields: dict[str, list[str]], title: str) -> bool:
    """Detect an explicit in-silico/predicted declaration; never infer one."""
    haystack = " ".join(
        [title] + fields.get("COMMENT", []) + fields.get("RECORD_TITLE", [])
    ).lower()
    return any(
        marker in haystack
        for marker in ("in silico", "in-silico", "predicted spectrum", "simulated")
    )


def _connector(record: Record) -> str:
    """Return the first InChIKey block when the key is well formed, else empty."""
    key = record.inchikey.strip()
    return key.split("-")[0] if re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", key) else ""


def _row(
    *,
    record: Record,
    fields: dict[str, list[str]],
    release: str,
    release_commit: str,
    ordinal: int,
) -> dict[str, Any]:
    """Build one ledger row from a parsed record and its raw fields."""
    title = _first(fields, "RECORD_TITLE")
    date = _first(fields, "DATE")
    splash = _first(fields, "PK$SPLASH")
    ms_type = _sub(fields, "AC$MASS_SPECTROMETRY", "MS_TYPE")
    ms_level = _ms_level(ms_type)
    adduct = _sub(fields, "MS$FOCUSED_ION", "PRECURSOR_TYPE")
    declared_charge = _charge_from_adduct(adduct)
    polarity = _polarity(_sub(fields, "AC$MASS_SPECTROMETRY", "ION_MODE"))
    ce_value, ce_unit, ce_reasons = _parse_collision_energy(
        _sub(fields, "AC$MASS_SPECTROMETRY", "COLLISION_ENERGY")
    )
    rt_seconds, rt_original = _retention_time_seconds(
        _sub(fields, "AC$CHROMATOGRAPHY", "RETENTION_TIME")
    )
    inchikey = record.inchikey.strip() or None
    connectivity = _connector(record) or None
    name = _first(fields, "CH$NAME")
    confidence = _sub(fields, "COMMENT", "CONFIDENCE")
    license_id = _first(fields, "LICENSE")
    redistribute = _license_verdict(license_id)
    simulated = _isisedeclared_simulated(fields, title)

    # CE text that is present but not a scalar/known unit is recorded as
    # informational metadata, not as an eligibility failure.
    informational: list[str] = [
        reason for reason in ce_reasons if reason != "missing_collision_energy"
    ]
    hard: list[str] = []
    soft: list[str] = []
    if "missing_collision_energy" in ce_reasons:
        soft.append("missing_collision_energy")

    if simulated:
        hard.append("declared_in_silico_or_predicted")
    if ms_level != 2:
        hard.append("not_ms2")
    if inchikey is None or connectivity is None:
        hard.append("missing_full_inchikey")
    if not np.isfinite(record.precursor_mz):
        hard.append("missing_precursor")
    elif record.precursor_mz <= 0:
        hard.append("nonpositive_precursor")
    if record.mz.size == 0:
        hard.append("empty_peaks")
    elif record.mz.size < MIN_REFERENCE_PEAKS:
        hard.append("too_few_peaks_for_min_matched_peaks")
    elif not np.all(np.isfinite(record.mz)) or not np.all(
        np.isfinite(record.intensities)
    ):
        hard.append("nonfinite_peaks")
    elif np.any(np.diff(record.mz) <= 0):
        hard.append("nonmonotonic_peaks")
    if polarity == "unknown":
        hard.append("unknown_polarity")
    if not adduct:
        hard.append("missing_adduct")
    elif declared_charge is None:
        hard.append("unparsed_adduct_charge")
    elif polarity != "unknown" and (declared_charge > 0) != (polarity == "positive"):
        hard.append("polarity_charge_conflict")
    if _first(fields, "DEPRECATED"):
        hard.append("source_deprecated")
    if confidence.lower() != "standard compound":
        soft.append("not_standard_compound_assertion")
    if redistribute == "unresolved":
        soft.append("license_unresolved")
    elif redistribute == "restricted":
        soft.append("license_not_cleared")

    if hard:
        disposition = "excluded"
    elif soft:
        disposition = "challenge"
    else:
        disposition = "eligible"
    reasons = sorted(set(hard + soft + informational))

    uid = f"massbank-{release}-{record.accession}"
    return {
        "record_uid": uid,
        "source": {
            "namespace": "massbank",
            "accession": record.accession,
            "asset_id": f"massbank-{release}:{record.source_path}",
            "parser_ordinal": ordinal,
            "native_scan": None,
            "annotation_revision": None,
            "release_version": release,
            "release_commit": release_commit,
            "source_file_sha256": record.source_sha256,
            "source_date": date or None,
        },
        "chemical_identity": {
            "structure_key": inchikey or f"unresolved:{record.accession}",
            "original_inchikey": inchikey,
            "standardized_inchikey": None,
            "connectivity_key": connectivity,
            "standardization_policy_id": STANDARDIZATION_POLICY,
            "truth_tier": (
                "repository_asserted"
                if confidence.lower() == "standard compound" and inchikey
                else "unknown"
            ),
            "truth_evidence": [f"file://cohort/{record.source_path}"],
            "compound_name": name or None,
            "structure_source": _structure_sources(fields),
        },
        "measurement": {
            "spectrum_kind": (
                "in_silico"
                if simulated
                else ("experimental_ms2" if ms_level == 2 else "experimental_msn")
            ),
            "ms_level": ms_level,
            "precursor_mz": (
                float(record.precursor_mz) if np.isfinite(record.precursor_mz) else None
            ),
            "adduct": adduct or None,
            "charge": declared_charge,
            "polarity": polarity,
            "instrument_model": _first(fields, "AC$INSTRUMENT") or None,
            "analyzer": _analyzer(_first(fields, "AC$INSTRUMENT_TYPE")),
            "collision_energy_value": ce_value,
            "collision_energy_unit": ce_unit,
            "collision_energy_original": (
                _sub(fields, "AC$MASS_SPECTROMETRY", "COLLISION_ENERGY") or None
            ),
            "retention_time_seconds": rt_seconds,
            "retention_time_original": rt_original,
            "spectrum_representation": "centroid",
            "ionization_method": _ionization_method(
                _sub(fields, "AC$MASS_SPECTROMETRY", "IONIZATION")
            ),
            "ionization_method_original": (
                _sub(fields, "AC$MASS_SPECTROMETRY", "IONIZATION") or None
            ),
            "inlet_type": _inlet_type(_first(fields, "AC$INSTRUMENT_TYPE")),
        },
        "lineage": {
            "acquisition_group_id": None,  # filled after the scan
            "raw_file_sha256": None,
            "laboratory": record.metadata.get("laboratory") or None,
            "sample_or_standard_lot_id": None,
            "derivative_parent_uids": [],
            "duplicate_component_id": None,  # filled after the scan
            "independence": "unknown",
            "independence_evidence": ["no_raw_file_or_scan_link_in_source_record"],
        },
        "rights": {
            "license_id": license_id or None,
            "attribution": " / ".join(
                part
                for part in (
                    _first(fields, "AUTHORS"),
                    _first(fields, "COPYRIGHT"),
                )
                if part
            ),
            "evidence_urls": [],
            "redistribute": redistribute,
        },
        "spectral_content": {
            "raw_peak_sha256": peak_hash(record),
            "normalized_peak_sha256": None,
            "peak_count": int(record.mz.size),
            "hash_policy_id": HASH_POLICY,
            "splash": splash or None,
        },
        "selection": {
            "disposition": disposition,
            "reasons": reasons,
            "split": "unassigned",
            "roles": [],
        },
    }


def _iter_records(
    root: Path, labs: Iterable[str]
) -> Iterator[tuple[Path, bytes, Record]]:
    for lab in labs:
        lab_dir = root / lab
        if not lab_dir.is_dir():
            raise SystemExit(f"missing laboratory directory: {lab_dir}")
        for path in sorted(lab_dir.glob("*.txt")):
            content = path.read_bytes()
            try:
                record = _parse(content, f"{lab}/{path.name}")
            except (ValueError, UnicodeDecodeError) as error:  # pragma: no cover
                print(f"skip unparsable record {path}: {error}", file=sys.stderr)
                continue
            yield path, content, record


def _assign_groups(rows: list[dict[str, Any]]) -> None:
    """Fill transaction-scope group identifiers and independence verdicts."""
    by_acquisition: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        measurement = row["measurement"]
        precursor = measurement["precursor_mz"]
        key = "|".join(
            [
                str(row["lineage"]["laboratory"]),
                str(measurement["instrument_model"]),
                str(row["chemical_identity"]["connectivity_key"]),
                f"{precursor:.4f}" if precursor is not None else "unresolved",
                str(measurement["collision_energy_original"]),
            ]
        )
        group = hashlib.sha256(key.encode()).hexdigest()[:16]
        row["lineage"]["acquisition_group_id"] = f"acq-{group}"
        row["lineage"]["duplicate_component_id"] = (
            f"peaks-{row['spectral_content']['raw_peak_sha256'][:16]}"
        )
        by_acquisition[group].append(row)

    for members in by_acquisition.values():
        if len(members) > 1:
            accessions = sorted(m["source"]["accession"] for m in members)
            for member in members:
                member["lineage"]["independence"] = "same_acquisition"
                member["lineage"]["independence_evidence"] = [
                    "shared_laboratory_instrument_precursor_ce_string",
                    "co_recorded:" + ",".join(accessions),
                ]


def _duplicates(
    rows: list[dict[str, Any]],
) -> tuple[list[dict], list[dict], list[dict]]:
    """Return informative duplicate groups, SPLASH-equal groups and collisions.

    One-peak (and two-peak) spectra collide trivially on an exact hash, so they
    are reported separately and never counted as duplicate evidence.
    """
    exact: dict[str, list[dict]] = defaultdict(list)
    splash: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        exact[row["spectral_content"]["raw_peak_sha256"]].append(row)
        if row["spectral_content"].get("splash"):
            splash[row["spectral_content"]["splash"]].append(row)

    exact_groups: list[dict] = []
    collisions: list[dict] = []
    for digest, members in exact.items():
        if len(members) < 2:
            continue
        minimum_peaks = min(m["spectral_content"]["peak_count"] for m in members)
        group = {
            "rule": "exact_peak_hash_v1",
            "peak_sha256": digest,
            "accessions": sorted(m["source"]["accession"] for m in members),
            "laboratories": sorted({str(m["lineage"]["laboratory"]) for m in members}),
            "same_connectivity": len(
                {m["chemical_identity"]["connectivity_key"] for m in members}
            )
            == 1,
            "min_peak_count": minimum_peaks,
        }
        if minimum_peaks < MIN_REFERENCE_PEAKS:
            group["rule"] = "low_information_hash_collision_v1"
            group["decision"] = "not_duplicate_evidence"
            collisions.append(group)
        else:
            group["decision"] = "retain_all_pending_human_review"
            exact_groups.append(group)

    near_groups: list[dict] = []
    for splash_digest, members in splash.items():
        hashes = {m["spectral_content"]["raw_peak_sha256"] for m in members}
        if len(members) < 2 or len(hashes) == 1:
            continue
        minimum_peaks = min(m["spectral_content"]["peak_count"] for m in members)
        near_groups.append(
            {
                "rule": "shared_splash_different_exact_hash_v1",
                "splash": splash_digest,
                "accessions": sorted(m["source"]["accession"] for m in members),
                "peak_hash_count": len(hashes),
                "distinct_connectivities": len(
                    {
                        m["chemical_identity"]["connectivity_key"]
                        for m in members
                        if m["chemical_identity"]["connectivity_key"]
                    }
                ),
                "min_peak_count": minimum_peaks,
                "decision": (
                    "adjudicate_before_use"
                    if minimum_peaks >= MIN_REFERENCE_PEAKS
                    else "not_duplicate_evidence_low_information"
                ),
            }
        )
    return exact_groups, near_groups, collisions


def _aliases(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Group same connectivity with different full keys, or one key with many names."""
    by_connectivity: dict[str, list[dict]] = defaultdict(list)
    by_name_key: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        connectivity = row["chemical_identity"]["connectivity_key"]
        if connectivity:
            by_connectivity[connectivity].append(row)
        name = row["chemical_identity"]["compound_name"]
        if name:
            by_name_key[row["chemical_identity"]["structure_key"]].add(name)

    aliases = []
    for connectivity, members in by_connectivity.items():
        keys = sorted(
            {
                m["chemical_identity"]["original_inchikey"]
                for m in members
                if m["chemical_identity"]["original_inchikey"]
            }
        )
        if len(keys) > 1:
            aliases.append(
                {
                    "type": "stereo_or_salt_alias",
                    "connectivity_key": connectivity,
                    "full_keys": keys,
                    "accessions": sorted(m["source"]["accession"] for m in members),
                    "decision": "keep_in_one_split_pending_structure_review",
                }
            )
    for structure_key, names in by_name_key.items():
        if len(names) > 1:
            aliases.append(
                {
                    "type": "name_alias",
                    "structure_key": structure_key,
                    "names": sorted(names),
                    "decision": "display_only_use_accession_not_name_as_identity",
                }
            )
    return aliases


def _split_for(connectivity: str) -> str:
    """Deterministic planned split by connectivity (never applied to the ledger)."""
    digest = hashlib.sha256(f"{SPLIT_POLICY_ID}|{connectivity}".encode()).hexdigest()
    ordinal = int(digest[:8], 16) % 100
    if ordinal < 50:
        return "development"
    if ordinal < 80:
        return "test"
    return "reference_only"


def _leakage(
    rows: list[dict[str, Any]],
    exact_groups: list[dict],
    splash_groups: list[dict],
) -> dict[str, Any]:
    """Report planned-split, acquisition and mirror leakage signals.

    Two weaker checks that would be vacuously zero are deliberately absent:
    the acquisition group contains the laboratory and connectivity, so it can
    never span laboratories or connectivity-defined splits. The real question
    is whether one connectivity carries several acquisitions, which must be
    assigned to the same role before any confirmatory run.
    """
    per_connectivity_labs: dict[str, set[str]] = defaultdict(set)
    per_connectivity_acquisitions: dict[str, set[str]] = defaultdict(set)
    split_counts: Counter[str] = Counter()

    for row in rows:
        connectivity = row["chemical_identity"]["connectivity_key"]
        if not connectivity:
            continue
        per_connectivity_labs[connectivity].add(str(row["lineage"]["laboratory"]))
        per_connectivity_acquisitions[connectivity].add(
            row["lineage"]["acquisition_group_id"]
        )
        split_counts[_split_for(connectivity)] += 1

    repeated_connectivities = {
        key: len(groups)
        for key, groups in per_connectivity_acquisitions.items()
        if len(groups) > 1
    }
    cross_lab = {
        key: sorted(labs)
        for key, labs in per_connectivity_labs.items()
        if len(labs) > 1
    }
    distribution = Counter(repeated_connectivities.values())
    splash_across_structures = [
        group
        for group in splash_groups
        if group["peak_hash_count"] > 1
        and group.get("distinct_connectivities", 0) > 1
        and group["min_peak_count"] >= MIN_REFERENCE_PEAKS
    ]
    return {
        "split_policy_id": SPLIT_POLICY_ID,
        "split_unit": "connectivity_key",
        "status": "simulation_only_split_not_applied_to_ledger",
        "planned_split_record_counts": dict(split_counts),
        "connectivities": len(per_connectivity_acquisitions),
        "connectivities_with_multiple_acquisition_groups": {
            "count": len(repeated_connectivities),
            "acquisition_group_count_distribution": {
                str(key): value for key, value in sorted(distribution.items())
            },
        },
        "connectivity_groups_seen_in_multiple_laboratories": {
            "count": len(cross_lab),
            "note": (
                "Same declared structure measured in two laboratories. Not an "
                "acquisition duplicate, but it needs independent-standard and "
                "mirror review before either record can serve as a holdout."
            ),
            "example": dict(list(cross_lab.items())[:5]),
        },
        "cross_laboratory_exact_peak_mirrors": [
            group for group in exact_groups if len(group["laboratories"]) > 1
        ],
        "same_splash_groups_crossing_structures": {
            "count": len(splash_across_structures),
            "example": splash_across_structures[:5],
            "note": (
                "Equal SPLASH with different peak hashes and different "
                "connectivity keys is a data-integrity or alias flag, not proof "
                "of a copied spectrum."
            ),
        },
        "limitation": (
            "A connectivity-based split cannot separate repeated measurements of "
            "one standard. All acquisition groups for a connectivity must be "
            "assigned to the same role by an explicit adjudication step."
        ),
    }


def _summarize(rows: list[dict[str, Any]], **extra: Any) -> dict[str, Any]:
    disposition = Counter(row["selection"]["disposition"] for row in rows)
    reasons: Counter[str] = Counter()
    for row in rows:
        reasons.update(row["selection"]["reasons"])
    labs = Counter(str(row["lineage"]["laboratory"]) for row in rows)
    licenses = Counter(str(row["rights"]["license_id"]) for row in rows)
    ce_units = Counter(str(row["measurement"]["collision_energy_unit"]) for row in rows)
    polarities = Counter(row["measurement"]["polarity"] for row in rows)
    truth = Counter(row["chemical_identity"]["truth_tier"] for row in rows)
    return {
        "status": "preliminary_inventory_not_a_freeze",
        "record_count": len(rows),
        "disposition": dict(disposition),
        "exclusion_and_challenge_reasons": dict(reasons.most_common()),
        "laboratories": dict(labs),
        "licenses": dict(licenses),
        "collision_energy_units": dict(ce_units),
        "polarities": dict(polarities),
        "truth_tiers": dict(truth),
        **extra,
    }


def _write_jsonl(path: Path, rows: Iterable[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf8") as handle:
        for row in rows:
            handle.write(json.dumps(row, sort_keys=True) + "\n")


def _sample(rows: list[dict[str, Any]], size: int) -> list[dict[str, Any]]:
    """Pick a deterministic, disposition-stratified sample for review."""
    ordered = sorted(
        rows, key=lambda row: hashlib.sha256(row["record_uid"].encode()).hexdigest()
    )
    buckets: dict[str, list[dict]] = defaultdict(list)
    for row in ordered:
        buckets[row["selection"]["disposition"]].append(row)
    picked: list[dict[str, Any]] = []
    per_bucket = max(1, size // max(1, len(buckets)))
    for bucket in sorted(buckets):
        picked.extend(buckets[bucket][:per_bucket])
    return picked[:size]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--massbank-root", type=Path, required=True)
    parser.add_argument("--release", required=True)
    parser.add_argument("--release-commit", required=True)
    parser.add_argument("--lab", action="append", default=[])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--sample-size", type=int, default=60)
    parser.add_argument("--max-records", type=int, default=0)
    args = parser.parse_args()

    labs = args.lab or ["Athens_Univ", "Eawag"]
    args.out.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, Any]] = []
    for ordinal, (_path, content, record) in enumerate(
        _iter_records(args.massbank_root, labs)
    ):
        if args.max_records and len(rows) >= args.max_records:
            break
        fields = _field_map(content)
        rows.append(
            _row(
                record=record,
                fields=fields,
                release=args.release,
                release_commit=args.release_commit,
                ordinal=ordinal,
            )
        )

    accessions = [row["source"]["accession"] for row in rows]
    if len(accessions) != len(set(accessions)):
        raise SystemExit("duplicate accession in scanned cohort")

    _assign_groups(rows)
    exact_groups, near_groups, collisions = _duplicates(rows)
    aliases = _aliases(rows)
    leakage = _leakage(rows, exact_groups, near_groups)

    _write_jsonl(args.out / "records.jsonl", rows)
    _write_jsonl(args.out / "duplicates.exact.jsonl", exact_groups)
    _write_jsonl(args.out / "duplicates.splash.jsonl", near_groups)
    _write_jsonl(args.out / "collisions.low_information.jsonl", collisions)
    _write_jsonl(args.out / "aliases.jsonl", aliases)
    _write_jsonl(args.out / "records.sample.jsonl", _sample(rows, args.sample_size))

    acquisition_groups = Counter(row["lineage"]["acquisition_group_id"] for row in rows)
    repeated = [
        {
            "acquisition_group_id": group,
            "record_count": count,
            "accessions": sorted(
                row["source"]["accession"]
                for row in rows
                if row["lineage"]["acquisition_group_id"] == group
            ),
        }
        for group, count in acquisition_groups.items()
        if count > 1
    ]
    _write_jsonl(args.out / "acquisitions.repeated.jsonl", repeated)
    (args.out / "leakage.json").write_text(
        json.dumps(leakage, indent=2, sort_keys=True) + "\n", encoding="utf8"
    )

    summary = _summarize(
        rows,
        dataset_id=f"massbank-{args.release}-inventory",
        release={
            "version": args.release,
            "commit": args.release_commit,
            "root": str(args.massbank_root),
        },
        input_laboratories=labs,
        ledger_schema=f"{SCHEMA_BASE} (proposed additive extension {SCHEMA_EXTENSION})",
        hash_policy=HASH_POLICY,
        duplicate_groups={
            "exact_informative": len(exact_groups),
            "splash_equal": len(near_groups),
            "low_information_collisions": len(collisions),
        },
        min_reference_peaks=MIN_REFERENCE_PEAKS,
        alias_groups=len(aliases),
        repeated_acquisition_groups=len(repeated),
        records_in_repeated_acquisition_groups=sum(
            item["record_count"] for item in repeated
        ),
        leakage=leakage,
        source_script={
            "path": str(Path(__file__).resolve()),
            "sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        },
        generated_by="scripts/validation_benchmark/corpus_inventory.py",
        non_claims=[
            "not a frozen corpus",
            "not validated identification accuracy",
            "repository assertions are not verified standard identity",
            "no retrieval, accuracy or FDR evaluation was run",
        ],
    )
    (args.out / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf8"
    )
    print(
        json.dumps({k: summary[k] for k in ("record_count", "disposition")}, indent=2)
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
