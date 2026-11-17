#!/usr/bin/env python3
"""Test the processing_fingerprint function."""

from MassFlow.library import processing_fingerprint, _PROCESSING_SEMANTICS_REVISION
from MassFlow.config import ProcessingConfig


def test_fingerprint():
    config = ProcessingConfig(filter_by_mz=True, mz_min=50.0, mz_max=500.0)

    fp1 = processing_fingerprint(config)
    print(f"Fingerprint with revision {_PROCESSING_SEMANTICS_REVISION}: {fp1}")

    # Same config should give same fingerprint
    fp2 = processing_fingerprint(config)
    print(f"Second call: {fp2}")
    print(f"Identical: {fp1 == fp2}")

    # Test that revision is included in payload
    import json
    import hashlib

    payload = {
        "config": config.model_dump(),
        "semantics_revision": _PROCESSING_SEMANTICS_REVISION,
    }
    expected = hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    print(f"Matches expected: {fp1 == expected}")


if __name__ == "__main__":
    test_fingerprint()
