#!/usr/bin/env python3
"""Test script to demonstrate the bug in issue #95."""

import numpy as np
from matchms import Spectrum
from MassFlow import processing
from MassFlow.config import ProcessingConfig


def test_precursor_out_of_range_but_fragments_in_range():
    """Test case from issue #95: precursor m/z 800 with informative fragments 50-500
    should NOT be rejected solely for precursor > 500."""
    spectrum = Spectrum(
        mz=np.array([50.0, 100.0, 200.0, 500.0, 800.0], dtype=np.float64),
        intensities=np.array([10.0, 50.0, 100.0, 80.0, 5.0], dtype=np.float64),
        metadata={"id": "test_precursor_800", "precursor_mz": 800.0},
    )

    # filter_by_mz=True with mz_max=500
    config = ProcessingConfig(
        filter_by_mz=True, mz_min=50.0, mz_max=500.0, noise_threshold=0.0, min_peaks=1
    )

    results = processing.process_spectra_batch([spectrum], config)
    print(f"Results: {len(results)}")
    if results:
        print(f"Peaks m/z: {results[0].peaks.mz}")
        print(f"Peaks intensities: {results[0].peaks.intensities}")
        print("PASS: Spectrum kept, fragments truncated correctly")
    else:
        print("FAIL: Spectrum was REJECTED (this is the BUG)")
    return len(results) > 0


if __name__ == "__main__":
    test_precursor_out_of_range_but_fragments_in_range()
