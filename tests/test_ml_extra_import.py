"""Installed ML extras must import against the locked matchms public types."""

from __future__ import annotations

import numpy as np
import pytest
from matchms import Spectrum

pytestmark = pytest.mark.optional


def test_spec2vec_documents_use_current_matchms_fragments() -> None:
    from spec2vec import SpectrumDocument

    spectrum = Spectrum(
        mz=np.array([100.0, 150.0], dtype=np.float64),
        intensities=np.array([1.0, 0.5], dtype=np.float64),
        metadata={},
    )
    document = SpectrumDocument(spectrum, n_decimals=1)
    assert document.words == ["peak@100.0", "peak@150.0"]
    np.testing.assert_array_equal(document.peaks.mz, spectrum.peaks.mz)
