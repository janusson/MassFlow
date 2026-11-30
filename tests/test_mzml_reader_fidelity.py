"""Differential fidelity of MassFlow's mzML reader against matchms' importer.

``io._mzml_spectra_with_native_identity`` replaced ``matchms.importing.load_from_mzml``
during 0.1.0a1 release verification so the native spectrum ID and scan polarity
survive import. These tests pin that the replacement is otherwise identical to the
matchms importer it mirrors: the same spectra in the same order, bit-identical
float64 peak arrays and identical values for every metadata key matchms produces.
The input variants cover the encodings that reach the reader in practice. Every
document is real PSI-MS mzML parsed by pyteomics; nothing is mocked.
"""

from __future__ import annotations

import base64
import struct
import zlib
from pathlib import Path
from typing import Optional

import numpy as np
import pytest
from matchms.importing import load_from_mzml

from MassFlow import io

pytestmark = [pytest.mark.core]

_POLARITY_TERMS = {
    "positive": '<cvParam cvRef="MS" accession="MS:1000130" name="positive scan" value=""/>',
    "negative": '<cvParam cvRef="MS" accession="MS:1000129" name="negative scan" value=""/>',
    None: "",
}


def _array(
    values: list[float], accession: str, name: str, *, bits: int, zlib_compressed: bool
) -> str:
    """Encode one mzML binary array with the requested precision and compression."""
    raw = struct.pack(f"<{len(values)}{'d' if bits == 64 else 'f'}", *values)
    if zlib_compressed:
        raw = zlib.compress(raw)
    encoded = base64.b64encode(raw).decode()
    precision = (
        '<cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>'
        if bits == 64
        else '<cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>'
    )
    compression = (
        '<cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>'
        if zlib_compressed
        else '<cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>'
    )
    return (
        f'<binaryDataArray encodedLength="{len(encoded)}">{precision}{compression}'
        f'<cvParam cvRef="MS" accession="{accession}" name="{name}" value=""/>'
        f"<binary>{encoded}</binary></binaryDataArray>"
    )


def _spectrum(
    index: int,
    native_id: str,
    *,
    ms_level: int,
    polarity: Optional[str],
    peaks: list[tuple[float, float]],
    bits: int = 64,
    zlib_compressed: bool = False,
    charge: Optional[int] = None,
    param_group: Optional[str] = None,
) -> str:
    """Render one spectrum element (MS2 records carry a precursor)."""
    mz_values = [mz for mz, _ in peaks]
    intensity_values = [intensity for _, intensity in peaks]
    group_ref = (
        f'<referenceableParamGroupRef ref="{param_group}"/>' if param_group else ""
    )
    charge_term = (
        f'<cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="{charge}"/>'
        if charge is not None
        else ""
    )
    precursor = (
        ""
        if ms_level == 1
        else (
            '<precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>'
            f'<cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{195.0876 + index}"/>'
            f"{charge_term}</selectedIon></selectedIonList></precursor></precursorList>"
        )
    )
    return (
        f'<spectrum index="{index}" id="{native_id}" defaultArrayLength="{len(peaks)}">'
        f"{group_ref}"
        f'<cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{ms_level}"/>'
        f"{_POLARITY_TERMS[polarity]}"
        '<scanList count="1"><scan>'
        f'<cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{0.5 * (index + 1)}" '
        'unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>'
        f"{precursor}"
        '<binaryDataArrayList count="2">'
        f"{_array(mz_values, 'MS:1000514', 'm/z array', bits=bits, zlib_compressed=zlib_compressed)}"
        f"{_array(intensity_values, 'MS:1000515', 'intensity array', bits=bits, zlib_compressed=zlib_compressed)}"
        "</binaryDataArrayList></spectrum>"
    )


def _document(
    spectra: list[str], *, param_groups: str = "", indexed: bool = False
) -> str:
    """Wrap spectra in an mzML run, optionally inside a valid indexedmzML envelope."""
    body = (
        '<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">'
        f"{param_groups}"
        f'<run id="run"><spectrumList count="{len(spectra)}">{"".join(spectra)}'
        "</spectrumList></run></mzML>"
    )
    if not indexed:
        return '<?xml version="1.0" encoding="utf-8"?>' + body
    head = (
        '<?xml version="1.0" encoding="utf-8"?>'
        '<indexedmzML xmlns="http://psi.hupo.org/ms/mzml">'
    )
    prefix = head + body
    offsets = []
    search_from = 0
    for spectrum in spectra:
        native_id = spectrum.split('id="', 1)[1].split('"', 1)[0]
        position = prefix.index("<spectrum ", search_from)
        offsets.append(
            f'<offset idRef="{native_id}">{len(prefix[:position].encode())}</offset>'
        )
        search_from = position + 1
    index_list = (
        '<indexList count="1"><index name="spectrum">'
        + "".join(offsets)
        + "</index></indexList>"
    )
    index_offset = len(prefix.encode())
    return (
        prefix
        + index_list
        + f"<indexListOffset>{index_offset}</indexListOffset>"
        + "<fileChecksum>0000000000000000000000000000000000000000</fileChecksum>"
        + "</indexedmzML>"
    )


_PEAKS = [(42.0344, 150.0), (83.0608, 420.0), (110.0717, 850.0), (138.0662, 999.0)]
_UNSORTED = [_PEAKS[2], _PEAKS[0], _PEAKS[3], _PEAKS[1]]
_NEGATIVE_GROUP = (
    '<referenceableParamGroupList count="1"><referenceableParamGroup id="negative_mode">'
    '<cvParam cvRef="MS" accession="MS:1000129" name="negative scan" value=""/>'
    "</referenceableParamGroup></referenceableParamGroupList>"
)

VARIANTS: dict[str, tuple[str, list[Optional[str]], list[str]]] = {
    "uncompressed_64bit": (
        _document(
            [
                _spectrum(
                    0, "scan=1", ms_level=2, polarity="positive", peaks=_PEAKS, charge=1
                )
            ]
        ),
        ["positive"],
        ["scan=1"],
    ),
    "zlib_32bit": (
        _document(
            [
                _spectrum(
                    0,
                    "scan=1",
                    ms_level=2,
                    polarity="negative",
                    peaks=_PEAKS,
                    bits=32,
                    zlib_compressed=True,
                )
            ]
        ),
        ["negative"],
        ["scan=1"],
    ),
    "interleaved_ms1_unsorted_mixed_polarity": (
        _document(
            [
                _spectrum(0, "scan=1", ms_level=1, polarity="positive", peaks=_PEAKS),
                _spectrum(
                    1,
                    "scan=2",
                    ms_level=2,
                    polarity="positive",
                    peaks=_UNSORTED,
                    charge=1,
                ),
                _spectrum(2, "scan=3", ms_level=1, polarity="negative", peaks=_PEAKS),
                _spectrum(
                    3, "scan=4", ms_level=2, polarity="negative", peaks=_PEAKS, charge=1
                ),
                _spectrum(4, "scan=5", ms_level=2, polarity=None, peaks=_PEAKS),
            ]
        ),
        ["positive", "negative", None],
        ["scan=2", "scan=4", "scan=5"],
    ),
    "indexedmzml_zlib": (
        _document(
            [
                _spectrum(
                    0,
                    "scan=1",
                    ms_level=1,
                    polarity="positive",
                    peaks=_PEAKS,
                    zlib_compressed=True,
                ),
                _spectrum(
                    1,
                    "scan=2",
                    ms_level=2,
                    polarity="positive",
                    peaks=_PEAKS,
                    zlib_compressed=True,
                ),
            ],
            indexed=True,
        ),
        ["positive"],
        ["scan=2"],
    ),
    "param_group_polarity": (
        _document(
            [
                _spectrum(
                    0,
                    "scan=1",
                    ms_level=2,
                    polarity=None,
                    peaks=_PEAKS,
                    param_group="negative_mode",
                )
            ],
            param_groups=_NEGATIVE_GROUP,
        ),
        ["negative"],
        ["scan=1"],
    ),
}


@pytest.mark.parametrize("variant", sorted(VARIANTS))
def test_mzml_reader_matches_matchms_importer(tmp_path: Path, variant: str) -> None:
    """Same spectra, peaks and matchms metadata; plus native ID and ionmode."""
    text, expected_ionmodes, expected_ids = VARIANTS[variant]
    path = tmp_path / f"{variant}.mzML"
    path.write_text(text)

    reference = list(load_from_mzml(str(path), metadata_harmonization=False))
    loaded = list(io._mzml_spectra_with_native_identity(path))

    assert len(loaded) == len(reference) == len(expected_ids)
    for ours, theirs in zip(loaded, reference):
        assert ours.peaks.mz.dtype == np.float64
        assert ours.peaks.intensities.dtype == np.float64
        assert np.array_equal(ours.peaks.mz, theirs.peaks.mz)
        assert np.array_equal(ours.peaks.intensities, theirs.peaks.intensities)
        for key, value in theirs.metadata.items():
            assert ours.get(key) == value, key
        assert set(ours.metadata) - set(theirs.metadata) <= {
            "id",
            "ionmode",
            "massflow_native_id",
        }
    assert [s.get("id") for s in loaded] == expected_ids
    assert [s.get("ionmode") for s in loaded] == expected_ionmodes


def test_gzipped_mzml_remains_unsupported(tmp_path: Path) -> None:
    """Supported formats are unchanged: gzip-wrapped files are rejected, not guessed."""
    path = tmp_path / "run.mzML.gz"
    path.write_bytes(b"\x1f\x8b")
    with pytest.raises(ValueError, match="not supported"):
        list(io.load_spectra(path))
