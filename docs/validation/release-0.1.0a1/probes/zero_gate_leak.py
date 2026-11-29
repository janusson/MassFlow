import numpy as np
from matchms import Spectrum
from MassFlow.config import SimilarityConfig
from MassFlow.similarity import SimilarityEngine

def sp(pmz, sid, mz=(100.0, 200.0)):
    return Spectrum(mz=np.array(mz, dtype=np.float64), intensities=np.ones(len(mz)),
                    metadata={"id": sid, "precursor_mz": pmz, "compound_name": sid, "ionmode": "positive"})

q = sp(400.0, "q")
refs = [sp(400.001, "ref_in_window"), sp(650.0, "ref_far_250Da", mz=(300.0, 310.0))]
for mode in ({"ms1_tolerance": 0.02}, {"resolution_ppm": 5.0}):
    for alg in ("cosine", "modified_cosine"):
        cfg = SimilarityConfig(algorithm=alg, ms2_tolerance=0.02, min_score=0.0, min_matched_peaks=0, **mode)
        res = SimilarityEngine(cfg).search(query_spectra=[q], reference_spectra=refs, min_score=0.0, include_decoys=False)
        print(mode, alg, [(r["reference_id"] if "reference_id" in r else r.get("compound_name"), float(r["score"]), r.get("matched_peaks")) for r in res])
