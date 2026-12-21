"""Build E2E inputs from pinned MassBank CC BY fixtures (independent parser).

Library: Eawag records -> MSP.  Queries: Athens records (+ controls) -> minimal mzML.
Control queries are DERIVED from the real Athens valsartan peaks with one field altered.
"""
import base64, struct, sys, zlib
from pathlib import Path

fx = Path(sys.argv[1]); out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)

def parse(p):
    meta, peaks, inpk = {}, [], False
    for line in p.read_text().splitlines():
        if line.startswith("PK$PEAK:"): inpk = True; continue
        if inpk:
            if line.startswith("//"): break
            mz, inten, _ = line.split(); peaks.append((float(mz), float(inten))); continue
        if ": " in line:
            k, v = line.split(": ", 1)
            if k == "CH$NAME" and "name" in meta: continue
            if k == "CH$NAME": meta["name"] = v
            elif k == "CH$FORMULA": meta["formula"] = v
            elif k == "CH$LINK" and v.startswith("INCHIKEY"): meta["inchikey"] = v.split()[1]
            elif k == "MS$FOCUSED_ION" and v.startswith("PRECURSOR_M/Z"): meta["pmz"] = float(v.split()[1])
            elif k == "MS$FOCUSED_ION" and v.startswith("PRECURSOR_TYPE"): meta["adduct"] = v.split()[1]
            elif k == "AC$MASS_SPECTROMETRY" and v.startswith("ION_MODE"): meta["ionmode"] = v.split()[1].lower()
            elif k == "ACCESSION": meta["acc"] = v
    return meta, peaks

recs = {p.stem: parse(p) for p in sorted(fx.glob("*.txt"))}
lib = [r for k, r in recs.items() if "Eawag" in k]
with open(out / "library.msp", "w") as fh:
    for m, pk in lib:
        fh.write(f"NAME: {m['name']}\nDB#: {m['acc']}\nPRECURSORMZ: {m['pmz']}\nPRECURSORTYPE: {m['adduct']}\n"
                 f"IONMODE: {m['ionmode']}\nFORMULA: {m['formula']}\nINCHIKEY: {m['inchikey']}\nNum Peaks: {len(pk)}\n")
        fh.write("".join(f"{a}\t{b}\n" for a, b in pk) + "\n")

def b64(vals):
    return base64.b64encode(struct.pack(f"<{len(vals)}d", *vals)).decode()

athens = {m["name"]: (m, pk) for k, (m, pk) in recs.items() if "Athens" in k}
val_m, val_pk = athens["Valsartan"]; dia_m, dia_pk = athens["Diazepam"]
queries = [  # (id, precursor_mz, polarity, rt_minutes, peaks)
    ("Q1_valsartan_athens", val_m["pmz"], "positive", 2.5, val_pk),
    ("Q2_diazepam_athens_2peaks", dia_m["pmz"], "positive", 3.0, dia_pk),
    ("Q3_valsartan_precursor_plus0.05Da", val_m["pmz"] + 0.05, "positive", 2.5, val_pk),
    ("Q4_valsartan_as_negative_mode", val_m["pmz"], "negative", 2.5, val_pk),
    ("Q5_valsartan_peaks_at_unlisted_mass", 512.3001, "positive", 4.0, val_pk),
]
spectra_xml = []
for i, (sid, pmz, pol, rtmin, pk) in enumerate(queries):
    mzs = [a for a, _ in pk]; ints = [b for _, b in pk]
    polacc = "MS:1000130\" name=\"positive scan" if pol == "positive" else "MS:1000129\" name=\"negative scan"
    spectra_xml.append(f'''<spectrum index="{i}" id="{sid}" defaultArrayLength="{len(mzs)}">
<cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
<cvParam cvRef="MS" accession="{polacc}" value=""/>
<cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
<scanList count="1"><cvParam cvRef="MS" accession="MS:1000795" name="no combination" value=""/>
<scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rtmin}" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>
<precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>
<cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{pmz!r}" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
<cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="{1 if pol == 'positive' else -1}"/>
</selectedIon></selectedIonList><activation><cvParam cvRef="MS" accession="MS:1000133" name="collision-induced dissociation" value=""/></activation></precursor></precursorList>
<binaryDataArrayList count="2">
<binaryDataArray encodedLength="{len(b64(mzs))}"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value="" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/><binary>{b64(mzs)}</binary></binaryDataArray>
<binaryDataArray encodedLength="{len(b64(ints))}"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value="" unitCvRef="MS" unitAccession="MS:1000131" unitName="number of detector counts"/><binary>{b64(ints)}</binary></binaryDataArray>
</binaryDataArrayList></spectrum>''')
(out / "queries.mzML").write_text(f'''<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
<cvList count="2"><cv id="MS" fullName="PSI-MS" URI="https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo"/><cv id="UO" fullName="Unit Ontology" URI="http://ontologies.berkeleybop.org/uo.obo"/></cvList>
<fileDescription><fileContent><cvParam cvRef="MS" accession="MS:1000580" name="MSn spectrum" value=""/></fileContent></fileDescription>
<softwareList count="1"><software id="probe" version="0"><cvParam cvRef="MS" accession="MS:1000799" name="custom unreleased software tool" value=""/></software></softwareList>
<instrumentConfigurationList count="1"><instrumentConfiguration id="IC1"><cvParam cvRef="MS" accession="MS:1000031" name="instrument model" value=""/></instrumentConfiguration></instrumentConfigurationList>
<dataProcessingList count="1"><dataProcessing id="dp"><processingMethod order="1" softwareRef="probe"><cvParam cvRef="MS" accession="MS:1000544" name="Conversion to mzML" value=""/></processingMethod></dataProcessing></dataProcessingList>
<run id="run1" defaultInstrumentConfigurationRef="IC1"><spectrumList count="{len(spectra_xml)}" defaultDataProcessingRef="dp">
{chr(10).join(spectra_xml)}
</spectrumList></run></mzML>
''')
print("wrote", out, [q[0] for q in queries])
