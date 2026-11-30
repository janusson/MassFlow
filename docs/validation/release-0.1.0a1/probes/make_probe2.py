import sys, re
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
src = Path(sys.argv[1]).read_text()   # reuse e2e mzML as template source of peaks
out = Path(sys.argv[2])
lib = Path(sys.argv[3]).read_text().split("\n\n")[0]  # Eawag valsartan block
peaks = [tuple(map(float, l.split("\t"))) for l in lib.splitlines() if re.match(r"^\d", l)]
import base64, struct
def b64(v): return base64.b64encode(struct.pack(f"<{len(v)}d", *v)).decode()
def spec(i, sid, pmz, polarity, charge, pk):
    mz=[a for a,_ in pk]; it=[b for _,b in pk]
    pol = {"positive": '<cvParam cvRef="MS" accession="MS:1000130" name="positive scan" value=""/>',
           "negative": '<cvParam cvRef="MS" accession="MS:1000129" name="negative scan" value=""/>'}[polarity]
    ch = f'<cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="{charge}"/>' if charge is not None else ""
    return f'''<spectrum index="{i}" id="{sid}" defaultArrayLength="{len(mz)}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>{pol}
<cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><cvParam cvRef="MS" accession="MS:1000795" name="no combination" value=""/><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{1.0+i}" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>
<precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{pmz}" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>{ch}</selectedIon></selectedIonList><activation><cvParam cvRef="MS" accession="MS:1000133" name="collision-induced dissociation" value=""/></activation></precursor></precursorList>
<binaryDataArrayList count="2"><binaryDataArray encodedLength="{len(b64(mz))}"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value="" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/><binary>{b64(mz)}</binary></binaryDataArray>
<binaryDataArray encodedLength="{len(b64(it))}"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value="" unitCvRef="MS" unitAccession="MS:1000131" unitName="number of detector counts"/><binary>{b64(it)}</binary></binaryDataArray></binaryDataArrayList></spectrum>'''
dup = sorted(peaks + [peaks[3]])
specs = [
  spec(0, "controllerType=0 controllerNumber=1 scan=101", 436.2343, "positive", 1, dup),        # duplicate fragment row -> rejected
  spec(1, "controllerType=0 controllerNumber=1 scan=102", 436.2343, "positive", 1, peaks),      # genuine positive self-match
  spec(2, "controllerType=0 controllerNumber=1 scan=103", 436.2343, "negative", None, peaks),   # negative scan, no charge state
  spec(3, "controllerType=0 controllerNumber=1 scan=104", 436.2343, "negative", 1, peaks),      # negative scan, unsigned charge state 1
]
head = src.split("<spectrumList")[0]
out.write_text(head + f'<spectrumList count="{len(specs)}" defaultDataProcessingRef="dp">\n' + "\n".join(specs) + "\n</spectrumList></run></mzML>\n")
print("ok")
