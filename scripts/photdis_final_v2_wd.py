"""Join the 447 frozen Gaia IDs to the published Gentile Fusillo EDR3 table."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import sys
from urllib.parse import urlencode
from urllib.request import urlopen

URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
TABLE = "J/MNRAS/508/3877/maincat"


def query(ids):
    q=urlencode({"-source":TABLE,"-out":"GaiaEDR3,Pwd,WDJname","-out.max":"unlimited","GaiaEDR3":",".join(ids)})
    with urlopen(f"{URL}?{q}",timeout=25) as response:
        raw=response.read()
    text=raw.decode()
    hits={}
    for row in text.splitlines():
        fields=row.split("\t")
        if len(fields)==3 and fields[0].strip().isdigit():
            key,p,name=map(str.strip,fields)
            if key not in ids or key in hits:
                raise ValueError("Unexpected VizieR object")
            hits[key]=(p,name)
    if "#Name: "+TABLE not in text:
        if "#INFO" not in text or "No table found" not in text:
            raise ValueError("Unexpected VizieR response")
    return hits,hashlib.sha256(raw).hexdigest()


def run(directory):
    with (directory/"gaia_447_identities.csv").open() as stream:
        sample=list(csv.DictReader(stream))
    assert len(sample)==447 and all(r["TYPE"]=="PSF" for r in sample)
    ids=[r["source_id"] for r in sample]
    assert len(set(ids))==len(ids)
    chunks=[ids[j:j+25] for j in range(0,len(ids),25)]
    with ThreadPoolExecutor(max_workers=4) as pool:
        checked=list(pool.map(query,chunks))
    found={key:value for result,_ in checked for key,value in result.items()}
    with (directory/"white_dwarf_crossmatch.csv").open("w") as stream:
        w=csv.writer(stream,lineterminator="\n")
        w.writerow(("ls_id","source_id","TYPE","historical47","in_published_catalogue","Pwd","WDJname"))
        for r in sample:
            i=r["source_id"]
            w.writerow((r["ls_id"],i,"PSF",r["old47"],i in found,*found.get(i,("",""))))
    (directory/"white_dwarf_provenance.json").write_text(json.dumps(dict(
        catalogue=TABLE, endpoint=URL, query_response_sha256=[h for _,h in checked], input_sources=len(ids),
        matches=len(found), high_probability_075=sum(float(v[0] or 0)>.75 for v in found.values())),indent=2)+"\n")


if __name__=="__main__":
    run(Path(sys.argv[1]))
