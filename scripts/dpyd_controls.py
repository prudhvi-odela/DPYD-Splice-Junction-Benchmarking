from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
from http.client import IncompleteRead
import json
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
ALLELES = {
    "rs3918290": "chr1-97450058-C-T",
    "rs75017182": "chr1-97579893-G-C",
    "c.2766+3A>T": "chr1-97098486-T-A",
}
# Closed, 1-based intronic intervals, as used by Snaptron.
JUNCTIONS = {
    "exon14_skip": "chr1:97382462-97515725",
    "exon14_incoming": "chr1:97450224-97515725",
    "exon14_outgoing": "chr1:97382462-97450058",
    "cryptic_incoming": "chr1:97579938-97593217",
    "cryptic_outgoing": "chr1:97573971-97579893",
    "cryptic_canonical": "chr1:97573971-97593217",
    "exon21_skip": "chr1:97082471-97193068",
    "exon21_incoming": "chr1:97098633-97193068",
    "exon21_outgoing": "chr1:97082471-97098488",
}


def get(item):
    label, url = item
    receipt = {"url": url}
    try:
        with urlopen(url, timeout=27) as response:
            body = response.read()
            receipt.update(status=response.status, sha256=hashlib.sha256(body).hexdigest(),
                           body=body.decode())
    except (HTTPError, URLError, TimeoutError, IncompleteRead) as error:
        receipt.update(status=getattr(error, "code", None), error=str(error))
    return label, receipt


def main():
    jobs = {"ensembl_mane": "https://rest.ensembl.org/lookup/id/ENST00000370192?expand=1;content-type=application/json"}
    for cohort in ("PRJEB3366", "PRJNA742971"):
        query = urlencode(dict(accession=cohort, result="read_run",
                               fields="run_accession,sample_accession,sample_alias", format="tsv"))
        jobs[f"ena/{cohort}"] = f"https://www.ebi.ac.uk/ena/portal/api/filereport?{query}"
    for rsid in ("rs3918290", "rs75017182", "rs759732624"):
        jobs[f"genotypes/{rsid}"] = f"https://rest.ensembl.org/variation/human/{rsid}?genotypes=1;content-type=application/json"
    for label, allele in ALLELES.items():
        for tool in ("spliceai", "pangolin"):
            query = urlencode(dict(hg=38, variant=allele, distance=1000, mask=0))
            jobs[f"{label}/{tool}"] = f"https://{tool}-38-xwkwwwxdwq-uc.a.run.app/{tool}/?{query}"
        for version in ("gtex_v8", "gtex_v11"):
            chrom, pos, ref, alt = allele.split("-")
            query = urlencode(dict(datasetId=version, variantId=f"{chrom}_{pos}_{ref}_{alt}_b38"))
            jobs[f"{label}/{version}"] = f"https://gtexportal.org/api/v2/association/singleTissueSqtl?{query}"
    for collection in ("gtexv2", "srav3h"):
        for label, interval in JUNCTIONS.items():

            query = urlencode(dict(regions=interval, exact=1))
            jobs[f"{collection}/{label}"] = f"https://snaptron.cs.jhu.edu/{collection}/snaptron?{query}"
    with ThreadPoolExecutor(max_workers=6) as pool:
        receipts = dict(pool.map(get, jobs.items()))
    now = datetime.now(timezone.utc)
    path = ROOT / "results" / f"dpyd-controls-{now:%Y%m%dT%H%M%S%fZ}.json"
    with path.open("x", encoding="utf-8") as out:
        json.dump({"created_utc": now.isoformat(), "queries": receipts}, out, indent=2)
    print(path.name)
    for name, receipt in receipts.items():
        body = receipt.get("body", "")
        if name.endswith(("/spliceai", "/pangolin")) and body:
            data = json.loads(body)
            mane = [x for x in data.get("scores", []) if x.get("t_id") == "ENST00000370192.8"]
            fields = ("DS_AG", "DS_AL", "DS_DG", "DS_DL", "DP_AG", "DP_AL", "DP_DG", "DP_DL",
                      "DS_SG", "DS_SL", "DP_SG", "DP_SL")
            details = [{k: x[k] for k in fields if k in x} for x in mane]
            print(name, receipt["status"], details or data.get("error") or list(data))
        else:
            print(name, receipt.get("status"), body[:300] if "/" in name else len(body))


if __name__ == "__main__":
    main()
