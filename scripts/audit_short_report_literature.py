"""Read downloaded Stage 1 literature tables. No RNA or genotype analysis."""
import argparse
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path

MARKERS = re.compile(r"(?i)\b(?:rs3918290|97450058|97915614|DPYD|ENSG00000188641|97382462|97515725)\b")


def report(root):
    for name in ("pubmed-allele", "pubmed-cohort", "pubmed-junction", "pubmed-methods",
                 "epmc-allele", "epmc-cohort", "epmc-junction", "epmc-methods", "epmc-targeted",
                 "epmc-variant-pair", "epmc-biorxiv", "gtv8", "gtv11"):
        path = root / (name + ".raw")
        try:
            data = json.loads(path.read_bytes())
            if "esearchresult" in data:
                count = int(data["esearchresult"]["count"])
            elif "hitCount" in data:
                count = data["hitCount"]
            else:
                count = data["paging_info"]["totalNumberOfItems"]
            print(name, count, hashlib.sha256(path.read_bytes()).hexdigest())
        except (OSError, ValueError, KeyError) as error:
            print(name, "UNVERIFIED", error)
    for name in ("eur", "yri"):
        path = root / (name + ".raw")
        try:
            with gzip.open(path, "rt", encoding="utf-8") as stream:
                header = next(stream).rstrip()
                rows = matches = 0
                for line in stream:
                    rows += 1
                    if MARKERS.search(line):
                        matches += 1
                        print(name, "marker", line.rstrip())
            print(name, "header", header, "rows", rows, "marker_matches", matches,
                  hashlib.sha256(path.read_bytes()).hexdigest())
        except (OSError, EOFError, ValueError, StopIteration) as error:
            print(name, "UNVERIFIED", error)
    for name in ("ir5", "ir6", "ir7"):
        path = root / (name + ".raw")
        try:
            with path.open(encoding="utf-8-sig", newline="") as stream:
                reader = csv.DictReader(stream, delimiter="\t")
                if not {"CHROM", "POS", "REF", "ALT", "Detected_Count"} <= set(reader.fieldnames or ()):
                    raise ValueError("Unexpected supplement schema")
                for row in reader:
                    if (row["CHROM"], row["POS"], row["REF"], row["ALT"]) == ("chr1", "97450058", "C", "T"):
                        print(name, "exact allele", json.dumps(row))
            print(name, "source SHA256", hashlib.sha256(path.read_bytes()).hexdigest())
        except (OSError, ValueError) as error:
            print(name, "UNVERIFIED", error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("download_directory", type=Path)
    report(parser.parse_args().download_directory)
