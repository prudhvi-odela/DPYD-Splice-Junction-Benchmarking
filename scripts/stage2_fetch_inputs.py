"""Download Stage 2 metadata and exact VCF slices, storing them privately."""
import argparse
import json
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile

FILES = {"mage": "mage.raw", "geuvadis": "geuvadis.raw", "transcript": "transcript.raw",
         "reference_segment": "reference_segment.json", "archive_manifest": "geu_manifest.raw",
         "phase3_rs3918290": "rs3918290-ensembl.json", "phase3_rs75017182": "rs75017182.raw",
         "vcf2020": "vcf2020.vcf", "vcf2022": "vcf2022.vcf"}
SITES = "chr1:97450058-97450058,chr1:97579893-97579893"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sources", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    urls = json.loads(args.sources.read_text(encoding="utf-8-sig"))
    args.out.mkdir(parents=True, exist_ok=True)
    work = args.out.resolve()
    for key, name in FILES.items():
        dest = work / name
        if dest.exists():
            print("CACHED", name)
            continue
        with NamedTemporaryFile(dir=work, delete=False) as stream:
            pending = Path(stream.name)
        try:
            command = (["bcftools", "view", "-r", SITES, "-Ov", "-o", str(pending), urls[key]]
                       if key.startswith("vcf")
                       else ["curl", "--fail", "--location", "--retry", "2", "--max-time", "90",
                             "--output", str(pending), urls[key]])
            subprocess.run(command, cwd=work, check=True, timeout=150)
            if not pending.stat().st_size:
                raise ValueError(f"Empty download: {name}")
            pending.replace(dest)
            print("DOWNLOADED", name)
        finally:
            pending.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
