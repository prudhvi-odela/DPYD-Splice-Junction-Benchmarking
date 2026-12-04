"""Prepare verified GRCh38 BAMs on an external Linux compute host."""
import argparse
import csv
from pathlib import Path
import re
import subprocess


def call(*args, stdout=None):
    subprocess.run([str(a) for a in args], check=True, stdout=stdout)


def build_run(row, root, star_index, threads):
    run = row["run_accession"]
    if not re.fullmatch(r"(?:ERR|SRR)\d+", run):
        raise ValueError("Unexpected ENA accession")
    directory = root / run
    directory.mkdir()
    urls = row["fastq_ftp"].split(";")
    sizes = [int(x) for x in row["fastq_bytes"].split(";")]
    if len(urls) != 2 or len(sizes) != 2 or any(
            not u.startswith("ftp.sra.ebi.ac.uk/") for u in urls):
        raise ValueError("Unexpected FASTQ metadata")
    reads = []
    for i, (url, size) in enumerate(zip(urls, sizes), 1):
        path = directory / f"reads_{i}.fq.gz"
        call("curl", "--fail", "--location", "--retry", 3, "--output", path, "https://" + url)
        if path.stat().st_size != size:
            raise ValueError(f"ENA byte count mismatch: {run} mate {i}")
        call("gzip", "-t", path)
        reads.append(path)
    with (directory / "fastq.sha256").open("w") as output:
        call("sha256sum", *reads, stdout=output)
    prefix = str(directory / "star_")
    call("STAR", "--runThreadN", threads, "--genomeDir", star_index, "--twopassMode", "Basic",
         "--readFilesIn", *reads, "--readFilesCommand", "zcat", "--outFileNamePrefix", prefix,
         "--outSAMtype", "BAM", "Unsorted", "--outSAMattributes", "NH", "HI", "AS", "nM",
         "--outSAMattrRGline", f"ID:{run}", "SM:" + row["donor"], f"LB:{run}", "PL:ILLUMINA")
    name_sorted = directory / "namesort.bam"
    fixed = directory / "fixmate.bam"
    sorted_bam = directory / "coordsort.bam"
    final = directory / "marked.bam"
    done = directory / "COMPLETE"
    call("samtools", "sort", "-@", threads, "-n", "-o", name_sorted, prefix+"Aligned.out.bam")
    call("samtools", "fixmate", "-m", name_sorted, fixed)
    call("samtools", "sort", "-@", threads, "-o", sorted_bam, fixed)
    call("samtools", "markdup", "-@", threads, sorted_bam, final)
    call("samtools", "quickcheck", "-v", final)
    call("samtools", "index", "-@", threads, final)
    done.touch()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", type=Path, required=True)
    p.add_argument("--star-index", type=Path, required=True)
    p.add_argument("--scratch", type=Path, required=True)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--run", help="Optional single accession from the locked manifest.")
    args = p.parse_args()
    args.scratch.mkdir(parents=True, exist_ok=True)
    index = args.star_index.resolve(strict=True)
    if not (index / "Genome").is_file():
        raise ValueError("STAR index missing Genome")
    with args.manifest.open(encoding="utf-8-sig", newline="") as f:
        rows = {r["run_accession"]: r for r in csv.DictReader(f, delimiter="\t")}
    if args.run:
        rows = {args.run: rows[args.run]}
    if not rows:
        raise ValueError("Empty run manifest")
    errors = []
    for run, row in sorted(rows.items()):
        directory = args.scratch / run
        if (directory / "COMPLETE").exists():
            print("CACHED", run, flush=True)
            continue
        try:
            build_run(row, args.scratch.resolve(), index, args.threads)
            print("COMPLETE", run, flush=True)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            print("UNVERIFIED", run, str(error), flush=True)
            errors.append(run)
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
