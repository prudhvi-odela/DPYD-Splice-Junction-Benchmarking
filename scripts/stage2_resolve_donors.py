"""Resolve public DPYD genotypes and RNA metadata. Keep private output out of Git."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re

TARGETS = {"rs3918290": (97450058, "C", "T"), "rs75017182": (97579893, "G", "C")}
OBSOLETE = {"SRR19762530", "SRR19762653"}
CORRECTED = {"SRR37907959": "HG00237", "SRR37907958": "NA11919"}
CANONICAL = {(97450224, 97515725), (97382462, 97450058), (97573971, 97593217)}


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def vcf_calls(path, accepted_filters=("PASS",)):
    samples = None
    hits = {}
    with path.open(encoding="utf-8") as f:
        for line in f:
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
            if line.startswith("#"):
                continue
            cols = line.rstrip().split("\t")
            chromosome, pos, _, ref, alternates, _, filt, _, fmt = cols[:9]
            for event, (site, expected_ref, expected_alt) in TARGETS.items():
                alts = alternates.split(",")
                if chromosome != "chr1" or (int(pos), ref) != (site, expected_ref) or expected_alt not in alts:
                    continue
                if filt not in accepted_filters or not samples or event in hits or len(samples) != len(cols[9:]):
                    raise ValueError("Ambiguous or non-PASS exact VCF record")
                gt_index = fmt.split(":").index("GT")
                alt_index = str(1 + alts.index(expected_alt))
                calls = {}
                for donor, genotype in zip(samples, cols[9:]):
                    gt = re.split(r"[/|]", genotype.split(":")[gt_index])
                    calls[donor] = ("ref" if gt == ["0","0"] else
                                    f"alt_{gt.count(alt_index)}" if len(gt) == 2 and
                                    alt_index in gt and set(gt) <= {"0", alt_index}
                                    else "missing_or_other")
                hits[event] = calls
    if set(hits) != set(TARGETS):
        raise ValueError(f"Missing verified exact records: {set(TARGETS) - hits.keys()}")
    return hits


def verify_transcript(path):
    tx = json.loads(path.read_bytes())
    required = ("ENST00000370192", "GRCh38", "1", -1)
    if tuple(tx[k] for k in ("id", "assembly_name", "seq_region_name", "strand")) != required:
        raise ValueError("Wrong Ensembl reference transcript")
    exons = sorted((r["start"], r["end"]) for r in tx["Exon"])
    introns = {(left[1]+1, right[0]-1) for left, right in zip(exons, exons[1:])}
    if not CANONICAL <= introns:
        raise ValueError(f"Locked canonical intervals discordant: {CANONICAL - introns}")
    skip = any((a[1]+1,c[0]-1) == (97382462, 97515725) for a, _, c in zip(exons, exons[1:], exons[2:]))
    if not skip:
        raise ValueError("Skip interval fails transcript boundary audit")
    if not (97573971 < 97579893 < 97579938 < 97593217):
        raise ValueError("Pseudoexon intervals fail canonical flank check")
    return f"{tx['id']}.{tx['version']}"


def group_runs(entries, cohort):
    by_donor = defaultdict(list)
    run_owner = {}
    for row in entries:
        run = row["run_accession"]
        if cohort == "MAGE" and run in OBSOLETE:
            continue
        donor = row["sample_alias"].removeprefix("GEUV:")
        title = row["sample_title"].split(",")
        if not donor or title[0] != donor or run in run_owner:
            raise ValueError("RNA donor and run metadata conflict")
        run_owner[run] = donor
        row["population"] = title[1] if cohort == "MAGE" else ""
        batch = re.fullmatch(re.escape(donor) + r"_batch(\d+)_rep\d+", row["library_name"])
        row["batch"] = batch[1] if batch else ""
        by_donor[donor].append(row)
    if cohort == "MAGE":
        for run, donor in CORRECTED.items():
            if run_owner.get(run) != donor:
                raise ValueError(f"Corrected manifest run unresolved: {run}")
    return {d: sorted(rs, key=lambda r: r["run_accession"]) for d, rs in by_donor.items()}


def marker_carriers(path, alt):
    variant = json.loads(path.read_bytes())
    return {r["sample"].split(":")[-1] for r in variant["genotypes"]
            if r["sample"].startswith("1000GENOMES:phase_3:")
            and alt in re.split(r"[/|]", r["genotype"])}


def match(event, calls, mage):
    carriers = sorted(d for d in mage if calls.get(d, "").startswith("alt_"))
    controls = {d for d in mage if calls.get(d) == "ref"}
    assignments = []
    for donor in carriers:
        anchor = mage[donor][0]
        pop, batch = anchor["population"], anchor["batch"]
        if not pop or any(r["population"] != pop for r in mage[donor]):
            raise ValueError("Missing or incompatible carrier population metadata")
        def rank(d):
            match_batch = bool(batch) and mage[d][0]["batch"] == batch
            digest = hashlib.sha256(f"{event}:{donor}:{d}".encode()).hexdigest()
            return not match_batch, digest
        available = [d for d in controls if mage[d][0]["population"] == pop]
        chosen = sorted(available, key=rank)[:5]
        assignments.append((donor, "carrier", ""))
        for control in chosen:
            assignments.append((control, "noncarrier", "population_fallback" if rank(control)[0] else "same_batch"))
        controls.difference_update(chosen)
    return carriers, assignments


def write_tsv(path, data):
    if not data:
        raise ValueError("Private manifest is empty")
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("--phase3", type=Path, required=True)
    p.add_argument("--private-out", type=Path, required=True)
    p.add_argument("--aggregate", type=Path, required=True)
    args = p.parse_args()
    tx = verify_transcript(args.inputs / "transcript.raw")
    mage = group_runs(rows(args.inputs / "mage.raw"), "MAGE")
    geu = group_runs(rows(args.inputs / "geuvadis.raw"), "Geuvadis")
    unique_mage = {d: rs for d, rs in mage.items() if d not in geu}
    phase3 = {event: marker_carriers(args.phase3 / file, TARGETS[event][2])
              for event, file in (("rs3918290", "rs3918290-ensembl.json"), ("rs75017182", "rs75017182.raw"))}
    calls = vcf_calls(args.inputs / "vcf2020.vcf")
    extra = args.inputs / "vcf2022.vcf"
    crosscheck = vcf_calls(extra, ("PASS", ".")) if extra.exists() and extra.stat().st_size else {}
    private, counts, chosen_controls = [], {}, {}
    for event, genotypes in calls.items():
        carriers, selected = match(event, genotypes, unique_mage)
        phased = phase3[event] & set(unique_mage)
        chosen_controls[event] = {d for d, role, _ in selected if role == "noncarrier"}
        statuses = Counter(role for _, role, _ in selected)
        counts[event] = dict(
            prior_phase3_candidates=len(phased), confirmed_prior=len(phased & set(carriers)),
            prior_not_confirmed=len(phased - set(carriers)), newly_eligible=len(set(carriers) - phased),
            selected=dict(statuses),
            carrier_zygosity=dict(Counter(genotypes[d] for d in carriers)),
            control_matches=dict(Counter(category for _, role, category in selected if role == "noncarrier")),
            genotype_missing_or_other=sum(genotypes.get(d, "missing_or_other") == "missing_or_other" for d in unique_mage),
            replicate_release_disagreements=sum(genotypes.get(d) != crosscheck[event].get(d) for d in unique_mage)
            if crosscheck else None,
        )
        for d, role, reason in selected:
            for row in unique_mage[d]:
                private.append(dict(cohort="MAGE", event=event, donor=d, role=role,
                                    match=reason, genotype=genotypes[d], **row))
    geu_carriers = sorted(phase3["rs3918290"] & set(geu))
    for donor in geu_carriers:
        for row in geu[donor]:
            private.append(dict(cohort="Geuvadis", event="rs3918290", donor=donor, role="carrier",
                                match="", genotype=calls["rs3918290"].get(donor, "missing_or_other"), **row))
    args.private_out.mkdir(parents=True, exist_ok=True)
    write_tsv(args.private_out / "runs.tsv", private)
    cohorts = dict(mage_donors=len(mage), geuvadis_donors=len(geu),
                   mage_only_donors=len(unique_mage), geuvadis_phase3_carriers=len(geu_carriers),
                   geuvadis_carriers_confirmed_30x=sum(calls["rs3918290"].get(d) == "alt_1" for d in geu_carriers),
                   geuvadis_carrier_runs=sum(len(geu[d]) for d in geu_carriers))
    overlap = len(set.intersection(*chosen_controls.values()))
    args.aggregate.write_text(json.dumps(dict(transcript=tx, cohorts=cohorts, events=counts,
                                             controls_shared_between_events=overlap), indent=2) + "\n")
    print(args.aggregate.read_text())


if __name__ == "__main__":
    main()
