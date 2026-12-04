# External Linux runbook

Run from the repository root or the root of the unpacked Stage 2 package. Keep all raw inputs, donor mappings, BAMs, fingerprints and per-run counts under an ignored local directory or private scratch storage. Use a host with space for the 164,090,189,473 bytes of ENA compressed inputs plus the reference, STAR index, retained BAM files and temporary alignment copies. Verify storage with df before beginning. The runner retains inputs and intermediate BAMs. Install and record the versions of Python, curl, bcftools, samtools and STAR. Use the same STAR version and reference for both cohorts. The planned counting endpoints and filters are in docs/locked_analysis_plan.md.

## 1. Recreate the frozen inputs and selection

    mkdir -p local/stage2
    python scripts/stage2_fetch_inputs.py docs/stage2/sources.json local/stage2
    python scripts/stage2_resolve_donors.py local/stage2 --phase3 local/stage2 \
      --private-out local/stage2/private --aggregate local/stage2/donor_flow.json

Compare donor_flow.json to docs/stage2/donor_flow.json. If the manufacturer or source updated a manifest and the frozen selection differs, stop and reconcile source version before measuring outcomes. The two small phased slices are intentionally the only genotype data for selection. They cannot be used for a genome-wide fingerprint.

## 2. Obtain GRCh38 and align the full paired RNA libraries

Use the GENCODE v38 primary assembly FASTA and matching annotation. Save source URLs, hashes and the STAR version with the generated index.

    mkdir -p local/stage2/ref/star
    cd local/stage2/ref
    curl -fLO https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/GRCh38.primary_assembly.genome.fa.gz
    curl -fLO https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.primary_assembly.annotation.gtf.gz
    sha256sum *.gz > reference.sha256
    gzip -dc GRCh38.primary_assembly.genome.fa.gz > GRCh38.fa
    gzip -dc gencode.v38.primary_assembly.annotation.gtf.gz > gencode.v38.gtf
    samtools faidx GRCh38.fa
    STAR --runThreadN 8 --runMode genomeGenerate --genomeDir star \
      --genomeFastaFiles GRCh38.fa --sjdbGTFfile gencode.v38.gtf --sjdbOverhang 100
    cd ../../..
    python scripts/stage2_realign_runs.py \
      --manifest local/stage2/private/runs.tsv \
      --star-index local/stage2/ref/star --scratch local/stage2/rna --threads 8 \
      | tee local/stage2/realignment.log

Enable Bash pipeline failure propagation (set -o pipefail) before this step. The runner logs failed accessions and exits unsuccessfully if any selected library fails. For a single retry use --run with the accession from the private manifest and a fresh scratch location if the original run directory is incomplete. Each completed run has a marked, indexed BAM and FASTQ byte checks. Establish each library's strand protocol independently of target read counts. Explicitly preserve unknown protocols. A verified reverse-stranded first mate uses first_reverse. Site-specific ambiguity remains unresolved when the reference motif is noncanonical and no usable strand evidence exists.

## 3. Count exact junctions and verify identity

For each manifest row, substitute its private run ID and event. Place outputs under a private directory. Only run against a completed alignment. In the absence of verified protocol evidence use unresolved.

    python scripts/stage2_verify_bam.py \
      --bam local/stage2/rna/RUN/marked.bam --reference local/stage2/ref/GRCh38.fa \
      --event rs3918290 --protocol unresolved --out local/stage2/rna/RUN/rs3918290.json

For a manifest row for rs75017182, set the event and output name accordingly. The command checks the GRCh38 dictionary, exact one-based introns, MAPQ ≥20, at least eight contiguous aligned bases on both sides, read flags, NH, and strand evidence. It reports reads, fragment counts and unresolved strand. Pool resolved run counts within each donor. Treat missing runs and unresolved candidate junction evidence as unresolved before interpreting zeros. At least one qualifying count at each rs75017182 boundary is needed for full event support. A one-boundary signal is partial. A no-skip zero is interpretable only under the locked coverage rule. Save aggregate results, a donor flow and the exact counts and coordinate panels locally before deciding what can be released.

Use a documented GRCh38 Picard haplotype map and a compatible genome-wide DNA VCF or DNA alignment for the donor. The BAM reader above verifies read evidence, while fingerprinting checks molecular identity. With genuine matching sample IDs in the RNA BAM read groups and the DNA VCF, run:

    java -jar picard.jar CrosscheckFingerprints INPUT=RNA_WITH_VERIFIED_READ_GROUPS.bam \
      SECOND_INPUT=GENOME_WIDE_DNA.vcf.gz HAPLOTYPE_MAP=GRCh38.haplotype_database.txt \
      OUTPUT=private.fingerprint.tsv

Retain the sample IDs, tool version, default thresholds, informative evidence and match result privately. If inputs cannot be reconciled, keep molecular identity UNVERIFIED. Record the zero-skip case's DPYD expression from the published Geuvadis expression file only after complete retrieval and a verified donor and gene-row join. Record the source and unit. Use the unphased high-coverage per-sample VCF for AD, DP and GQ if it can be retrieved. Only assess RNA allelic imbalance at an informative expressed marker with the necessary coverage and phase.

References: [GENCODE v38](https://www.gencodegenes.org/human/release_38.html), [MAGE alignment methods](https://www.nature.com/articles/s41586-024-07708-2), [Picard CrosscheckFingerprints](https://gatk.broadinstitute.org/hc/en-us/articles/360036364232-CrosscheckFingerprints-Picard).


## Additional checks for the zero-skip donor

Use the URL labeled genotype_qc in sources.json. The unphased file is large, so query the exact site and one donor using the indexed remote file. Keep the substituted donor ID in your private environment.

    QC_URL=$(python -c 'import json; print(json.load(open("docs/stage2/sources.json"))["genotype_qc"])')
    bcftools view -r chr1:97450058-97450058 -s "$DONOR" -Ov "$QC_URL" > local/stage2/private/zero_dna.vcf
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%AD\t%DP\t%GQ]\n' local/stage2/private/zero_dna.vcf

Inspect the exact REF/ALT, PASS status and per-sample fields. A header-only result stays unresolved. Download the complete expression file labeled geuvadis_expression in sources.json, verify its MD5 against the original processed-data manifest, then confirm the DPYD gene ID row and the exact donor column before reporting RPKM. Both tasks are separate from counting junction reads.
