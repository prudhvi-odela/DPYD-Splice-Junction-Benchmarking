# DPYD carrier discovery — metadata checkpoint

5 December 2026 (IST). Prespecified work is in plan.md. This screen joins archived high-coverage IGSR exact DNA calls to public RNA metadata and excludes all identifiers in the frozen Geuvadis and corrected MAGE inventories. No RNA data or junction counts were retrieved.

## New rs3918290 candidates

| Study | Cohort metadata | Outside both baseline cohorts | RNA access and priority |
| --- | --- | --- | --- |
| PRJNA357867 / GSE92521 | 165 distinct donor IDs, 337 RNA-run rows. Public GEO confirms the carrier sample is an EBV-immortalized lymphoblastoid cell line. | 1 carrier with concordant exact genotype. Two runs from the same experiment and BioSample count as one donor. | Both runs appear in the recount3 SRP095272 project metadata (HTTP 200, 2,435 bytes). This establishes index membership; DPYD junction availability and local coverage are UNVERIFIED. ENA had zero submitted analysis rows. The two archived compressed FASTQs total 2,957,064,062 bytes. Highest-priority lightweight follow-up. |
| PRJNA1108327 / SRP505966 | 659 distinct donor IDs among 659 Illumina RNA runs. ENA names this as an African ancestry 1000 Genomes lymphoblastoid-cell study. | 1 carrier with concordant exact genotype and one RNA run. | The checked recount3 metadata path returned HTTP 404 and ENA had zero analysis rows. The paired compressed FASTQs total 4,175,761,668 bytes. No indexed alignment route was found. |

Sources: [Parent-of-origin study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92521) · [23andMe/NYGC LCL RNA project](https://www.ebi.ac.uk/ena/browser/view/PRJNA1108327) · [recount3 release documentation](https://rna.recount.bio/docs/raw-files.html).

Both carriers are distinct by donor ID and outside both baseline cohort manifests. Relatedness, molecular genotype-to-library identity, site-level DNA depth/quality and exact junction coverage were not established here. Their RNA results are unmeasured. One additional HapB3 carrier was linked in PRJNA1108327 outside both cohorts. It is a separate allele-specific candidate and does not enter the rs3918290 total.

## Denominators and checks

The seven listings covered 1,053 distinct IDs after deduplication, of which 1,038 had concordant eligible calls at rs3918290. Two carried the allele and 1,036 were reference homozygotes. Fifteen were unresolved and do not count as noncarriers. These are metadata and DNA totals, not a selected matched-control panel. No rs3918290 carrier appeared in the checked Réal ONT, HPRC Kinnex, AFGR or PODER subsets. AFGR's direct ENCODE join required concordance between the ontology term and donor alias; the separate published RNA subset supplied 430 matched IDs. For PODER, 22 of 45 lines supplied a usable HapMap DNA ID. The other 23 remain outside the join.

The full frozen IGSR callsets contain 16 concordant rs3918290 carriers, including four Geuvadis donors, two MAGE-only donors and ten outside both. A carrier-first ENA exact alias/title search for the ten returned three rows in two studies, all verified by full project metadata; no additional link was established for the other eight. That exact-field query does not cover renamed samples or controlled sources. The initial local lookup failed before sending a request due to a missing import, then the retry returned HTTP 200 (251 bytes). The private query URL contains donor IDs and remains in the workspace. The PODER concept-record file attempts returned 404 before the versioned file returned 200. The AFGR PMC attachment returned HTML rather than ZIP. The metadata access log preserves these attempts and records hashes.

## Decision

Two additional same-cell-type carriers warrant a targeted follow-up. Start with the two recount3-linked runs from one donor once an RNA checkpoint is approved. Check exact skip and canonical junction availability and prespecify processing and comparators before interpreting outcomes. Keep this source separate from the frozen Geuvadis historical analysis. The second project needs an aligned-data route or later resource approval. These screened resources do not produce a 30–50-carrier validation set. A substantially larger genotype-linked cohort beyond the frozen IGSR panel would be needed for that target. Neither the manuscript nor previous results was revised.
