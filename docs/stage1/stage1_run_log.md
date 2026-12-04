# Stage 1 run and access log

All events below took place on 5 December 2026 IST. The locked-plan commit was created before the literature searches. Search IDs, exact query strings or targets, URLs and database counts are in search_log.tsv. The search scope did not include reanalysis of study outcomes.

| Attempt | Outcome |
| --- | --- |
| PubMed ESearch and Europe PMC REST | PubMed returned results for all four request IDs. Europe PMC initially exceeded tool response timing for several calls, but valid JSON responses were retained. The alternate rsID query endpoint was also reachable. |
| Native bioRxiv search | HTTP 403. Site-filtered web discovery and Europe PMC preprint results were used with limited coverage. |
| Main papers and Europe PMC full-text XML | Zhang, Snaptron and the MAGE author manuscript were obtained through XML. Rivas and the GTEx atlas had accessible main text via the author or publisher. The Europe PMC full-text XML routes for Rivas, Monlong and GTEx returned errors. |
| Rivas supplement | Publisher full article via curl and publisher supplement returned 403. Author-hosted article PDF returned 200. Oxford resource returned 403. The NCBI OA route returned 404 and Europe PMC supplemental API reported non-open access. Exact overlap UNVERIFIED. |
| Zhang supplements | Full-text XML attachment manifest retrieved. Europe PMC ZIP timed out, direct file and alternate publisher route returned 404. Exact overlap UNVERIFIED. |
| E-GEUV-1 QTL files | Manifest retrieved. Initial full EUR373 download was incomplete, initial YRI89 attempt could not connect and one retry timed out. YRI89 was subsequently retrieved in full. EUR373 was recovered with byte ranges after another timeout and a short tail retry. MD5 of the final files matched EBI's published values. |
| Monlong supplementary figures | Publisher PDF returned 200, text extraction succeeded and the literal search found no DPYD or target marker. Full per-variant outputs remain UNVERIFIED. |
| GTEx Portal public sQTL lookups | Both requests returned HTTP 200 and an empty data array. Full atlas and nominal all-pairs coverage remain UNVERIFIED. |
| Shiraishi supplementary files | Supplementary Data 1–4 retrieved. Exact allele was verified in Data 3 and 4. The other opened tables provided no exact allele row with the same schema. |
| Audit script | First pass stopped on a truncated EUR gzip. Handling was updated to record incomplete input as UNVERIFIED. An intermediate runtime lookup failed. Final run using verified full public files completed; supplement_audit.txt records counts and SHA-256 signatures. |
| Molecular and statistical analyses | No new donor analysis, full-cohort RNA download, BAM processing, fraction calculation or hypothesis test was run. |

Historical analysis code and the baseline figure remain available at commit 1825ec7.
