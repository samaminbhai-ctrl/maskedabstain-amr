# Data

## Primary source: EMBL-EBI AMR Portal  (verified from the portal's own documentation, 22 Dec 2026)
- Views as Apache parquet under `https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases/<release>/`
  (`phenotype.parquet`, `genotype.parquet`, `phenotype_genotype_merged.parquet`); latest release shown: 2026-07.
- Per-assembly AMRFinderPlus TSV and GFF annotation under `.../amr_portal/genomes/` (indexed by assembly accession).
- Merge key in the merged view: `BioSample_ID` + `assembly_ID` + `antibiotic_ontology`.
- Useful columns: `species`, `antibiotic_name`, `resistance_phenotype`, `ast_standard`, `laboratory_typing_method`,
  `measurement`/`measurement_sign` (MIC), `collection_year`, `country`, `geographical_region`, `AMR_associated_publications`,
  `isolation_source_category`.
- Licence: CC-BY 4.0 (stated in the CABBAGE paper, PMC13501133, which describes the compiled database behind the portal).
- Scale (from that paper): >170,000 sequenced isolates, >1.7 million genome–phenotype pairs across WHO priority pathogens.
  Counts for the two provisional pairs were inspected in the checksum-matched 2026-07 phenotype file; see
  `PAIR_FEASIBILITY_REPORT.md` and the reproducible outputs under `results/stage2_pair_inspection_2026-07/`.

## Known risks (check before modelling)
1. **Pooled sources** – phenotypes come from many studies/labs; labels differ by method, standard (CLSI/EUCAST) and breakpoint
   version. Report per-`ast_standard`; do not mix silently. Keep `AMR_associated_publications` as a study ID for blocked checks.
2. **Genotype = AMRFinderPlus presence/absence**, which carries almost no lineage information. A lineage distance therefore
   needs the genomes themselves (Mash on assemblies) or MLST – gene-content Jaccard over AMR genes alone is a weak proxy.
3. **Assemblies**: the portal's genome folders hold GFF + AMRFinderPlus TSV; whether the GFF embeds sequence is UNVERIFIED.
   Fallback: fetch FASTA by `assembly_ID` (GCA_...) from NCBI/ENA.
4. **Geography/time**: `country` and `collection_year` are nullable; pair-level missingness and source concentration were inspected,
   but updated-label view-specific geography/publication distributions remain incomplete.
5. **Class balance**: pair/view-specific counts are descriptive only; see the feasibility report. Assembly-listed counts are not
   verified usable genomes, and lineage counts remain unknown.

## Secondary / external sources (all UNVERIFIED for our use – check access, licence, phenotype method first)
- **BV-BRC** AMR phenotypes (documented at bv-brc.org/docs/data_protocols/antimicrobial_resistance.html) – overlaps heavily with
  the portal; use only to cross-check labels, not as an "independent" set.
- **NCBI Pathogen Detection AST** (Isolates Browser) – same overlap caveat.
- **Independent cohort** idea: a single-centre/national surveillance collection with its own lab (e.g. the Norwegian *E. coli*
  bloodstream collection, Gladstone et al., Lancet Microbe 2021, doi:10.1016/S2666-5247(21)00031-8). Whether its AST data and
  accessions are public and usable is UNVERIFIED.
- Until an independent cohort is confirmed, "external population" = **held-out country/region within the portal**.

## Update 2026-12-22
- Inspection uses `phenotype.parquet` with DISTINCT BioSample_ID (the merged view has one row per gene hit x phenotype).
- Country holdout = provisional geographic proxy only (D-002). Overlap with BV-BRC/NCBI sources used by published studies (e.g. Neupane 2026, PredKlebAMR) must be checked before calling any set external.
- At that date, the pair counts had not been established and no dataset was present. This historical note is superseded by the
  2026-12-26 update below.

## Update 2026-12-26
- The checksum-matched AMR Portal `2026-07` phenotype file was provided as an external workspace upload and analyzed without being
  copied or changed. Size: 8,666,443 bytes; SHA-256:
  `ee029e95d11985925ea31efecc18b0c1b7d02c06f01b177d8bf345454cd75d62`.
- The exact-filter pair inspection and the censored-MIC analysis completed. The source parquet is not included in the repository.
- Neither pair nor phenotype view was selected. QC, AST-genome linkage,
  lineage feasibility, and D-010 remain open.

## Update 2026-12-27
- The attached Candidate A retrieval-evidence archive reconciles 25 Batch 1
  plus 4,068 remaining accessions to the 4,093-row canonical manifest with
  zero duplicate, failed, or unverified accession rows. The
  `retrieval_evidence_summary.json` records the archive SHA-256, accession
  coverage, and the definitions that explain the two byte totals.
- The archive contains logs and checksums, not FASTA payloads. Consequently,
  the retained-file hashes/sizes have not been independently checked against
  actual Drive files; genome QC, taxonomic confirmation, AST-genome linkage,
  isolate identity/deduplication, and lineage validation remain open.
- The attached archive's second Batch 1 inventory differs from the accepted
  committed baseline for all 25 compressed files (one byte larger per file
  and different compressed/payload checksums, but matching logged
  uncompressed FASTA checksums). The committed baseline is preserved; resolve
  the Drive-file identity before marking any Batch 1 file integrity verified.
