# Candidate A genome QC protocol

## Scope and separation from the experiment

This is a technical assembly-QC and taxonomic-evidence workflow for the
provisional Candidate A accession manifest:
*Escherichia coli*–ciprofloxacin, raw `resistance_phenotype` on the exact,
trimmed, lowercase CLSI-labeled selection. The pipeline reads the canonical
4,093-row assembly manifest in its existing order. It does not edit labels,
join or reinterpret AST records, resolve repeated isolate metadata, deduplicate
isolates, create lineages, or train prediction models.

The accession-to-BioSample mapping columns in the canonical manifest are copied
to the QC master table as provenance. They are never used as proof that an
assembly is the physical isolate tested by AST.

## Input and retrieval gates

`scripts/08_genome_qc_preflight.py` discovers `*.fasta.gz` below the supplied
Drive FASTA root, and reads Batch 1 checksums plus the resumable retrieval
runner's per-accession status/attempt records. It emits one
`input_integrity.csv` row for each expected accession, in original order.
Missing, retrieval-failed, malformed, duplicate-file, unverified, and
checksum-verified inputs remain distinct. Duplicate files are not arbitrarily
selected. A FASTA can enter QUAST/CheckM2/FastANI only after a successful
retrieval record, valid gzip, valid nonempty FASTA parsing, and a match to the
independently recorded uncompressed FASTA SHA-256. If the observed compressed
size or SHA-256 differs from its inventory but the decompressed sequence hash
matches, the row is explicitly `compressed_mismatch_sequence_verified`; the
expected/observed compressed metadata and both sequence hashes remain in
`input_integrity.csv`. Exact compressed and sequence matches are
`integrity_verified`. A sequence-hash mismatch, corrupt gzip, or FASTA parse
failure remains invalid. A missing sequence checksum, incomplete compressed
inventory, or failed/missing retrieval record does not qualify as verified.

The `retrieval_complete_and_reconciled` gate accepts either of the two
sequence-verified input statuses, but independently still requires 4,093
successful retrieval records, 4,093 discovered files, no duplicate/unlisted
inputs or logs, and resolved retrieval accounting. Matching sequence hashes
alone never clears this gate.

The attached retrieval-evidence archive has been reconciled against the
canonical 4,093-accession manifest. All 4,093 accession rows are unique and
in canonical order: 25 Batch 1 results plus 4,068 remaining status rows, all
recorded `retrieved`, with zero logged failures or unverified accessions.
There are 41 remaining chunks (40 of 100 and one of 68). All 4,068 remaining
endpoint-attempt records show HTTP 200, outcome `retrieved`, and retry number
1. One final status row is `recovered_existing_file` and has no new HTTP or
payload checksum field; its earlier successful HTTP 200 attempt has matching
FASTA SHA-256, while the final row records retained size/hash and FASTA
SHA-256.

The reported byte difference is accounted for by distinct counters, not
silently adjusted. The bulk manifest totals 6,295,857,639 bytes from
remaining-accession endpoint-attempt rows only. Remaining final status rows
sum to 6,294,319,931; the 1,537,708-byte difference is the recovered
accession's earlier successful attempt, omitted from its final status
downloaded-bytes value of zero. Batch 1 contributes 37,810,774 bytes to both
its final results and its endpoint attempts. The combined final accession
rows therefore sum to 6,332,130,705, so manifest minus accession rows equals
1,537,708 - 37,810,774 = -36,273,066 bytes. The exact source totals and
reconciliation are preserved in
`results/candidate_a_retrieval/retrieval_evidence_summary.json`; preflight
records both counters and accepts this documented accounting when the source
logs satisfy those equations.

The archive contains retrieval logs and manifests but no retained FASTA
payloads, so none of its logged retained-file checksums, sizes, gzip streams,
or sequences could be independently verified here. Subsequent Colab evidence
reports all 25 Batch 1 observed compressed sizes are one byte larger than the
accepted inventory and all 25 decompressed FASTA SHA-256 values match the
independently recorded sequence hashes (0/25 mismatches). The updated
preflight emits `compressed_mismatch_sequence_verified` with both expected
and observed compressed metadata and sequence hashes for such rows; the
reported Colab result must be reproduced with this version of the script.
It also contains a second Batch 1 evidence set that differs from the accepted
committed baseline: every attached compressed size is one byte larger, all 25
compressed-file and compressed response-payload SHA-256 values differ, but all
25 recorded uncompressed FASTA SHA-256 values, response byte counts, outcomes,
and HTTP statuses match.
The accepted committed Batch 1 files and baseline evidence are not replaced.
Retrieval logs do not establish genome QC, taxonomy, AST-genome linkage,
isolate identity, deduplication, or lineage validity.

## Per-accession measurements

### Input integrity and basic FASTA metrics

The preflight calculates compressed file bytes and SHA-256 and records their
comparisons to the expected inventory values; it independently verifies the
decompressed FASTA SHA-256 against its retrieval record, decodes gzip without
repair, and parses ASCII FASTA. It records expected and observed FASTA hashes,
decompressed bytes, contigs, total bases, GC over canonical A/C/G/T bases,
N50, and L50. Empty
headers/sequences, sequence-before-header, unsupported characters, malformed
gzip, missing files, duplicate filenames, and uncompressed sequence-hash
mismatches are logged as input errors. A compressed checksum or size
difference alone is not treated as sequence corruption when the independent
sequence hash matches; it remains explicit as a separate status. Original
files are read-only inputs.

### QUAST

QUAST is run per resumable chunk on temporary uncompressed FASTA copies with
threads set by the run command and HTML/plot generation disabled. The tabular
report is preserved. Total length, contigs, N50, L50, GC%, and largest contig
are parsed into accession-specific outputs. QUAST assembly metrics do not
estimate completeness or contamination.

### CheckM2

CheckM2 runs once per chunk against the supplied, cached CheckM2 DIAMOND
database. Completeness and contamination are retained per accession with
tool version, database path, byte size, optional user-supplied database
version/checksum metadata, command parameters, and missing/error status.
CheckM2 is a prediction tool originally designed for genome bins and can be
applied to isolate genomes; its estimates do not establish strain identity or
AST linkage.

### Taxonomy

FastANI compares each chunk to a researcher-supplied, checksum-verified
reference panel. The panel manifest includes reference ID/accession, species,
source, version, SHA-256, and file path; it must contain *E. coli* and at least
one non-*E. coli* comparator. ANI and query-fragment alignment fraction are
preserved along with the best reference. Proposed values are defaults only;
the reference panel's composition and provenance must be reviewed.

`scripts/10_prepare_taxonomy_references.py` acquires only versioned RefSeq
assemblies listed in a researcher-curated panel CSV, verifies the accession
and organism against NCBI Datasets assembly reports, validates each FASTA, and
records SHA-256 and source metadata. Reference files belong outside Git under
the Drive project root. The planned panel has multiple diverse *E. coli*
strains, close non-*E. coli* relatives, and broader comparators. Shigella is
kept in a separate contextual role because its taxonomy/phylogeny is closely
intertwined with *E. coli*; it must not be interpreted as a simple
non-*E. coli* species negative. This finite panel samples named comparator
assemblies only: the nearest panel hit is not an exhaustive species
classification or independent confirmation of taxonomy.

No assembly accession is included as selected in the current repository:
NCBI host lookup was unavailable while this workflow was implemented.
Consequently no accession/species pair or genome checksum is asserted here.
The reference panel must remain unpopulated until the researcher can verify
the candidate assembly records in NCBI and run the preparation command in the
execution guide. This does not change the 95% ANI or 0.65 query-fragment
fraction operational defaults.

An ANI hit is labeled `taxonomy_confirmed_candidate`, not a final taxonomic
determination. Missing/no-hit/weak-alignment results remain
`taxonomy_unresolved`; a strong best hit to a non-*E. coli* comparator is
`taxonomy_mismatch_candidate`. GTDB-Tk is detected when installed but is not a
required stage because its release-specific taxonomy database has additional
storage and setup costs not established for this Colab Drive. A validated
GTDB-Tk deployment can be added as a separately reviewed taxonomic method.

## Operational classification

The JSON threshold configuration is explicitly marked
`proposed_operational_candidates_not_researcher_approved`. Defaults are:

- completeness candidate pass: at least 95%;
- contamination candidate pass: at most 5%;
- clear technical-quality failure zone: completeness below 90% or
  contamination above 10%;
- no default assembly-size or contig-count exclusion;
- taxonomy candidate: ANI at least 95% and query-fragment fraction at least
  0.65 against the selected reference panel.

These are not final study inclusion rules. Completeness/contamination bands
between clear failure and candidate-pass values are `qc_uncertain`. Missing
tool outputs are `tool_execution_fail`; failed input integrity is
`input_integrity_fail`. `qc_pass_candidate`, `qc_fail`, and `qc_uncertain` are
operational labels only. The taxonomy result is a separate field and cannot be
inferred from a QC classification.

The output includes a sensitivity grid over completeness minima 90/95/98% and
contamination maxima 2/5/10%, using the denominator of CheckM2-completed rows.
Final QC thresholds require explicit researcher approval before they become
analysis inclusion criteria.

## Scientific boundary

Technical integrity, QUAST metrics, CheckM2 scores, and FastANI similarity do
not validate AST-genome linkage, physical-isolate identity, deduplication,
phenotype validity, or lineage independence. This QC stage does not proceed to
linkage, deduplication, lineage analysis, or prediction experiments.
