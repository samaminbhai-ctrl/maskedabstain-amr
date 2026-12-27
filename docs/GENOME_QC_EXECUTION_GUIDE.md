# Candidate A genome QC execution guide

## Current evidence and gate

The attached retrieval-evidence archive has been reconciled against the
canonical 4,093-accession manifest: 25 Batch 1 plus 4,068 remaining accessions
are recorded retrieved, with no missing, failed, unverified, or duplicate
accession rows. Its detailed machine-readable summary is
`results/candidate_a_retrieval/retrieval_evidence_summary.json`. The archive
contains no FASTA payloads. Therefore its logged retained-file sizes and
checksums could not be rehashed from the archive itself.

The archive's Batch 1 records are not byte-identical to the accepted committed
baseline. All 25 attached compressed files are logged as one byte larger
(38,921,362 bytes total vs 38,921,337 committed), with different compressed
checksums. Follow-up Colab evidence reports all 25 observed compressed sizes
are one byte above the accepted inventory and all 25 decompressed FASTA hashes
match their recorded sequence hashes (0/25 sequence-hash mismatches). Do not
replace the accepted Batch 1 evidence or FASTA files. The updated preflight
records expected and observed compressed sizes/hashes plus expected and
observed decompressed FASTA hashes. It marks a retrieved file
`compressed_mismatch_sequence_verified` only when the compressed metadata
differs and the independently recorded sequence hash matches. The Colab
result must be reproduced by rerunning preflight with the updated script.

The apparent 36,273,066-byte difference is explained by counter scope. The
bulk manifest counts 6,295,857,639 bytes of endpoint attempts for the
remaining accessions only. Their final per-accession status rows sum to
6,294,319,931; the 1,537,708-byte gap is a prior successful attempt for the
single `recovered_existing_file` row, whose final status records zero new
download bytes. Adding Batch 1's 37,810,774 bytes to final status rows yields
6,332,130,705. Thus manifest minus combined accession rows is
1,537,708 - 37,810,774 = -36,273,066 bytes. The preflight reports both totals
and marks accounting reconciled only when the source manifests/statuses/
attempts satisfy these equations.

## Drive layout expected

The preflight recursively discovers files under `candidate_a_fastas/`, so it
supports the established structure:

```text
candidate_a_fastas/
  batch-01/
  remaining/
    chunk-001/
    ...
    chunk-041/
candidate_a_retrieval/
  remaining-chunk-100/
    run_manifest.json
    chunk-001/
      accession_status.csv
      endpoint_attempts.csv
      chunk_manifest.json
    ...
results/genome_qc/
  preflight/
  smoke/
  full/
```

The actual final Drive tree is not present in this repository; the CLI takes
the Drive roots as arguments rather than assuming these subdirectories exist.

## Dependencies and resource notes

Required at execution time:

- QUAST (`quast.py`) for assembly statistics;
- CheckM2 (`checkm2`) and its external DIAMOND database;
- FastANI (`fastANI`) plus a researcher-curated, checksum-verified reference
  FASTA panel containing *E. coli* and non-*E. coli* comparators.

The scripts use Python's standard library. The repository test suite requires
pytest, but the QC run itself does not install Python dependencies. The
upstream CheckM2 README recommends Conda/Mamba and states that its DIAMOND
database must be downloaded separately (`checkm2 database --download`). The
actual database size varies by installed database/release and is not stated
here as a guessed constant; preflight measures the provided database bytes.
Cache the database once in Drive and reuse it across runtime sessions.

GTDB-Tk is optional and not required for species confirmation in this
pipeline. Its release-specific taxonomy database and Colab storage/runtime
requirements have not been tested here; the preflight records whether
`gtdbtk` is installed. FastANI's runtime and confidence depend on the
reference panel, which is not bundled.

A smoke run uses three integrity-verified assemblies, a 25-genome default QC
chunk, two threads, and a 2 GB local temporary-space reserve. Before every
chunk the runner requires free temporary storage of at least twice the
uncompressed FASTA bytes in that chunk plus the configured reserve, and at
least 1 GB of reported free Drive space by default. Both reserves are
configurable CLI parameters. Drive free-space and CheckM2 database size are
measured in preflight. Google Drive's mounted filesystem may not reflect
account quota precisely; inspect Drive quota independently before running.
The accepted Batch 1 inventory's mean (~1.56 MB per file) extrapolates to
roughly 6.37 GB for 4,093 retained FASTAs, an early small-sample estimate.
The later retrieval logs record 6,520,061,467 compressed bytes across all
4,093 accessions (about 6.07 GiB); these sizes still need comparison with
actual Drive files. The 6.30/6.33 GB download counters are different payload
accounting scopes, not retained FASTA or CheckM2 database sizes.

## Colab preparation

Mount Drive and clone the current repository:

```python
from google.colab import drive
drive.mount("/content/drive")
```

```bash
%cd /content
!git clone --depth 1 --branch main https://github.com/sumaiyaamin/maskedabstain-amr.git
%cd /content/maskedabstain-amr
!git rev-parse HEAD
```

Install tools in a separate Conda/Mamba environment where available (these
installation commands have not been executed or validated in this agent
environment):

```bash
!mamba create -y -n candidate-a-qc -c conda-forge -c bioconda python=3.11 quast checkm2 fastani
```

If Colab does not provide `mamba`, install a supported Conda/Mamba bootstrap
first and restart the runtime as required by that installer. Do not mix
unreviewed packages into the existing Colab Python environment. CheckM2's
database download is separate and potentially storage-intensive:

```bash
!mamba run -n candidate-a-qc checkm2 database --download --path /content/drive/MyDrive/maskedabstain-amr/checkm2_database
!find /content/drive/MyDrive/maskedabstain-amr/checkm2_database -type f -name '*.dmnd' -print
!du -sh /content/drive/MyDrive/maskedabstain-amr/checkm2_database
!df -h /content/drive
```

Use the actual `.dmnd` path returned by `find`. Reuse it; do not download it
once per chunk. Prepare and verify the reference FASTAs and manifest in Drive
using the workflow below before running taxonomy preflight.

## Retrieval/input/tool preflight

Use the verified retrieval roots. The preflight performs input discovery and
integrity checks only; it does not run QUAST, CheckM2, FastANI, download
genomes, or change FASTAs:

Prepare the NCBI reference panel in the following section before running this
command, because preflight also validates the reference manifest.

```bash
!mamba run -n candidate-a-qc python scripts/08_genome_qc_preflight.py \
  --accessions-file results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv \
  --fasta-root /content/drive/MyDrive/maskedabstain-amr/candidate_a_fastas \
  --retrieval-root /content/drive/MyDrive/maskedabstain-amr/candidate_a_retrieval \
  --baseline-results results/candidate_a_retrieval/batch-01/accession_results.csv \
  --baseline-attempts results/candidate_a_retrieval/batch-01/endpoint_attempts.csv \
  --baseline-inventory results/candidate_a_retrieval/batch-01/fasta_inventory.csv \
  --checkm2-database /content/drive/MyDrive/maskedabstain-amr/checkm2_database/CheckM2_database/uniref100.KO.1.dmnd \
  --reference-manifest /content/drive/MyDrive/maskedabstain-amr/taxonomy_references/taxonomy_references.csv \
  --output-dir /content/drive/MyDrive/maskedabstain-amr/results/genome_qc/preflight \
  --chunk-size 100
```

Expected outputs include the one-row-per-accession `input_integrity.csv` and
`preflight_report.json`, with file presence, expected/observed compressed
size/hash, expected/observed uncompressed FASTA hash, comparison booleans,
verification outcome, duplicate/missing/invalid status, tool versions,
database bytes, reference verification, and independent payload-byte
accounting. Exit status 2 means the retrieval gate did not pass. Review the
report before proceeding.

## Prepare the NCBI RefSeq taxonomy panel

The FastANI manifest uses the existing columns
`reference_id,species,source,version,sha256,fasta_path`; the acquisition script
adds assembly accession/version, NCBI tax ID, RefSeq category, assembly level,
retrieval timestamp, selection role/rationale, and an NCBI assembly URL.
Individual FASTAs are stored only under
`/content/drive/MyDrive/maskedabstain-amr/taxonomy_references/fastas/`, never
in Git. The provenance JSON retains the NCBI Datasets assembly reports and
download URLs. A checkpoint enables checksum-verified resume; a changed or
untracked cached FASTA stops rather than being silently replaced.

Panel role/count requirements enforced by the script:

- at least three versioned RefSeq *E. coli* assemblies;
- at least two distinct non-*E. coli*, close-relative species;
- at least two distinct broader comparator species;
- Shigella may be included only with role `shigella_context`. Shigella taxa are
  evolutionarily and taxonomically intertwined with *E. coli*, so they are
  not treated as a straightforward non-*E. coli* species comparator and do
  not satisfy either comparator count.

The script requires a nonempty selection rationale for each row. Researchers
must review that rationale and the NCBI assembly metadata to ensure the
*E. coli* set is genuinely diverse and the comparator roles are appropriate;
the script does not infer phylogeny or select references automatically.

The assembly accessions and expected species in the panel CSV are selection
inputs, not evidence by themselves. The script independently checks each
versioned RefSeq accession and species against NCBI Datasets v2 metadata before
downloading its genome FASTA. The authoritative endpoints are
`https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{accession}/dataset_report`
and
`https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{accession}/download?include_annotation_type=GENOME_FASTA`.
The resulting SHA-256 is stored in the manifest and provenance record and is
rechecked on resume and by the QC pipeline. RefSeq reference/representative
designation and assembly level are preserved as metadata for review; a finite
panel is not an exhaustive taxonomic database, and nearest-reference status
alone cannot establish species identity.

**No accession has been selected in this repository yet.** NCBI host lookup
was unavailable during implementation, so no accession, species assignment,
or checksum is asserted without source verification. The example panel file
is intentionally header-only. Before running the following command, prepare
`taxonomy_reference_panel.csv` with the four columns
`accession,expected_species,role,selection_rationale`, using exact, current
NCBI RefSeq assembly records and a documented rationale for each strain.
Exclude any candidate whose version/species cannot be independently checked.
The current lack of an NCBI-verified selection is a blocker to the taxonomy
stage; the command does not choose references on the researcher's behalf.

From Colab after mounting Drive and cloning the repository, create and fill
the selection CSV in the Drive project root, then run:

```bash
!df -h /content/drive
!mamba run -n candidate-a-qc python scripts/10_prepare_taxonomy_references.py \
  --panel-csv /content/drive/MyDrive/maskedabstain-amr/taxonomy_reference_panel.csv \
  --output-dir /content/drive/MyDrive/maskedabstain-amr/taxonomy_references \
  --minimum-free-bytes 50000000
!du -sh /content/drive/MyDrive/maskedabstain-amr/taxonomy_references
!sha256sum /content/drive/MyDrive/maskedabstain-amr/taxonomy_references/fastas/*.fna
```

The configured 50 MB is a free-space check before each selected-genome
download; choose a higher reserve if appropriate for Drive. The API ZIP is
temporary (one reference at a time); only selected uncompressed FASTAs,
manifest, provenance, and resume checkpoint remain in Drive. Expected outputs
are `taxonomy_references/taxonomy_references.csv`,
`taxonomy_references/taxonomy_references.provenance.json`,
`taxonomy_references/taxonomy_references.checkpoint.json`, and one
`fastas/<GCF_accession.version>_genomic.fna` per selected assembly. Review the
provenance record and manifest species/roles before substituting this manifest
in the preflight and later FastANI commands.
The total Drive requirement depends on the selected assemblies' actual FASTA
sizes and is not known until NCBI returns them; the `du` command above reports
the retained size, while the temporary ZIP uses Colab's local temporary disk.

### Byte-accounting review

The supplied archive's two aggregate counters are reconciled from their
underlying files as described above; do not edit the source totals or create
a manual review file for this known case. Preflight independently compares
the bulk manifest to the endpoint-attempt sum, Batch 1 results to Batch 1
attempts, and recovered-file statuses to matching successful attempts. It
reports `accounting_methodology_reconciled` and retains each observed value.
If the actual Drive copy does not satisfy those checks (for example, extra
attempts or a changed manifest), stop and inspect the source logs. Only then
may a researcher document a separate accounting review with
`--byte-accounting-review`; the script validates the declared totals and
evidence paths and never rewrites source records.

## Smoke test

Run only after at least three input rows are either `integrity_verified` or
`compressed_mismatch_sequence_verified`, and all tools, database, and
reference manifest pass preflight. Use a separate output directory so smoke
results cannot be mistaken for the full run:

```bash
!mamba run -n candidate-a-qc python scripts/09_run_genome_qc.py \
  --mode smoke \
  --smoke-count 3 \
  --accessions-file results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv \
  --input-integrity /content/drive/MyDrive/maskedabstain-amr/results/genome_qc/preflight/input_integrity.csv \
  --preflight-report /content/drive/MyDrive/maskedabstain-amr/results/genome_qc/preflight/preflight_report.json \
  --checkm2-database /content/drive/MyDrive/maskedabstain-amr/checkm2_database/CheckM2_database/uniref100.KO.1.dmnd \
  --reference-manifest /content/drive/MyDrive/maskedabstain-amr/taxonomy_references/taxonomy_references.csv \
  --thresholds-json configs/genome_qc_thresholds.json \
  --output-dir /content/drive/MyDrive/maskedabstain-amr/results/genome_qc/smoke \
  --temp-dir /content/candidate-a-genome-qc-tmp \
  --chunk-size 3 \
  --threads 2 \
  --minimum-drive-free-bytes 1000000000 \
  --local-reserve-bytes 2000000000
```

Smoke status is never `complete` for the 4,093 expected genomes.

## Full QC and resume

Full mode requires all 4,093 accessions to have exactly one successful
retrieval-log record and a valid FASTA whose expected uncompressed sequence
hash matches. Compressed metadata may match exactly (`integrity_verified`) or
differ while the sequence hash matches
(`compressed_mismatch_sequence_verified`). It also requires a passing
byte-accounting reconciliation
(automatic for the supplied archive when its source logs still match). It
refuses to start if the preflight report is incomplete. Run with a dedicated,
initially empty output directory:

```bash
!mamba run -n candidate-a-qc python scripts/09_run_genome_qc.py \
  --mode full \
  --accessions-file results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv \
  --input-integrity /content/drive/MyDrive/maskedabstain-amr/results/genome_qc/preflight/input_integrity.csv \
  --preflight-report /content/drive/MyDrive/maskedabstain-amr/results/genome_qc/preflight/preflight_report.json \
  --checkm2-database /content/drive/MyDrive/maskedabstain-amr/checkm2_database/CheckM2_database/uniref100.KO.1.dmnd \
  --checkm2-database-metadata /content/drive/MyDrive/maskedabstain-amr/checkm2_database/database_metadata.json \
  --reference-manifest /content/drive/MyDrive/maskedabstain-amr/taxonomy_references/taxonomy_references.csv \
  --thresholds-json configs/genome_qc_thresholds.json \
  --output-dir /content/drive/MyDrive/maskedabstain-amr/results/genome_qc/full \
  --temp-dir /content/candidate-a-genome-qc-tmp \
  --chunk-size 25 \
  --threads 2 \
  --minimum-drive-free-bytes 1000000000 \
  --local-reserve-bytes 2000000000
```

After disconnection, rerun the identical command with the same code, inputs,
tool/database/reference versions, and output directory. Completed verified
stage CSVs are reused. An incomplete stage is rerun for its chunk; completed
other stages are not. Parameter changes are rejected for a populated output
directory; use a new versioned output directory for a deliberate new run.
Original FASTAs are never modified or deleted.

## Outputs

- `input_integrity.csv`: one row per expected accession and input result.
- `assembly_metrics.csv`: one row per expected accession with QUAST fields and
  status.
- `checkm2_results.csv`: one row per expected accession, raw completeness/
  contamination and tool status.
- `taxonomy_results.csv`: one row per expected accession, nearest reference,
  ANI/fragment fraction, and separate execution and taxonomy status.
- `genome_qc_master.csv`: one row per expected accession; preserves all
  canonical manifest fields with `manifest_` prefixes plus every QC result.
- `qc_summary.json`: counts and percentages, always with denominator 4,093.
- `threshold_sensitivity.csv`: candidate CheckM2 pass counts over threshold
  combinations; denominator is CheckM2-completed genomes.
- `failed_accessions.csv` and `uncertain_accessions.csv`: traceable subsets
  with recorded accession-level errors/statuses.
- `qc_run_manifest.json`: run mode, input hashes, versions, database/reference
  provenance, parameters, thresholds, and completion state.
- `chunk-NNNN/`: chunk manifest, raw tabular tool reports, and per-stage CSVs
  used for resume.

These outputs do not establish AST-genome linkage, physical isolate identity,
deduplication, lineage validity, or eligibility for prediction experiments.
Those are separate research gates.
