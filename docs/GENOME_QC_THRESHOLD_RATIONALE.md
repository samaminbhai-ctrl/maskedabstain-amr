# Genome QC threshold rationale and open decisions

No final genome-QC or species cutoff has been approved. The values in
`configs/genome_qc_thresholds.json` are configurable planning defaults and are
recorded as proposed, not adopted scientific criteria.

## Completeness and contamination

The proposed 95% completeness / 5% contamination candidate-pass values are
conservative operational starting points. CheckM2 estimates completeness and
contamination from marker and machine-learning evidence; its project
documentation also cautions that it was developed for MAG/SAG quality
prediction, although isolate assemblies can be analyzed. The MIMAG quality
framework (Bowers et al., 2017, DOI
[10.1038/nbt.3893](https://doi.org/10.1038/nbt.3893)) provides community
categories for metagenome-assembled genomes, not an automatic inclusion rule
for this isolate-AMR study. The 90% / 10% clear-failure boundaries create an
explicit uncertainty band; they are not endorsed as final study cutoffs.

Raw CheckM2 measurements are always retained. The sensitivity table reports
candidate counts at completeness 90/95/98% and contamination 2/5/10%; it does
not overwrite the operational classification or approve one combination.

## Assembly statistics

QUAST measures assembly contiguity and sequence statistics. No default
assembly-size, maximum-contig, or N50 cutoff is enabled: choosing those values
without inspecting the actual distribution and assembly provenance would
introduce an unapproved selection rule. QUAST metrics are not substitutes for
CheckM2 estimates.

References: Gurevich et al., “QUAST: quality assessment tool for genome
assemblies,” *Bioinformatics* (2013), DOI
[10.1093/bioinformatics/btt086](https://doi.org/10.1093/bioinformatics/btt086);
QUAST documentation describes N50 and other contig-derived statistics.

## Species ANI

The 95% ANI and 0.65 query alignment fraction are implementation defaults to
make the FastANI stage reproducible and configurable, not frozen taxonomic
criteria. Jain et al. describe empirical species boundaries using genome-wide
ANI (2018), DOI [10.1038/s41467-018-07641-9](https://doi.org/10.1038/s41467-018-07641-9).
The interpretation still depends on the completeness/diversity of the
reference panel, FastANI fragment coverage, and close relatives. The pipeline
therefore reports the nearest reference, ANI, mapped/total fragments, and
fraction, and calls the passing result `taxonomy_confirmed_candidate`.
Reference selection and cutoff approval remain researcher decisions.

## CheckM2 and tool provenance

CheckM2's upstream documentation describes its general and specific
completeness models, its contamination estimate, input/output format, and
external DIAMOND database. QUAST and FastANI documentation are linked in the
execution guide. Software versions, database path/size, reference manifest
hashes, parameters, and command outputs are captured in each run manifest.
Database checksum metadata is recorded when the researcher supplies a
verified metadata file; the pipeline does not claim an unverifiable database
checksum.

## Approval required

Before any QC result becomes a final exclusion/inclusion criterion, the
researcher must review the empirical distributions, failure/borderline counts,
reference panel, taxonomy uncertainty, and sensitivity table, and explicitly
approve the chosen thresholds. Retrieval and technical QC remain separate from
phenotype and isolate identity evidence.
