# Search protocol v2 (written before any expression data were seen)

Revision (owner decision, 2026-11-30): version 1 searched only GEO for 16 hand-listed species and left 3 plant families after metadata screening (target ≥6). Changes 1–4 below widen discovery of experiments by rules fixed in advance; no study was ranked and no effect size was used.

## Changes from v1
1. **SRA and BioProject queries for every species.** Many crop and tree datasets (e.g. tea) exist only in SRA/BioProject. Each species now has four queries: GEO (`gds`), SRA (`sra`: organism, RNA-Seq strategy, TRANSCRIPTOMIC source, same stress terms), BioProject and Assembly. Metadata then links SRA experiments, BioProjects, BioSamples and GEO series to build the duplicate map.
2. **Candidate species by a reference-quality rule.** Any embryophyte with a public chromosome- or scaffold-level assembly plus CDS/protein annotation (NCBI RefSeq, GenBank or Ensembl Plants) qualifies. The fixed panel (36 species, 29 families, at most 3 per family) applies this rule to well-known references and was set from lineage spread and reference maturity, not from data availability. Species are not added or dropped by results.
3. **Annotated GenBank or Ensembl Plants accepted.** The assembly query now accepts "latest refseq" OR "latest genbank"; Ensembl Plants species lists are read in task 02 for species without an NCBI hit. RefSeq is not required.
4. **BioSample attributes required.** A sample set must resolve tissue, stage, treatment, dose, duration and replicate from BioSample (or publication/author metadata); otherwise it is flagged unresolved and excluded.

## Unchanged rules (explanation)
- **Stress classes** (cold, drought/osmotic, salt, heat, nutrient deficiency): subtypes (N/P/K/Fe; soil drought/PEG/mannitol) and acute vs acclimation durations stay separate, because pooling them would mix different biology.
- **Inclusion**: abiotic stress vs matched control, ≥3 biological units per group, raw reads or raw counts, run-level metadata. Raw data are needed for a common DESeq2 pipeline.
- **Exclusion**: DEG-only/TPM-only data, unreplicated or batch-confounded designs, non-bulk RNA-seq, combined/biotic/hormone stress, duplicate submissions (earliest primary kept), algae.
- **Matched control**: same study, genotype, tissue, stage, conditions, time and batch; a control shared across treatments is one group in one cohort.
- **Replicate**: independent plants or pools; lanes and re-sequenced libraries are technical and merged.
- **Independence**: family → species → cluster → contrast; cohorts assigned by a metadata-only hash of the study accession.
- **Stopping**: all queries run to exhaustion or 1000 records each; shortfall below six families is reported, and any further widening requires a protocol revision made before expression is seen.
