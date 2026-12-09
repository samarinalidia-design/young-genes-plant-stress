"""Generate /work/search_protocol.json (v2). Species list fixed before any expression data were seen."""
import json, sys
out = sys.argv[1] if len(sys.argv) > 1 else "/work/search_protocol.json"
sp = [
 ("Arabidopsis thaliana","Brassicaceae"),("Brassica rapa","Brassicaceae"),("Brassica napus","Brassicaceae"),
 ("Oryza sativa","Poaceae"),("Zea mays","Poaceae"),("Sorghum bicolor","Poaceae"),
 ("Solanum lycopersicum","Solanaceae"),("Solanum tuberosum","Solanaceae"),
 ("Glycine max","Fabaceae"),("Medicago truncatula","Fabaceae"),
 ("Populus trichocarpa","Salicaceae"),("Vitis vinifera","Vitaceae"),("Cucumis sativus","Cucurbitaceae"),
 ("Citrus sinensis","Rutaceae"),("Camellia sinensis","Theaceae"),("Gossypium raimondii","Malvaceae"),
 ("Theobroma cacao","Malvaceae"),("Eucalyptus grandis","Myrtaceae"),("Malus domestica","Rosaceae"),
 ("Prunus persica","Rosaceae"),("Helianthus annuus","Asteraceae"),("Lactuca sativa","Asteraceae"),
 ("Beta vulgaris","Amaranthaceae"),("Manihot esculenta","Euphorbiaceae"),("Musa acuminata","Musaceae"),
 ("Phoenix dactylifera","Arecaceae"),("Ananas comosus","Bromeliaceae"),("Coffea canephora","Rubiaceae"),
 ("Actinidia chinensis","Actinidiaceae"),("Sesamum indicum","Pedaliaceae"),
 ("Amborella trichopoda","Amborellaceae"),("Nymphaea colorata","Nymphaeaceae"),
 ("Picea abies","Pinaceae"),("Selaginella moellendorffii","Selaginellaceae"),
 ("Physcomitrium patens","Funariaceae"),("Marchantia polymorpha","Marchantiaceae"),
]
terms = ('(cold OR chilling OR freezing OR drought OR "water deficit" OR osmotic OR PEG OR mannitol OR salt OR salinity OR NaCl '
 'OR heat OR "high temperature" OR "heat shock" OR "nitrogen deficiency" OR "nitrogen starvation" OR "phosphate starvation" '
 'OR "phosphorus deficiency" OR "potassium deficiency" OR "iron deficiency")')
pg = "retstart += retmax until count exhausted or 1000 records per query"
def rq(db, query, s, f, why, reason="missing_metadata", retmax=200, paging=pg):
    return {"kind":"ncbi_search","db":db,"query":query,"retmax":retmax,"paging":paging,"reason":reason,
            "selection_rationale":f"Candidate species {s} ({f}) from the outcome-independent reference-quality rule; {why}; identical template for every species."}
q = []
for s, f in sp:
    q.append(rq("gds", f'"{s}"[Organism] AND {terms} AND "Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Entry Type]', s, f, "GEO series"))
for s, f in sp:
    q.append(rq("sra", f'"{s}"[Organism] AND "rna seq"[Strategy] AND "transcriptomic"[Source] AND {terms}', s, f, "SRA experiments (RNA-Seq, TRANSCRIPTOMIC), covers data never deposited in GEO"))
for s, f in sp:
    q.append(rq("bioproject", f'"{s}"[Organism] AND {terms}', s, f, "BioProject records (study-level descriptions, links to SRA/GEO for duplicate mapping)"))
for s, f in sp:
    q.append(rq("assembly", f'"{s}"[Organism] AND ("latest refseq"[filter] OR "latest genbank"[filter]) AND ("chromosome"[Assembly Level] OR "scaffold"[Assembly Level])', s, f, "reference availability, RefSeq or annotated GenBank accepted", reason="missing_genome", retmax=50, paging="single page; retstart += retmax only if count > retmax"))
proto = {
 "protocol_version": 2,
 "revision_note": "v2 (owner decision 2026-11-30, before any expression data were seen): added SRA and BioProject queries for every species; replaced the 16-species hand list by a reference-quality rule with a 36-species candidate panel in 29 families; accepted annotated GenBank/Ensembl Plants assemblies; required BioSample attributes. Stress classes, inclusion/exclusion, control and replicate definitions unchanged except where noted in search_protocol.md.",
 "species_rule": {
  "lineage": "Primary: land plants (embryophytes). Algae excluded from the primary analysis (possible separate replication layer).",
  "assembly": "Candidate = embryophyte species with a public chromosome- or scaffold-level assembly in NCBI RefSeq, NCBI GenBank or Ensembl Plants, with a pinned release/accession. RefSeq is not required when an annotated GenBank or Ensembl Plants release exists.",
  "annotation": "Public gene models with CDS and protein sequences, one canonical transcript per gene; BUSCO (embryophyta_odb) completeness >=90% computed by later tasks; no result-based criterion.",
  "target_families": 6,
  "panel_size_aim": "At least 12 families in the candidate panel so that >=6 remain after metadata screening; at most 3 species per family.",
  "family_cap": "At most 3 species per plant family. Applied in order of the fixed panel list below (list order was set by reference maturity and lineage spread, not by data availability or results); when more species in a family qualify, the first three in list order count.",
  "candidate_species": [{"species": s, "family": f} for s, f in sp],
  "panel_rule": "Panel = widely used land-plant species with a chromosome/scaffold-level public assembly and CDS/protein annotation known before data inspection, spread over angiosperm eudicot and monocot lineages, basal angiosperms, gymnosperms, lycophytes and bryophytes. Polyploid references allowed only if the annotation has one canonical gene per locus (else flagged for exclusion at feature stage).",
  "species_admission": "A candidate enters the analysis only if it has at least one eligible experiment cluster passing inclusion criteria and a reference passing the annotation checks. Species are never added or dropped on the basis of expression, age composition, effect sign or p value. Further species may be added only by a protocol revision before any expression is seen.",
  "note": "rule only; no species is chosen for its results"},
 "stress_classes": ["cold","drought_or_osmotic","salt","heat","nutrient_deficiency"],
 "stress_class_rules": "Nitrogen, phosphorus, potassium and iron deficiency are recorded as separate subtypes under nutrient_deficiency and are not pooled automatically; soil drought, PEG and mannitol are separate subtypes; acute (<=24 h) and acclimation (>24 h) durations are separate strata; unknown dose or duration is recorded as unknown, not imputed. Other classes (biotic, flooding, UV) are out of scope.",
 "queries": q,
 "query_notes": "Per species four queries: gds (GEO), sra (RNA-Seq/TRANSCRIPTOMIC), bioproject, assembly. Terms are the same stress vocabulary for all. Paging: ncbi_search with retstart increased by retmax until count exhausted or 1000 records per query; the metadata role then runs ncbi_summary on all ids, links SRA experiments to BioProject/BioSample/GEO series for the duplicate map, and fetches BioSample records. The Ensembl Plants species list for the pinned release is read in task 02 as a reference download for species lacking an NCBI assembly hit.",
 "inclusion": [
  "land-plant species from candidate_species with a pinned reference genome and annotation (RefSeq, annotated GenBank or Ensembl Plants)",
  "abiotic stress in one of the stress classes versus an untreated or mock control from the same experiment, same genotype, tissue, stage and growth batch",
  "at least three independent biological units in each of the control and stress groups",
  "bulk RNA-seq with raw FASTQ (SRA/ENA), or complete raw count matrix with known mapping reference and gene identifiers mappable to the canonical annotation",
  "public run accessions with layout and sample-level metadata",
  "BioSample (or equivalent sample record) attributes allowing assignment of tissue, developmental stage, treatment, dose, duration and biological replicate; a sample set whose attributes cannot resolve these is flagged unresolved and excluded unless the publication or author metadata supplies them",
  "wild-type or reference genotype contrasts; mutants and transgenics only as their own control comparison and never as the stress contrast of record"],
 "exclusion": [
  "DEG-only tables or TPM/FPKM-only matrices without raw counts or reads",
  "pooled samples without replicates; fewer than three biological units per group",
  "treatment confounded with batch, tissue, genotype or time",
  "single-cell, small RNA, ribosome profiling, ChIP/ATAC and microarray data",
  "combined stresses, hormone treatments and biotic challenge as the stress of record",
  "duplicated public submissions (same reads under different GEO/SRA/ENA/BioProject accessions, renamed samples, re-analysis of published reads); only the earliest primary submission is kept",
  "algal and non-embryophyte studies in the primary analysis",
  "studies whose files were already downloaded during development cannot be assigned to validation or reserve"],
 "matched_control_definition": "Untreated or mock-treated samples of the same study and experiment cluster, same species, genotype, tissue, developmental stage, growth conditions and sampling time of day (and time point for time courses) as the stressed samples, grown in the same batch. A control group shared by several treatments is one control group, belongs to one cohort and is modelled as shared. Time-zero controls are acceptable only when a time-matched mock is absent and this is recorded as a limitation flag.",
 "replicate_definition": "independent plants or independently grown pools (separate pots, plates or harvests) of the same condition; lanes, flowcells, re-sequenced libraries and technical library replicates of the same biological material are technical and merged before modelling. Repeated measures on the same plant require a paired model. Minimum three biological units per group.",
 "independence_rules": "Unit of replication for the final estimate: plant family, then species, experiment cluster, contrast. Study, experiment cluster and shared control group go wholly to one cohort (discovery, validation, reserve) by a prespecified metadata-only rule (hash of the study accession), never expression. The duplicate map across GEO/SRA/ENA/BioProject accessions is built before assignment.",
 "required_metadata": ["species","taxon","study","experiment","biological unit","tissue","age/stage","genotype","stress","dose","duration","control","batch","layout","strandedness","protocol reference","BioSample accession and attributes"],
 "forbidden_selection": "No selection or ranking of studies by share of young DEGs, direction of association, p value, effect size or attractiveness of a figure. Validation expression is not requested at discovery stage.",
 "stopping_rule": "Search stops when all registered queries (all species, all four databases, with paging) have been executed to exhaustion or the 1000-record cap per query; no queries are added after expression data are seen. Candidates are screened by inclusion/exclusion using metadata only. If fewer than six plant families have eligible clusters the shortfall is reported as a limitation; further widening is allowed only by a protocol revision before any expression is seen, never by result-driven criteria."
}
json.dump(proto, open(out, "w"), indent=1)
print(len(q), "queries;", len(sp), "species;", len({f for _, f in sp}), "families", file=sys.stderr)
