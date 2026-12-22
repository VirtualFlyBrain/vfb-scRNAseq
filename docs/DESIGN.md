# Design decisions & reference notes

This document records the *why* behind the repo's structure and the external
conventions it must conform to. It is the shareable, version-controlled home for
decisions that would otherwise only live in a maintainer's head.

## Purpose

Produce RDF metadata for *Drosophila* single-cell RNA-seq data: dataset / sample
/ cluster annotations, linking clusters to **FBbt** anatomy terms, plus summary
expression statistics (extent and level per cluster × gene) computed the FlyBase way.

## Architecture

Built on the [atlas-chat](https://github.com/Cellular-Semantics/atlas-chat)
template (literature-grounded, quote-validated cell type reports). The repo's
`.claude/` carries adapted atlas-chat agents and hooks, plus skills
(`local-paper-index`, `anndata-zarr-summary`).

**Two schemas, two jobs** — the key structural decision:

- **Working / annotation format** — `projects/<id>/cell_type_annotations.json`
  (atlas-chat shape). Where curation happens: cluster
  labels, generated literature reports, and the proposed FBbt mapping.
- **Publishing format** — `src/vfb_scrnaseq/schema/VFB_scRNAseq_schema.yaml`
  (LinkML). The RDF target: `Dataset / Sample / Assay / Clustering / Cluster`,
  the FBbt `cell_type` link, and the expression slots. Because it is LinkML,
  RDF/TTL is produced with `linkml-convert`; predicates come from the schema's
  `slot_uri` / `class_uri` / `owl.fstring` annotations.

### Schema master copy & deprecation

`VFB_scRNAseq_schema.yaml` here is the **master copy**, imported from
`VirtualFlyBrain/vfb-scRNAseq-ontology` and extended here since (the `VFBseq`
prefix, stock, sex, site, `parent_cluster`, gene-count and expression slots). That
repo is **archived** (November 2026), after this repo's files replaced its FBlc files
on VFB's OWL server (2026-11-02). The schema `id` and the `Container` type keep its
`http://github.org/vfb/vfb-scRNAseq-ontology/` namespace: they are identifiers, not
links. Some builds still download files from it by raw URL (archived repos stay
readable): vfb-scRNAseq-gene-annotations its `FBgn_list.txt`, vfb-EPseq-ontology its
schema (until its migration, below), and vfb-region-connectivity / vfb-neurotransmitter-predictions its
`cypher_query.py`. Remaining clean-up: legacy
FlyBase / TSV-loader wording in some slot descriptions.

### Use from other repos (vfb-EPseq-ontology)

vfb-EPseq-ontology (Davis 2020 TAPIN-seq, bulk RNA-seq of driver-sorted neurons) is
being moved to this repo's way of working (decided 2026-11-10). It installs this
package as a uv git dependency and keeps its own data; what it shares:

- **Schema:** an *extension schema* there imports this one as `vfb_scrnaseq` and adds
  only what EPseq needs (a `DriverSample` subclass of Sample, typed by its driver's
  `VFBexp_` class, and its own tree_root container), so nothing EPseq-specific goes in
  the master schema. `emit.load_schema` resolves the import to the installed schema
  file; `emit_owl` / `emit_ttl` / `validate` / `emit_expression_owl` take the extension's
  `schema_path`, and linkml-data2owl (which does not follow imports) gets a merged copy.
  Entity records are grouped by the container's list slots, so a `DriverSample`
  record goes under the extension container's list for it.
- **Gene ids:** `vfb_scrnaseq.gene_ids` (Chado lookups, classification, gene_id_map.tsv
  read/write, the FlyBase release) and `vfb_scrnaseq.chado`.
- **Ids:** VFBseq ids are minted *here* so they stay unique: the other repo writes a key
  list and `scripts/mint_external_ids.py` registers it and writes the ids back for that
  repo to commit (a PR here for the registry change).

### Pipeline (cell-type-annotation focus)

```
project config (+ project script for bespoke clusterings)
  -> cell_type_annotations.json   (build_annotations_from_geo.py, or from the authors' AnnData
                                   files: fetch_h5ad.py + build_annotations_from_h5ad.py;
                                   one entry per author cluster)
  -> samples.json                 (build_samples_from_geo.py / build_samples_from_arrayexpress.py:
                                   Samples / Assays / Clusterings)
  -> per-type reports             (write-cell-type-report agent; Atlas-reporter paper index)
  -> FBbt mapping JSON            (map-clusters-to-fbbt agent via OLS; assign_placeholders.py;
                                   type-level mappings copied per cluster by expand_type_mappings.py)
  -> mapping.tsv + human review   (collate_mapping.py)
  -> entities -> metadata OWL/TTL (build_rdf.py: linkml-validate / -convert / linkml-owl)
  -> current FlyBase gene ids     (update_gene_ids.py)
  -> expression stats + OWL       (build_expression.py, then build_rdf.py again for gene counts)
  -> CI                           (tests, file validation, mapping.tsv freshness, weekly
                                   FBbt / FlyBase release check)
```

See *Adding a new dataset* (end of this document) for the step-by-step checklist.

## Identifiers

Every published entity (Dataset, Sample, Assay, Clustering, Cluster) gets an
opaque, registry-backed **`VFBseq_########`** IRI (`src/vfb_scrnaseq/ids.py`,
registry in `id_registry/`). Minting is idempotent on `(entity_type, natural_key)`.
Loading the registry fails if two entries share an id or the counter is behind an id
in use (`IDRegistry.check`). Both happen when two branches that each minted ids are
merged: git keeps both sets of entries and one counter, so the same ids are issued
twice (Baker 2021 and Mokashi 2021, curated in parallel, shared ten ids until
2026-10-26, when Baker's were re-minted before either was loaded). To prevent this,
before its first new id the registry reads the counter on every local and
remote-tracking branch (as of the last `git fetch`) and in every other worktree's
working copy (ids minted there but not committed), and starts past the highest
(`ids.counters_elsewhere`; it prints a note when it skips ahead; `VFBSEQ_IDS_LOCAL_ONLY=1`
turns it off). So `git fetch` before minting. The ids on main may then have gaps, which is
harmless. Branches pushed from another clone and not yet fetched are not seen, so the
load-time check stays the backstop: re-mint one side when merging. A published id is
never re-minted.

**Ids are not final until published on the live VFB site** (virtualflybrain.org), here
and for ids minted for other repos (vfb-EPseq-ontology). Until an entity is in a VFB
release, anything about it may change: re-keyed, re-minted or dropped, with its
mappings and output files (a dropped id leaves a gap, which is harmless). Once it is
live its id is fixed.

GEO/SRA accessions (GSE / GSM / PRJNA / SRP / GPL) are **cross-references**,
carried in the schema's `site` / `accession` slots and dbxrefs — **never** used
as the IRI.

Rationale:

- GEO accessions are not dereferenceable RDF identifiers, and their granularity
  does not match the schema 1:1 (a GSM bundles sample + library + assay, which
  the schema separates into `Sample` / `Assay`).
- `Clustering` / `Cluster` / the cell-type assignment have **no** GEO IDs at all
  and must be minted regardless — so minting uniformly beats mixing authorities.
- We are deliberately moving **off** FlyBase-minted IDs; minting under a
  VFB-controlled namespace keeps id stability under our control through that
  transition.
- The schema already anticipates this: `Dataset.accession` + `Dataset.site` exist
  precisely to hold the external id while the IRI stays internal.

Prefix is `VFBseq` (not `VFBexp`, which is already in use).

## Data acquisition (GEO)

GEO metadata is fetched in `src/vfb_scrnaseq/ingest.py` from GEO's **SOFT** text
endpoint (`acc.cgi?...&targ=all&form=text&view=full`) over plain HTTP — no auth,
deterministic, CI-friendly. `fetch_series("GSE...")` returns a typed `GeoSeries`
(title, summary, platform ids, BioProject, SRA study, supplementary-file URLs)
with a list of `GeoSample` (accession, title, organism, raw `characteristics`,
`relations` such as `SRA`/`BioSample`, supp-file URLs). Parsing (`parse_soft`)
is split from the network call so it is unit-tested against a fixture.

Deliberate boundaries:

- **Metadata only — never the expression matrix.** The matrix is read only by
  `stats.py` (`build_expression.py`). (Same philosophy as the `anndata-zarr-summary`
  skill, which reads `obs/` only.)
- **Raw characteristics in, ontology mapping out.** `ingest` surfaces GEO's raw
  strings (`stage_hint`, `sex_hint`, `characteristic(...)`); mapping them onto
  FBdv stages and the schema's `sex` enum needs ontology lookup and lives in
  `build.py`.
- **`supplementary_files` is the hook for cluster labels from GEO** — many atlases
  attach a per-cell metadata file with cluster assignments; `ingest` captures
  those URLs, so they are an authoritative alternative to scraping supp tables.

**ArrayExpress** (`src/vfb_scrnaseq/ingest_arrayexpress.py`,
`scripts/build_samples_from_arrayexpress.py`) is the non-GEO source: the experiment's
MAGE-TAB IDF + SDRF are fetched over HTTPS from the BioStudies FTP area (cached in
`.cache/`) and grouped into Samples and Assays by config — `sample_columns` (the SDRF
columns that define one biological sample), `assay_column` or `assay_regex` (the
library / plate), `assay_xrefs` (ENA / BioSamples ids, only when single-valued per
assay) and curated `sex_map` / `age_map` / `tissue_map` / `stock_map`. `sdrf_include`
keeps only the SDRF rows with listed values (e.g. a study's control samples). `sdrf_corrections`
records curator fixes to SDRF values that the paper contradicts (applied before grouping;
the note is kept on each affected Sample as `curation_notes`). It writes the same
`samples.json` as the GEO builder. A Sample may have several FBbt tissues. The `vfb:ArrayExpress`
Site node was added to the KB on 2026-10-07.

GEOparse / pysradb are optional swap-ins (e.g. richer SOFT parsing, GSM→SRX/SRR
resolution) but are **not required**; the stdlib path covers what the schema records.

### `retrieve-dataset` skill — not copied (deferred)

The upstream `Cellular-Semantics/claude-skills` `retrieve-dataset` skill was
**deliberately not copied**. It is a **MapMyCells annotation-transfer** tool
(load → convert → emit a `cell_id → cluster` JSON for F1 scoring against the
Allen/CL taxonomies), pulling the `annotation-transfer` CLI plus R/Seurat — none
of which serves FBbt mapping. Its only reusable kernel (multi-format → AnnData +
`obs` inspection) is already covered by `anndata-zarr-summary` for the obs path.
It was not needed for expression either: the authors' AnnData files are read
directly with h5py (`ingest_h5ad.py`).

## General curation rules

Rules that apply to every project (agreed with the curator; the per-project sections
below record how each was applied).

- **The unit is the authors' cluster.** One row = one cluster the authors defined
  (it gets a VFBseq id and an FBbt annotation). Clusters are never merged by cell
  type: two clusters of the same type stay two Clusters with the same FBbt term
  (unlike the old SCEA loads, which re-analysed and merged by type).
- **Complete sets, not cherry-picking.** Choose which kinds of author analysis to
  load (e.g. per-tissue 10x vs integrated vs cross-tissue), then load every
  clustering and every cluster of the chosen kinds — duplicates across technologies
  included. Relevance to VFB users (e.g. the nervous system) can justify leaving out
  a whole kind of analysis, never individual clusterings or clusters.
- **Typing comes from the authors, not from re-analysis.** Map each cluster from what
  the authors say it is (GEO metadata, paper, supplementary tables). Curators do not
  overturn or hedge the authors' typing on the basis of their own reading of markers,
  cell counts, likely contamination or dissection details. Where author sources
  disagree, the project config decides which is authoritative and the other is
  recorded as a flag (`verification_needed`).
- **Relation is *composed primarily of*** (RO:0002473), so not every cell in a cluster
  need be of the annotated type. A cluster the authors name for two co-expressed
  markers may be mapped to both classes (`additional_matches`).
- **No FBbt term → held, and not loaded.** A cluster with no adequate FBbt term is
  held: it is not given a generic fallback term just to have one, and it is left out
  of the build entirely (no VFBseq id, no Cluster entity, no expression rows). Its
  cells still count towards the Dataset's total/filtered gene counts, which measure
  what the experiment detected. VFB is organised around cell types, so an untyped
  cluster adds nothing there (curator decision, 2026-10-14). Held clusters stay in
  `mapping.tsv` (`kind` held, with a `hold_reason`) so they can be loaded if a term
  becomes available. `collate_mapping.py` marks any mapping with a null `best_match`
  as held. Hold reasons: `no term` (an author type with no adequate FBbt term),
  `untyped` (the authors left the cluster numbered), `undefined class` (a class in
  `hold_classes`), and per-project values from `unidentified.hold_reasons` (FCA:
  `leftover`, `artefact`, `unassigned`). A cluster typeable only as *cell*, *neuron*,
  *adult neuron* or *larval neuron* is held too: `scripts/check_generic_types.py` (CI)
  fails on any loaded cluster mapped to one of those terms. The six FCA *adult neuron*
  clusters of fat body, oenocyte and trachea (the authors' own term) were published
  before the check, so they are listed in `checks/generic_type_exceptions.json` rather
  than dropped (curator 2026-12-10; there is no deprecation procedure yet).
- **Dissected tissue narrows a type only where it implies the term exactly** (curator
  decision 2026-10-16). A generic type is mapped at the authors' level in every tissue,
  unless the dissected tissue makes a tissue-specific FBbt term exact: head fat is the
  pericerebral fat mass (*adult pericerebral fat cell*); cell body glia are CNS-only
  (cell body rind), so head = brain and body = VNC cell body glia; a brain-only or
  optic-lobe-only dissection makes *adult brain …* / *adult optic lobe …* terms exact
  (Davie, Kurmangaliyev). Not exact, so not narrowed: head perineurial /
  subperineurial glia (the head has PNS too) and body surface glia. Adult fat (after
  FBbt #2218, 2026-11-04): head fat → *adult pericerebral fat cell*; whole body minus head
  → *adult postcephalic fat cell*; thorax-only → *adult thoracic fat cell*; FCA body wall →
  *adult subcuticular fat cell*; abdominal dissections (fat body, oenocyte) → *adult
  abdominal fat cell*; fat dissected with internal organs (gut, Malpighian tubule, male
  reproductive glands, testis) → *adult visceral fat cell*; heart → *adult postcephalic
  fat cell* (the sample also has thoracic tissue); trachea and proboscis stay *adult fat
  cell* (trachea has head tissue; proboscis fat is not pericerebral). Such cluster-specific narrowings are recorded as curator edits
  (`manual_edit`) on the cluster's mapping file, which `expand_type_mappings.py` keeps.
- **Too-broad terms are held** (curator decision 2026-10-16). A cluster that could only
  be typed as *cell* or *neuron* (or a stage-specific version) is held; one of a known
  class with a more specific broad term, e.g. glia (*adult glial cell*, *adult optic
  lobe glial cell*), is mapped to it and loaded.
- **New FBbt terms from gene expression alone are the exception.** `new_term_needed`
  records a gap; it is not a queue of requests. Do not request terms defined only by
  transcriptomic clusters/markers as a matter of course (we do not want thousands of
  expression-defined terms); any request needs explicit curator sign-off.
- **Reuse entities that are truly identical; curate the source study first.** When a
  study reuses another study's material — the same flies/dissections (Samples) or the
  same sequencing libraries (Assays), e.g. the Aging Fly Cell Atlas re-analysing the
  FCA's 5-day head and body libraries — its build references the existing entities by
  their VFBseq ids instead of minting duplicates. The reused entities stay owned by
  (and are emitted only by) the project that first curated them; the reusing project
  links to them from its own Clusterings (`associated_sample_for_clustering`).
  Only identical entities are reused: a re-analysis is a new Clustering with new
  Clusters, even over the same cells. If the source study has not been curated yet,
  the build stops and tells the curator, with the suggestion to curate that study
  first (so the shared Samples/Assays get their ids, labels and metadata there).
- **Every entity links what it is part of and made from** (curator decision
  2026-11-01). Each Dataset, Sample, Assay, Clustering and Cluster has at least one
  link to each related entity type (*Entity links* below lists them), so every page in
  VFB leads on to the rest of the study. In particular, **a Clustering links the
  Samples its cells came from**, taken from the authors' own record of which
  libraries each analysis used (per-cell sample / library columns in the h5ad or
  metadata), not inferred from tissue names when that record exists. A missing link
  is allowed only with a recorded reason (`unclustered_samples`, `no_clusters`);
  `scripts/check_entity_links.py` enforces this in CI.
- **Stock and strain for a line, genetic entities for a cross** (curator decisions
  2026-10-16, 2026-11-02). Samples taken from a defined line link its FlyBase strain
  (`strain`, FBsn) wherever FlyBase has one, and the FlyBase stock (`stock`, FBst) where
  the paper names one; the strain alone where no stock is named or FlyBase has dropped
  the stock. Samples from a cross (e.g. split-GAL4 > UAS effector) link the genetic
  entities in the genotype instead (`genotype_includes`, GENO:0000222 has_genotype: FBco
  / FBal / FBtp / FBti), as a stock would be only part of the genotype. See *Stock*.
- **Stage belongs on the Sample.** Samples carry their FBdv stage. A Cluster gets a
  `stage` only when the stage is determined from the cluster's own gene expression
  (e.g. a cluster the authors identify as a particular developmental stage) — not
  copied from the samples it was built from, which would be redundant. It is recorded as
  `stage` ({fbdv_id, label}) on the entry in `cell_type_annotations.json`, and
  `build.py` emits it (RO:0002490).

## FBbt mapping & new-term requests

### Mapping (`map-clusters-to-fbbt` agent)

Adapted from atlas-chat's Cell Ontology mapper, retargeted to **FBbt** via the
OLS MCP (`ontology_id: "fbbt"`). For each cluster it searches FBbt with the label
plus report context, scores candidates against the report definition, and writes
`fbbt_mapping.json` (schema: `src/vfb_scrnaseq/schemas/fbbt_mapping.schema.json`,
enforced by the `check_fbbt_mapping.py` hook). It **proposes**; a human reviews.
Fly cluster labels are often marker-/driver-based, so expect a lower clean-match
rate than for canonical label sets.

### Mapping outcome flags: `new_term_needed` vs `verification_needed`

`fbbt_mapping.json` records two independent booleans (not the inverse of "exact
match"):

- **`new_term_needed`** — true only when *no adequate FBbt term exists at any
  level* (best_match null, or only a too-broad parent). A real request-a-new-term
  case.
- **`verification_needed`** — true when a plausible specific term *exists but its
  equivalence is unconfirmed* (e.g. a same-named subtype defined from a different
  source/modality). A curator-verification task, not a new term.
- A confident exact match → both false.

The two are distinct because a transcriptomic subtype can share a name with an FBbt
subtype term defined from a different modality (e.g. connectome data) without
confirmed equivalence: an adequate specific term exists but its identity is
unconfirmed, so the cluster broad-matches the parent and is flagged
`verification_needed`, not `new_term_needed`.

### Author cell class drives the broad-match ceiling

Atlas metadata often annotates a broad `class` per cluster (e.g. neuron / glia /
photoreceptor). For unidentified numbered clusters the class still fixes the correct
high-level FBbt term (neuron → a neuron term, glia → a glial-cell term, …), so such a
cluster broad-matches its class anchor rather than being left unmapped. The mapping
step is given the cluster's class for this reason, and the per-class broad FBbt
anchors are declared in the project `config.yaml` (`unidentified.class_anchors`).
A class of undefined meaning can instead be **held** (listed in `hold_classes`) and
left unmapped pending curation.

### New-term requests — how FBbt intake actually works

FBbt is maintained at
[`FlyBase/drosophila-anatomy-developmental-ontology`](https://github.com/FlyBase/drosophila-anatomy-developmental-ontology)
(OBO `fbbt.obo` / `.owl`; FBdv split into its own repo in 2019). New terms are
requested by **opening a GitHub issue**. The repo's root `issue_template.md`
(there is no `.github/ISSUE_TEMPLATE/` directory) asks for only:

- **Reference(s)** *(required)* — FBrf / DOI / PMID
- **Term label(s)** — name(s) from the publication, or a pointer to where the
  types are listed (e.g. "Table S3").

This is a **minimal request, expert curation** model: FlyBase curators author the
authoritative definition, hierarchy placement, logical axioms, and synonyms — the
inverse of the Cell Ontology process. Accordingly, the `fbbt-term-request` agent
emits References + Term label(s) as the deliverable, plus an optional,
**clearly-marked non-authoritative** "Suggested details" block (parent / location
/ markers / draft definition / synonyms) drawn from the report, never presented
as authoritative.

When a request is opened, add it to `checks/pending_fbbt_requests.json` (issue,
labels, affected clusters, `status: pending`) so the weekly FBbt release check opens
a re-mapping reminder once FBbt releases the terms (see *Continuous integration*).

## Report generation & cost model

Per-cluster cell-type reports (the descriptive evidence that feeds FBbt mapping)
are generated with the **Claude Code agentic flow**, not atlas-chat's standalone
`atlas-report` CLI.

- The `atlas-report` CLI makes its own **paid** Anthropic API calls per report —
  an ongoing per-cluster cost. We avoid it.
- Instead, the LLM work runs as **Claude Code subagents in-session** (covered by
  an existing Claude Code subscription — no metered API billing), drawing evidence
  from free sources: the **local PDF index** (`local-paper-index`, local MiniLM
  embeddings), the **OLS MCP** (FBbt), and **PubMed / Europe PMC** in place of
  ASTA. No `ANTHROPIC_API_KEY` / `ASTA_API_KEY` required.
- `local-paper-index` (the genuinely useful, free part of atlas-chat) is run from a
  sibling clone of **Atlas-reporter** (atlas-chat's new name,
  `Cellular-Semantics/Atlas-reporter`), pinned to commit `2acd38e`, with the project
  **symlinked** into its `projects/`, so the built index and generated `reports/` land
  back in this repo:

  ```sh
  git clone https://github.com/Cellular-Semantics/Atlas-reporter.git ~/git/Atlas-reporter
  cd ~/git/Atlas-reporter && git checkout 2acd38e && uv sync --extra local-index
  mkdir -p projects && ln -s <this repo>/projects/<name> projects/<name>
  uv run python scripts/setup_local_index.py add --project <name> --doi <DOI> \
      --jats paper.xml --role atlas            # or --pdf paper.pdf
  uv run python scripts/setup_local_index.py search --project <name> --query "..." -k 5
  ```

  The existing indexes were built with atlas-chat commit `4c90b6c` (cited in the
  projects' `provenance.json`). That commit survives upstream only on feature
  branches, but the local-index code (`setup_local_index.py`, the JATS/PDF parsers,
  `local_snippet_index.py`, `pyproject.toml`) is byte-identical at `2acd38e`, and
  re-ingesting the Davie paper there reproduced its index exactly (chunks, snippets,
  embeddings), so nothing built at `4c90b6c` needs regenerating.
- Reports are **background evidence, not mapping decisions**; `mapping.tsv` is the
  authoritative copy. `collate_mapping.py` adds a generic `reports/README.md` saying so
  (template `src/vfb_scrnaseq/templates/reports_README.md`) when a project's reports
  folder has none; an existing README is never overwritten.

## Generic pipeline vs per-project config

The scripts in `scripts/` (e.g. `build_annotations_from_geo.py`,
`build_annotations_from_h5ad.py`, `assign_placeholders.py`, `expand_type_mappings.py`,
`collate_mapping.py`, `build_expression.py`) are **dataset-agnostic drivers**.
All project/tissue-specific knowledge lives in `projects/<name>/config.yaml` and
is read through `src/vfb_scrnaseq/project_config.py`. Config sections:

- **`annotations`** — which metadata columns are the label / class / grouping /
  timepoint, and the source file.
- **`unidentified`** — how to handle clusters with no named identity:
  - `rule` — `class_prefixed_numbered` (label == `<class><digits>`), `none`, or
    `regex:<pattern>`;
  - `hold_classes` — classes of undefined meaning, held not mapped (e.g. `C`);
  - `class_anchors` — the broad FBbt term per author class for this tissue
    (e.g. N→`adult optic lobe neuron`, G→`adult optic lobe glial cell`).

  - `hold_unidentified` — hold *every* unidentified cluster (for atlases with no
    author class, so no broad anchor can be chosen; e.g. Davie 2018);
  - `hold_reasons` — `hold_reason` (mapping.tsv) of an `unannotated` entry, by its
    type (e.g. FCA `{unannotated: leftover, artefact: artefact, unknown: unassigned}`);
    default `untyped`.
- **`sample_build.title_pattern`** — how GSM titles split into set / timepoint /
  biological replicate (/ technical replicate): the default
  `set_timepoint_biorep_techrep`, or `regex:` with named groups. GSMs that do not
  match are out of the project's scope (lets one GEO series contribute a subset).
- **`sample_build.sample_groups`** — `{sample id: sample id}` (ids parsed from the GSM
  titles) merging GSMs that are libraries of one biological sample into one Sample with
  several Assays (Brunet Avalos, Saavedra).
- **`sample_build.sex: mixed`** — curator-confirmed pooled-sex samples; the
  single-valued `sex` slot stays unset without the "check the paper" warning.
- **`annotations.barcode_column`** — the per-cell metadata column that matches the
  matrix barcodes (default `barcode`).
- **`prior_mapping`** — optional TSV of a previous load's FBbt terms per cluster
  (`cluster_label`, `old_fbbt_id`, `old_fbbt_label`); `collate_mapping.py` adds
  `prior_fbbt_*` / `prior_agrees` columns as a cross-check while reviewing a dataset
  that was loaded before by the old FlyBase/SCEA mechanism. Never an input to the
  mapping itself; drop it once the review is done (as for Davie and Kurmangaliyev).
- **`annotations.extra_clusterings`** — further author clusterings in other GEO
  metadata files (`{id, name, source_file, label_prefix}`), ingested by
  `build_annotations_from_geo.py` as entries of that Clustering with prefixed labels
  (e.g. Kurmangaliyev's early dataset → `early_L1`); label rules apply to the authors'
  own cluster id. The main clustering can be prefixed and named the same way
  (`annotations.label_prefix` / `clustering_id` / `clustering_name`, e.g. `main_L1`). **`unidentified.clustering_class_anchors.<clustering>`** overrides the
  class anchors for one clustering (e.g. immature anchors for an early-stage one).
  **`expression.extra_parts`** adds further matrices (same genes) to the expression
  stats, with the matching `label_prefix`.
- **`annotations.review_columns`** — extra per-cluster fields from
  `cell_type_annotations.json` shown after the cluster key in `mapping.tsv` (e.g.
  Davie's clustering, the authors' cluster id, the Table S2 call and any conflict).
  Re-running `collate_mapping.py` keeps the `reviewed`/`review_notes` already there;
  a `reviewed` mark of `y` / `yes` / `x` / `1` / `true` is converted to the date (ISO) of that run.
- **Per-cluster annotation entries** may carry `clustering` (a `sample_build.clusterings`
  id; entries there may be `{id, name}`), `source_cluster_id` and `unannotated`
  (held when `hold_unidentified`). **`expression.membership_file`** (barcode→cluster)
  lets a cell belong to one cluster in each of several clusterings.

Cluster labels are used verbatim in the data but pass through
`project_config.label_slug` for per-cluster file names (`mapping/<slug>…`,
`reports/<slug>.md`): `/`→`_`, `*`→`p`, `&`→`+`. Labels already made of
`[A-Za-z0-9._+-]` are unchanged.

Nothing optic-lobe-specific remains in the shared code: a different atlas ships a
different `config.yaml` and the `scripts/`/`src/` code is reused untouched.

**Escape hatch for bespoke logic:** a project may include
`projects/<name>/project.py` defining `is_unidentified(label, cls, config)` and/or
`broad_anchor(cls, config)`; `project_config` prefers these over the config-driven
defaults. So the common cases are declarative, and the rare oddball overrides in
its own folder — never in the shared pipeline.

**Source adapters** are a separate axis: `build_annotations_from_geo.py` is the
GEO ingester and `build_annotations_from_h5ad.py` (with
`build_samples_from_arrayexpress.py` for samples) the AnnData / ArrayExpress one;
both emit the same `cell_type_annotations.json`, with the config/placeholder/collate
layers downstream unchanged. Another source (e.g. CELLxGENE) would be a further
sibling script.

## Recording manual edits to mappings

Per-term *full* provenance isn't recorded (the set-level `provenance.json` covers
versions/tools). But **manual edits are** — they're the non-reproducible part a
re-run would otherwise silently erase. A mapping JSON carries an optional
`manual_edit` block **only when a human has hand-edited it**:

```json
"manual_edit": { "by": "curator", "date": "2026-06-20",
                 "change": "best_match FBbt:00003770 -> FBbt:00052303; broad -> exact",
                 "reason": "curator confirmed the Wnt marker corresponds to bi" }
```

Absent = pipeline-generated (agent or placeholder script).

A mapping may also list **`additional_matches`** (same shape as `best_match`) when the
authors' name places a cluster in more than one class — e.g. Davie's neuropeptide
group "Mip/ITP" is *composed primarily of* both myoinhibitory peptide neurons and ITP
neurons. `build.py` emits every term as `cell_type`; `mapping.tsv` joins them with
` | `; `verify_mappings.py` checks them all. Agents/scripts must
**never** set it. `collate_mapping.py` surfaces a `manual_edit` column so overrides
are visible in `mapping.tsv`, and a re-run should skip/flag clusters carrying it so
a curator decision is not lost. Git history remains the full diff backstop.

## Provenance & version recording

Each project records a `provenance.json` (schema:
`src/vfb_scrnaseq/schemas/provenance.schema.json`, validated by the
`check_provenance.py` hook): what the build was made from and how, so a result can
be understood, reproduced and re-checked when a source changes.

- **created_at / updated_at** — the date of the first build and of the latest change;
  what changed in between is in the dated decisions and checks;
- **summary** — a short paragraph: what the project is, what was built, from what;
- **decisions** — dated `{date, by, decision}` entries in date order, `by` being
  `curator` (decided or approved by the curator) or `pipeline` (a method or build
  choice); general rules that shaped the project are included with their own dates;
- **checks** — dated `{date, check, result}` verifications (FBbt term currency,
  cross-checks against earlier loads, marker spot checks, conversion checks);
- **people**, **pipeline** (repo, plain `commit`, `uncommitted_changes`);
- **ontologies** — id, version + `version_iri`, how and when accessed;
- **data_sources** — publications, preprints, archive datasets, the authors' own
  files, previous loads (`previous_load`, e.g. an FBlc) and other projects of this
  repo whose entities or mappings are reused (`project`), with the specific files
  used (`path`, `sha256` + byte size);
- **software** — tools, libraries, services (with versions: e.g. FlyBase Chado with
  its FlyBase release) and repositories (with commits);
- **models** — the orchestrating, mapping/report and embedding models.

Every entry uses the same field names: `id` is an identifier only (DOI, accession,
CURIE, model id, or a short slug such as `flybase-chado`), `label` a short name or
title, `type` the kind of thing from the section's list, `description` free text on
how or why it was used, `xrefs` other identifiers of the same thing as CURIEs
(`PMID:`, `PMCID:`, `FlyBase:FBrf…`), and `accessed_at` the date it was retrieved or
queried.

Motivation: ontology releases can rename, re-home, or obsolete terms, so recording
the FBbt `version_iri` makes it explicit which release a mapping was made against,
and mappings can be revisited when the ontology moves. (A future helper can
auto-stamp git commits / file checksums rather than hand-filling.)

## Sample / Assay / Dataset metadata (beyond cell types)

Beyond the cluster→FBbt layer, the rest of the schema is populated from GEO
(`ingest.fetch_series`) + `config.yaml`. Design decisions:

- **Granularity — biological `Sample` vs `Assay`.** A biological `Sample` groups the
  libraries from one biological condition/replicate; an `Assay` is a single
  sequencing library (one GSM), carrying GSM + SRX (+ BioSample) as dbxrefs. The
  GSM→Sample grouping is driven by the GSM-title pattern declared in `sample_build`.
- **Assay xrefs link to VFB Sites.** `build.site_xrefs` sorts an Assay's accessions by
  prefix into `geo_xref` (GSM → `vfb:GEO`), `sra_xref` (SRX/ERX/DRX → `vfb:SRA`, NCBI
  SRA) and `biosample_xref` (SAMN/SAMEA/SAMD → `vfb:BioSample`, NCBI BioSample). Each
  is emitted like the Dataset's `site`: a dbxref to the Site node annotated with the
  accession, which VFB loads as a linked `database_cross_reference` edge. Anything
  else (e.g. a source's own library id) stays a plain-string `dbxref`, which VFB
  does not load. The Site nodes live in the VFB KB; a new Site prefix needs its KB
  node before the release that loads it.
- **Stock:** the master schema had no slot for the source stock — a `stock` slot was
  **added to `Sample`** (we own the schema), carrying the FlyBase FBst reference(s).
  Real biological metadata we shouldn't drop; see the *Stock* note below.
- **`stage` → FBdv and `sample_tissue` → FBbt**, curated and keyed on the GEO
  **`age` characteristic** (`age_map` in config), NOT the sample-title token — a title
  token is not always 1:1 with developmental age. Both the FBdv/FBbt mapping and the
  sample `rdfs:label` derive from the raw GEO info.
- **Developmental atlases.** Where a dataset spans developmental stages, the
  sample-level `stage`/`tissue` capture the gradient, and the cell-type mapping weighs
  developmental stage (integrated/late clusters → mature form; early-stage-specific →
  immature form) rather than assuming the adult form.
- **`sex`:** set from GEO / the ArrayExpress SDRF where present, else curator-confirmed from the paper;
  unset only when genuinely unknown (see the *sex* note below).
- **`Assay.method`:** the sequencing method as an FBcv term (e.g. `FBcv:0009008`
  "10x sequencing"), from `sample_build`.
- **Labels.** A Sample's label is its raw tissue, age, sex/genotype and replicate (plus
  the authors' sample id where samples are otherwise alike: `sample_label_id`, e.g.
  FCA "FCA4"). An Assay's label is its Sample's plus what the assay is
  (`sample_build.assay_label`: `unit`, optional `pattern` on the library id and
  `of_total`), e.g. "optic lobes, 24h APF, W1118 rep A, 10x lane 1 of 4
  (Kurmangaliyev 2020)" (the paper: 4 Chromium lanes per W1118 sample, one GSM each),
  "brain, 15 Days, DGRP-551 rep r1, 10x library (Davie 2018)", "…, FCA46, 10x library
  S14 (Li 2022)", "…, Smart-seq2 plate P5 (Li 2022)". Accessions stay as dbxrefs
  (`xref_library_id` adds the full library id where the label shortens it). Sample and
  Assay labels are unique within a project (tested).
- **`Clustering`:** one per clustering analysis in the dataset, each linked to its
  dataset (and, where the link is 1:1, the samples/assays that fed it).

New ontologies in play beyond FBbt: **FBdv** (stages) and **FBcv** (assay method),
plus FBbt for tissue — record all in provenance `ontologies`.

## RDF assembly & emission

`vfb_scrnaseq.build` reads the working-format JSON (config, `samples.json`,
`cell_type_annotations.json`, `mapping/*.json`), mints `Cluster` IDs, and writes
`entities.json` — a flat list of records keyed by LinkML **slot names**, with
minted `VFBseq` IRIs and GEO/SRA accessions as `dbxref`s.

`vfb_scrnaseq.emit` then uses the **standard LinkML tools** (not hand-written
triples): it groups the entities into the schema's `tree_root` **Container** and
runs
  - **`linkml-validate`** — conforms the data to the schema (types, ranges,
    required slots; **rejects unknown slots**, so mis-keyed data errors loudly
    instead of being silently dropped); then
  - **`linkml-convert -t ttl`** — emits RDF from the schema's `slot_uri`/`class_uri`.

`scripts/build_rdf.py` runs build → emit, in **two representations** (both from
the same schema + `Container` data, no custom triple code):

- **OWL** (`--format owl`, default `both`) via **`linkml-owl` (`linkml-data2owl`)**,
  which honours the schema's `owl.fstring`/`owl.template` annotations →
  `ClassAssertion(ObjectSomeValuesFrom(R Term) {id})` existential restrictions,
  `ObjectPropertyAssertion`s and `AnnotationAssertion`s. This is the
  **VFB-pipeline-compatible** output → `projects/<name>/<accession>.ofn`.
- **Flat RDF** (`--format ttl`) via **`linkml-convert`**, which uses `slot_uri`/
  `class_uri` only — simpler generic RDF (ontology-term links are plain triples,
  no OWL restrictions), Container node stripped → `<accession>.ttl`.
- **OWL/XML** — the `.ofn` is then converted to RDF/XML with **`robot convert`** →
  `metadata/vfb_scRNAseq_metadata_<project>.owl` (lossless; round-trip verified).
  (The expression axioms are not emitted here: see *Emission* under expression.) ROBOT is an external Java tool,
  not a pip/uv dep, so this step is skipped with a warning if `robot` isn't on PATH.

Both are preceded by **`linkml-validate`** (types, ranges, required slots, rejects
unknown slots). Use OWL for VFB/reasoning; flat RDF for generic SPARQL. See the
`owl.fstring` discussion — the OWL path restores the existential-restriction
semantics the flat path drops, and is required for the expression-stats axioms.

Schema use: the LinkML schema now drives **validation** (`linkml-validate`),
**flat RDF** (`linkml-convert`), and **OWL** (`linkml-owl`) — the `owl.*`
annotations are the linkml-owl input format the schema was authored for.

**What VFB's loaders and indexers expect** (checked against VFB production and
VFBquery, 2026-10-22; the old FlyBase/SCEA files did the same):

- **Licence** as VFB's License individual, not the licence URL: `dc:licence`
  `vfb:VFBlicense_CC_BY_4_0` (`build.LICENCES`, keyed by the config's `licence`). Every
  Dataset has one: the licence stated with the data, else the standard CC-BY-4.0; a
  missing or unknown licence fails the build. VFB's term info takes the logo and legal-code
  link from that node.
- **Dataset names** are unique: "scRNAseq data from <Author> (<year>)", plus the
  config's `dataset.label_qualifier` where one paper has several datasets (the Fly
  Cell Atlas: ", 10x" and ", Smart-seq2"). A test checks no two datasets share a name.
- **Node labels** (`neo_label`, `n2o:nodeLabel`, multivalued): Dataset `DataSet`,
  `scRNAseq_DataSet`, `hasScRNAseq`; Sample, Assay, Clustering, Cluster, pub by type.
  The VFB pipeline set the two scRNAseq labels only on datasets with FlyBase `FBlc`
  ids, and VFBquery's scRNAseq queries (and the `hasScRNAseq` labels the pipeline
  then puts on cell types and genes) depend on them.
- **`hide_in_terminfo`** typed `xsd:boolean` on each expression axiom: the term-info
  indexer compares it with the boolean `true`, so a plain string would list every
  expressed gene in the cluster's term info.
- **Genes:** every expressed gene must be a VFB Gene class. `expression/FBgn_list.txt`
  (`scripts/write_fbgn_list.py`; CI checks it is current) is read by
  VirtualFlyBrain/vfb-scRNAseq-gene-annotations, which makes the Gene classes and
  their function labels.
- **Stocks, strains and genotypes:** the FlyBase stocks (FBst), strains (FBsn) and
  genetic entities (FBal / FBti / FBtp / FBco) the Samples link are listed in `metadata/FlyBase_entity_list.txt`
  (`scripts/write_flybase_entity_list.py`; CI checks it is current). The same
  gene-annotations repo adds them, labelled from FlyBase, to `VFB_scRNAseq_genes.owl`,
  so Sample pages show names rather than bare ids.

### Entity links

`scripts/check_entity_links.py` (CI) reads the released metadata OWL, all projects as
one graph so reused Samples count, and requires each entity to have at least one edge
(either direction) to each type listed, and the listed class / annotation links:

| Entity | Entity links | Other links |
|---|---|---|
| Dataset | Sample, Assay, Clustering, Cluster | publication, licence, assay type |
| Sample | Dataset, Assay, Clustering | tissue, stage |
| Assay | Dataset, Sample | method |
| Clustering | Dataset, Sample, Cluster | |
| Cluster | Dataset, Clustering | cell type |

Checking the OWL rather than `entities.json` also catches a link the build makes but
the emission drops. The only exemptions, each with its reason in the project config:
`sample_build.unclustered_samples` (sample_id → reason) for a Sample no clustering
uses (e.g. FCA Smart-seq2's female body wall: the authors' stringent set kept male
cells only), and `no_clusters: <reason>` on a clustering whose clusters are all held
(Calderon 0-2 h: all 16 untyped).

### Clustering → Samples

A Clustering's `associated_sample_for_clustering` (BFO:0000051 *has part*; Samples only,
since *has part* to an Assay, a process, is a BFO continuant/occurrent clash)
comes from its `sample_build.clusterings` entry, which must select some Samples
(`project_config.clustering_samples` refuses an entry without a selector, an unknown
id or an empty match):

- `sample_ids: [...]`: the Samples' `sample_id`s, own or reused. Use this when the
  authors' per-cell data show which libraries the clustering used, e.g. FCA 10x (each
  h5ad cell's `sample_id`), Kurmangaliyev *early* (DGRP pools only), Davie *sub20* (24
  of 26 Samples);
- `all_samples: true`: every own Sample, when the per-cell data show all were used;
- `sample_tissue_raw` / `sample_age`: own and reused Samples with that raw tissue /
  age, when that is what the authors' split is (Lu 2023 head / body; FCA Smart-seq2,
  whose h5ads record no library per cell).

Record the evidence in a comment beside the entries. Until 2026-11 four projects (FCA
10x and Smart-seq2, Davie, Kurmangaliyev) had no selector and so linked no Samples
from 43 Clusterings; that is what the build now refuses and the check reports.

## Publication → VFB `:pub` node

The `Dataset` links to an existing VFB `:pub` node via `dc:references` pointing at
the paper's FlyBase **`FBrf`** IRI, and a minimal `Publication` entity
(`id = FlyBase:FBrf…`, `neo_label: pub`) is emitted so the loader attaches the
`:pub` label.

The FBrf is resolved by `vfb_scrnaseq.pub.resolve_pub`, by PMID, in order: the **VFB
curation KB** (`kb.virtualflybrain.org`, public read-only login `neo4j`/`vfb`) so a
freshly-curated pub is picked up; then **VFB production** (`pdb.virtualflybrain.org`,
no credentials), where already-released pubs live (the scRNAseq pubs are in production,
not the KB); then a curator-supplied `source.fbrf` in `config.yaml`. Each lookup
degrades gracefully (network/auth errors → next source, never fail the build). If
none resolves, the build warns and leaves the Dataset without a publication link.
Env overrides are `VFBSEQ_KB_*` / `VFBSEQ_PDB_URL` — deliberately not `VFB_KB_*`,
which curators often set for the writable KB.

## `sex`

Modelled as `part of some <FBbt organism>` (female = FBbt:00007011, male =
FBbt:00007004). `build_samples_from_geo.py` takes sex from the GEO characteristic
(`build_samples_from_arrayexpress.py`: from the SDRF via `sex_column` / `sex_map`),
falls back to a curator-confirmed `sample_build.sex` in config, and **warns the
curator to check the paper** when neither is present — so an unannotated dataset is
never silently left sexless.

## Stock

A `Sample` links to the FlyBase **stock(s)** it derives from via a multivalued
`stock` slot (`FlyBase:FBst…`), driven by `sample_build.stock_map` in config (stock
ids resolved from the paper against FlyBase Chado,
`psql -h chado.flybase.org -U flybase flybase`). Stocks are preferred over alleles,
and a genuinely **pooled** sample links **all** applicable stocks.

The link uses **`BAO:0095000` "is derived from"** (an object property; BAO is already
imported for the assay method). It is undefined in BAO, but reads correctly and
avoids `RO:0001000` derives_from's strict "source ceases to exist" clause, which is
wrong for a persistent stock. Emitted as an IRI object in flat RDF (`BAO:0095000` →
FBst IRI) and as `ObjectPropertyAssertion(BAO:0095000 …)` in OWL.

**Strain (`strain`).** A stock is where the animals came from; a FlyBase strain (FBsn) is
what they are genetically (curator 2026-11-02). Strains outlast stocks (two of
Kurmangaliyev's DGRP stocks have been dropped from FlyBase; their strains are current),
carry the line's biology (origin, DGRP genome data), and join samples of one line across
studies whichever centre supplied the flies. So a Sample links, by the same
`BAO:0095000`:
- the strain wherever FlyBase has one for the line (`sample_build.strain`, common to
  every sample, or `strain_map`, per group / genotype as `stock_map`);
- the stock as well where the paper names one;
- the strain alone where no stock is named (e.g. Canton-S, FBsn0000274) or FlyBase has
  dropped the stock.

FlyBase links a strain to its centre stocks by strainprop `derived_stock_strain_<centre>`;
`scripts/flybase_stock_strains.py FBst…` lists the strains for stocks, and `--name`
looks strains up by name (for a dropped stock or an unnamed one). Lines without a FlyBase
strain (e.g. w[1118]) link the stock only. Where the paper's line is a centre variant
FlyBase records separately (e.g. Canton S (B), maybe BDSC-CS-B FBsn0001780) but no
centre is named, the plain strain is linked.

**Genotype (`genotype_includes`).** A stock link fits samples taken from a defined stock
or strain (Canton-S, w1118, DGRP lines). Samples from a **cross** (e.g. a split-GAL4
driver x a UAS effector) instead link the FlyBase **genetic entities** in the animals'
genotype (curator 2026-10-16): the split-GAL4 combination (FBco), and alleles /
transgenic constructs / insertions (FBal / FBtp / FBti) where the paper identifies them,
via GENO **`GENO:0000222` has_genotype** ("a relationship that holds between a biological
entity and some level of genetic variation present in its genome", covering biospecimens
and any genetic variation component of a genotype). These entities are classes in VFB
(e.g. FBco0000215 is an *intersectional expression pattern* with `has_hemidriver` edges
to its FBal hemidrivers), so the link is a class expression:
`ClassAssertion(ObjectSomeValuesFrom(GENO:0000222 FlyBase:FBco…) <Sample>)`. Config:
`sample_build.genotype_includes` (GEO: common to every sample) or
`genotype_includes_map` (ArrayExpress: per genotype, like `stock_map`). The driver's own
stock is not linked as well: it would be only half the genotype.

Which entities: what FlyBase curated for the paper is the starting point —
`scripts/flybase_pub_entities.py --fbrf FBrf…` lists the paper's FBco / FBal / FBti /
FBtp / FBst from Chado (`feature_pub`) and marks those already in VFB. Check it against
the paper: FlyBase also curates lines used only in other experiments, and may not link
everything in the sequenced genotypes; unambiguous entities it did not link are added
(e.g. a tub-GAL80ts the paper names), ambiguous ones (several constructs under one name)
are left out. Entities not yet in VFB are linked anyway (FlyBase IRIs; imported later).
Level: split combinations as FBco; otherwise **alleles (FBal) for now** — a later
retrofit to insertions (FBti), which the Alliance may favour, is possible (curator
2026-10-17).

## Expression statistics

Computed **the way FlyBase did** (fuzzy-onions `summarise_expression`; FlyBase SOP)
by `vfb_scrnaseq.stats` (`scripts/build_expression.py`). Per cluster × gene:

- `expression_extent` = cells expressing (value > 0) / total cells in cluster —
  **normalisation-invariant, so exact**.
- `expression_level` = **mean over *expressing cells only*** (Σ / n_expressing),
  NOT over all cells (the detail scanpy's default gets wrong).
- **Normalisation**: SOP uses the SCEA *Normalised Counts* table; we replicate the
  *method* with **CPM** (linear) for every dataset (curator decision 2026-10-14) —
  `level` cannot be SCEA-identical, but extent is exact.
- **Filter**: `extent > 0.2` (from the old repo's `process_metadata.py`);
  `Cluster.total_gene_count` (any expression) vs `filtered_gene_count` (> 0.2).
  The Dataset's counts are genes with any expression / extent > 0.2 in at least one
  cluster, held clusters included (they measure what the experiment detected), so
  the filtered count can exceed the distinct genes in `expression.tsv`.

**Compute**: two chunked streaming passes over the 1 GB 10x `.mtx.gz` (cell totals
for CPM, then per-cluster×gene sums via `bincount`) — dense accumulators genes×clusters
only, ~95 s, low memory. The matrix lives in `.cache/` (gitignored).

**h5ad source** (`expression.source: h5ad`; the Fly Cell Atlas): the authors' per-analysis
files hold *normalised* values, not counts. One file per Clustering is read in one
chunked pass (`ingest_h5ad.iter_matrix`: dense, CSR or CSC; `raw` when present, as
the main `X` may be scaled highly-variable genes only), and `expression.values` converts
back to CPM — `log1p_cp10k` (log(counts per 10k + 1)) → (eˣ − 1) × 100, `log2_cpm1`
(log2(CPM + 1)) → 2ˣ − 1. The build checks the conversion: the median cell must sum to
1e6 CPM and none above (cells may sum lower where the authors normalised before dropping
genes, e.g. FCA Smart-seq2 dilp2IPC; those values are still CPM). A cell's cluster is
`<clustering>_<annotation>` (or the clustering's `fixed_annotation`), and cluster
sizes must equal `cell_type_annotations.json`. Files may carry different gene sets; a
gene a file lacks is unexpressed in its clusters. `expression.gzip_tsv: true` writes
`expression.tsv.gz` (deterministic gzip) for datasets too large to commit plain.

**Scale & outputs** (Kurmangaliyev, main + early: 17,556 genes, 222k cells → **686,568
rows** after the filter):
- `projects/<p>/expression.tsv` — filtered rows, plain/diffable, **committed** (~40 MB;
  `expression.tsv.gz` with `gzip_tsv`).
- `projects/<p>/expression_report.md` — per-cluster cells + total/filtered gene counts.
- `expression/vfb_scRNAseq_expression_<project>.owl.gz` — **committed, loadable**
  (~16 MB; one annotated `expresses` axiom per row).
- `total/filtered_gene_count` also set on the `Cluster` and `Dataset` entities in the
  metadata OWL.

**Release layout.** The VFB-loadable OWL is aggregated across projects in two
top-level folders so the loader picks them up from one place (mirrors the old
repo's `metadata_release_files/` + `expression_data/`):
`metadata/vfb_scRNAseq_metadata_<project>.owl` (dataset metadata) and
`expression/vfb_scRNAseq_expression_<project>.owl.gz` (expression). The build
scripts write there directly; per-project dirs keep only the
intermediates/diffables (`.ttl`, `.ofn`, `expression.tsv`, report, counts).
`scripts/emit_expression_owl.py` re-emits the expression OWL from the committed
`expression.tsv` when only its rendering changes (no matrices needed).

**Publishing to VFB (manual).** VFB reads the files from its OWL server, not from
this repo. `scripts/release_files.py <dir>` writes the published set:
`VFB_scRNAseq_metadata_<project>.owl` (loaded into the main graph by
vfb-pipeline-collectdata's `VFB_scRNAseq_metadata_*` pattern) and
`VFB_scRNAseq_exp_<project>.owl`, unzipped (side-loaded as edges only by
vfb-pipeline-dumps' `VFB_scRNAseq_exp_*.owl`, which the cluster's data release copies
from the OWL server), plus `release_manifest.tsv`. Every project needs both files.
The vfb-k8s `scrnaseq-publish` workflow, run on demand, clones `main`, runs the script
into a staging folder, checks it against the manifest, removes the previous
`VFB_scRNAseq_*` dataset files (the old FBlc ones included) and moves the new set into
place; it also copies the gene-annotations repo's committed `VFB_scRNAseq_genes.owl`.
The script uses the standard library only, so it runs from a plain clone.

**Emission — efficient, NOT linkml-owl.** linkml-owl renders *and re-parses* the
template per row (~1.4 ms/row → ~14 min / ~3 GB at this scale). Instead we render
the schema's `gene` `owl.template` per row (Jinja) straight to one `.ofn` (~0.6 s),
then a single `robot convert` → `.owl` → gzip (~30 s total). linkml-owl is kept for
the *metadata* (small). NB the `gene` template was fixed for the modern
`py-horned-owl` backend (quoted/typed literals, `xsd:` prefix); gene fillers are
`FlyBase:FBgn…` CURIEs.

**Gene id currency.** Gene ids are published with the data (GEO features file), so
some are no longer current FlyBase genes. `scripts/update_gene_ids.py` queries FlyBase
Chado (`psql -h chado.flybase.org -U flybase flybase`; a current gene's FlyBase
dbxrefs list its own FBgn as current and the retired FBgns it absorbed as non-current)
and writes a committed `projects/<p>/gene_id_map.tsv`, which the expression build
applies (`expression.gene_id_map`) as the matrix streams. The table header records
the FlyBase release (read from the flybase.org homepage, e.g. "FB2026_03, released
September 17, 2026" — the website and Chado are updated together) and Chado's
last-modified date (the release's data freeze).

**h5ad projects are keyed by gene symbol** (the matrix's gene names). A symbol takes
the FBgn given in the authors' files (`var`/`raw.var` column `ID`, pooled over the
project's files and `expression.gene_ids_from` projects) and is mapped as below; a
symbol with no FBgn is looked up by name among *D. melanogaster* genes: a current
symbol → that gene; else a synonym of exactly one gene → that gene; a synonym of
several genes (**ambiguous**) or of none (**unmatched**) → dropped.

Matrices from other sources are keyed the same way when their features are not FBgns:
`expression.features_keyed_by: symbol` for symbols only (Özel, Konstantinides, Allen,
Calderon; FBgns from `gene_ids_from` projects first), or `annotation_id` for FlyBase
annotation ids such as `Dmel_CG17636` from an NCBI GenBank reference
(`annotation_id_prefix: Dmel_` stripped; Chado's FlyBase Annotation IDs dbxref gives the
gene; Mokashi, Baker).

Mapping rules:

- **secondary** id of one current gene → that gene (and its current symbol);
- **merge** (several input ids → one current gene) → counts summed per cell before
  extent/level, so a cell expressing both is counted once. Summing is safe because the
  count pipelines assign each read to at most one gene (a read on overlapping models
  is discarded, not counted twice). Checked 2026-11-10 on every project at FB2026_03:
  no merged pair has identical values in any cell with expression; the pairs whose
  models overlap completely (CG30497 / CG45093, stg1 / CG11566) are zero in every
  cell. Bulk TPM differs (vfb-EPseq-ontology): TPM estimation shares reads between
  overlapping models, so there identical rows count once and a merge with differing
  rows is dropped. `scripts/check_merged_genes.py` (`--project` / `--all`; reads the
  matrices in `.cache`, so not in CI) compares each merged gene's inputs cell by cell
  and fails on a pair with expression and identical values: run it for a new dataset
  and after a FlyBase release changes the merges, and if it fails, treat that gene as
  EPseq does;
- **split** (one retired id → several current genes) → dropped, since the reads
  can't be attributed (curator decision); **withdrawn** → dropped.

As of FB2026_03: Davie 132 secondary (5 merges), 5 splits, 1 withdrawn; Kurmangaliyev
86 secondary (3 merges), 1 split, 1 withdrawn; symbols refreshed for every gene (FCA:
see *Fly Cell Atlas*, expression). The
Chado result agreed with FlyBase's `fbgn_annotation_ID_fb_2026_03.tsv` for every
secondary/withdrawn id. Re-run the script (and the expression build) to move to a
later FlyBase release; the weekly release check opens a reminder issue when one is out
(see *Continuous integration*).

## Worked example

`projects/kurmangaliyev_2020/` — Kurmangaliyev et al. 2020, *Drosophila* visual
system developmental atlas
([GSE156455](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156455),
DOI `10.1016/j.neuron.2020.10.006`, PMID 33125872). 36 GSM samples
(GSM4731869–GSM4731904) across DGRP + w1118 strains and pupal timepoints
(24/48/72h) + adult. Chosen as a good FBbt-mapping stress test: canonical
optic-lobe types (T4/T5, lamina monopolar L1–L5, medulla neurons) map cleanly,
while marker- and temporal-stage labels exercise the human-review path.

Structure confirmed by `ingest.fetch_series("GSE156455")`:

- **36 samples**, each with `BioSample` (SAMN…) and `SRA` (SRX…) resolved;
  platform `GPL25244`, BioProject `PRJNA658010`, SRA study `SRP278058`.
- **Sparse characteristics:** only `tissue` (optic lobes) and `age` — **no sex** in
  GEO; set to female from the paper (`sample_build.sex`).
- **Stocks and strains:** w1118 samples link BDSC 5905 (FBst0005905; no FlyBase
  strain). The pooled DGRP samples link the 35 DGRP lines' strains (FBsn) and 33 of
  their stocks: DGRP-28 and DGRP-383's stocks (FBst0028124, FBst0028190) are no longer
  in FlyBase, so those lines link their strains only.
- **Stages are APF time windows** (`0-96h`, `24h`, `48h`, `72h`, `96h APF`) →
  map to FBdv pupal stages.
- **Two sub-datasets, `early` and `main`**, in the supplementary files:
  `matrix_{early,main}.mtx.gz` (MatrixMarket — the FlyBase/fuzzy-onions format),
  `barcodes_*`, `features_*`, and `metadata_{early,main}.tsv.gz`.
- **Cluster labels:** the `metadata_*.tsv.gz` files hold per-cell cluster /
  cell-type assignments at three granularity levels — `class` (4: N/G/C/R),
  `type` (187 in `main`), `subtype` (196 in `main`). The `early` subset is mostly
  provisional `x*` clusters.

**First annotation pass** (since extended: the `early` dataset was added in the
2026-10 regeneration below, 306 entries in all): scope = **`main`** subset only; granularity =
**`subtype`** (the finest resolved identity; `type`/`class` retained as grouping).
`scripts/build_annotations_from_geo.py` derives
`projects/kurmangaliyev_2020/cell_type_annotations.json` from the GEO metadata —
196 subtype annotations, each with `cell_number`, parent `type`, `class`, and the
`timepoints` it appears at (193,727 cells total).

**Label provenance policy:** take cluster labels from the **most authoritative
machine-readable source**, and use the other source to validate.

- *Preferred when present:* clean supplementary tables (curated, human-authored
  naming), validated against the GEO `metadata_*.tsv.gz` label set.
- *When the supp is figures-only* (as for Kurmangaliyev — the PDF has no
  spreadsheets), this **inverts**: the GEO `metadata_*.tsv.gz` is the authoritative
  label source, and the **paper PDF** is the description/validation source.

The GEO metadata wins here on the merits, not just as a fallback: it is
machine-readable, carries named types at multiple granularity levels, is the
*corrected* version (the README documents the T4c/T4d label-swap fix that PDF
figures may predate), and yields per-cluster cell counts (`cell_number`) directly.
Either way, mismatches are **flagged for review**, never silently resolved.

## Continuous integration

`.github/workflows/ci.yml` runs on every PR and push to `main` (offline, ~seconds):
`pytest`; `scripts/validate_project_files.py`, which feeds every committed mapping /
type_mapping / term-request / provenance / samples file through the same
`.claude/hooks/check_*.py` validators Claude Code uses on write (hand edits otherwise
bypass them); `scripts/check_mapping_tsv.py`, which fails if a `mapping.tsv` no
longer matches what `collate_mapping.py` would produce; `scripts/check_generic_types.py`,
which fails if a loaded cluster is typed only as cell or neuron; `scripts/check_sources.py`,
which fails if a provenance.json disagrees with its config (publication title and ids,
dataset accession and BioProject) or its summary's numbers with expression_report.md;
and `scripts/write_fbgn_list.py
--check`, which fails if `expression/FBgn_list.txt` no longer lists the expression
tables' genes; `scripts/write_flybase_entity_list.py --check` likewise for
`metadata/FlyBase_entity_list.txt`; and `scripts/check_entity_links.py`, which fails
if any entity in the metadata OWL lacks a link it should have (*Entity links*).

`.github/workflows/fbbt-release-check.yml` runs weekly (and on demand).
`scripts/check_fbbt_release.py` compares OLS's current FBbt release with the one
recorded in `checks/fbbt_last_checked.json` and only when it is newer re-verifies
every project's FBbt terms (current, non-obsolete, label unchanged) against that
release's `fbbt-simple.obo`, downloaded once from its versioned PURL (not one OLS query
per term). Requests to OLS, the PURL and GitHub are retried on server errors and
timeouts. On success the
record is updated and committed by the workflow; on failure the job fails and the
record is kept, so the next run re-checks.

The same run follows up **pending FBbt term requests** (`checks/pending_fbbt_requests.json`:
FBbt issue, requested labels, clusters waiting on them). A request whose FBbt issue was
closed on or before the new release's date is taken to be in that release: the job
opens a reminder issue in this repo listing the clusters to re-map (with the new term
ids where the requested labels are found in the release, and the closing reason if not
"completed"), and marks the request `released` so it is reported once. A request closed
after the release waits for the next one.

It also checks **FlyBase releases** (`scripts/check_flybase_release.py`). When flybase.org
reports a release newer than the one recorded in `checks/flybase_release_check.json`, it
opens one issue in this repo for the release (each release is handled once), covering this
repo and vfb-EPseq-ontology (read from its `main` on GitHub):

1. **Gene ids:** each project's input gene ids (or symbols) whose `gene_id_map.tsv` is at an
   older release are re-classified against FlyBase Chado (the committed maps list them, so no
   source files are needed); the issue gives the counts of changed ids and symbols and the
   commands to update the projects that changed (`update_gene_ids.py` →
   `check_merged_genes.py` → `build_expression.py` → `build_rdf.py`; EPseq's
   `update_gene_ids.py` → `build.py`).
2. **FlyBase ids:** every FlyBase id in the built metadata files (alleles, constructs,
   insertions, split combinations, stocks, strains, pubs, and the parts of `VFBexp_` driver
   class ids) is looked up in Chado (`src/vfb_scrnaseq/flybase_ids.py`); obsolete, missing or
   replaced ids are listed with the files that use them.
3. **FBdv and FBcv terms** in the metadata files are checked against those ontologies'
   current releases (obsolete terms listed with replaced_by / consider).
4. **Release checklist:** the vfb-scRNAseq-gene-annotations release, after replacing its
   FlyBase files (the gene groups OBO by hand from FlyBase svn, which needs a login; the
   gene/transcript, GO and gene group files with `make fb_downloads`), then `genes-publish`
   (the genes file), and `scrnaseq-publish` / `epseq-publish` for any rebuilt datasets.

Also weekly, independent of releases: `check_sources_online.py` checks every config's
`source` / `dataset` against PubMed (title, DOI, PMCID, year, first author, journal),
FlyBase Chado (the FBrf links the PMID and has the title) and GEO (BioProject,
platforms, PMID), and fails the job on a mismatch. It found Park 2025's preprint title
used with the Neuron paper's ids (so in the Dataset description) and Calderon 2022's
SuperSeries BioProject (2026-12-10).

The issue is opened even when nothing changed, because the gene annotations need a release
for each FlyBase release (labels, synonyms, GO and gene group annotations). Network calls are
retried; a check that still cannot run (Chado or GitHub unreachable) is named in the issue.
The full rebuild is not automated (it needs the GEO matrices / h5ad files and ROBOT).
Not run on PRs: it needs OLS, which is
sometimes unavailable.

### 2026-10 regeneration under the general curation rules

The main dataset already had one row per author cluster: the paper's clustering
"revealed 196 transcriptionally distinct cell populations", which are the 196
`subtype` values; `type` only groups them (T4/T5 matched eight clusters; Dm3 and Tm9
two each). Its clusters, mappings and ids are unchanged; its labels now carry the
clustering prefix (`main_L1`, alongside `early_L1`), with the registry keys renamed so
every cluster kept its VFBseq id. The DGRP samples stay as the GEO-based pooled
samples (`DGRP_All_A/B`): the per-animal samples recovered by demultiplexing (3
animals × 9 timepoints × 2 rounds) are not modelled separately — curator decision;
clusters span timepoints and genotypes regardless. Added:

- **The early dataset (0–24h APF)** — the authors' separate clustering of 0/12/24h
  APF cells (GEO `metadata_early` / `matrix_early`; 24h cells are in both datasets) —
  as 110 Clusters of the existing `early` Clustering (`early_<cluster>`): 28 named
  clusters mapped to **immature** FBbt terms (these are developing neurons; unsplit
  T4.T5 / Dm3 / Tm9 / R1.6 / R7.8 map to the immature group or nearest parent), 20
  numbered N/G clusters with early anchors (N → *immature adult optic lobe neuron*;
  G → *glial cell*, as FBbt has no immature optic-lobe glia term), 62 held (class `x`
  = unresolved, and class C).
- **Held clusters not loaded (2026-10-14):** the 74 held clusters (12 main class C,
  62 early) are left out of the build; 232 Clusters are loaded (184 main, 48 early).
- **Cross-check against the old FlyBase/SCEA load (FBlc0006237)** during review:
  183 of 184 comparable main clusters agreed (crosswalk since removed).

## Second project: Davie 2018

`projects/davie_2018/` — Davie et al. 2018, *A Single-Cell Transcriptome Atlas of
the Aging Drosophila Brain* (Cell; GSE107451, PMID 29909982, FBrf0239740). Already
in VFB from the old FlyBase/SCEA mechanism (`FBlc0006090`, SCEA `E-CURD-91`,
59 clusters); rebuilt here from GEO. Curator decisions:

- **Scope: the 57K 10x set only** — the paper's stringently filtered atlas, 26 runs
  (12 DGRP-551 + 14 w1118, adults 0–50 days). The rest of GSE107451 (157K lenient
  set, Drop-seq, SMART-seq2/CEL-seq2 on R23E10 cells, bulk) is excluded by the
  `title_pattern` regex. One GSM = one replicate = one library, so Sample:Assay 1:1.
- **One row per author cluster, never merged by cell type.** Curators annotate the
  clusters the authors defined; two clusters of the same type stay two Clusters with
  the same FBbt term (unlike the old SCEA load, which merged by type). The relation
  is *composed primarily of* (RO:0002473), so not every cell need be of the type.
  Seven Clusterings, built by `projects/davie_2018/build_clusters.py`:
  the 87 res-2.0 clusters (Table S2's "87 initial clusters"); the 5 res-8.0 clusters
  Table S2 annotates; the authors' sub-clusterings of res-2.0 clusters 20, 27, 42 and
  64; and the named groups of the neuropeptide re-clustering (Figure 2K) — 125
  Clusters. res-2.0/res-8.0 membership comes from GEO's `res.2`/`res.8` columns;
  sub-cluster membership (no id column in GEO) from the authors' per-cell
  `annotation`. A cell is in one cluster per Clustering, so expression stats are
  computed per Clustering from a barcode→cluster membership file.
- **Sub-clusters are *part of* their parent cluster.** The 18 clusters of the four
  sub-clusterings carry `parent_cluster` (schema slot on `Cluster`, BFO:0000050
  *part of*, the same predicate as Cluster→Clustering) pointing at the res-2.0
  cluster the authors re-clustered — nested by construction. res-8.0 clusters and
  the neuropeptide groups are not given a parent: res-8.0 is an independent
  resolution (its overlap with res-2.0 is empirical, not an author statement) and the
  neuropeptide groups draw cells from many res-2.0 clusters.
- **Typing from the authors, not re-analysis.** Each cluster takes the authors' GEO
  annotation (a sub-clustered res-2.0 cluster takes its Table S2 parent call). Table
  S2 is recorded per cluster (`s2_annotation`); where it makes a different call the
  cluster carries `author_conflict` and `verification_needed` (14 clusters). Mapping
  takes the authors' type at face value — no downgrading on our own reading of
  markers, cell counts or contamination; a grouped call ("Pm1/Pm2") maps to the
  common parent. Type-level mappings live in `type_mapping/` and are copied per
  cluster into `mapping/`.
- **Numbered clusters held.** No author class exists, so there is no broad anchor;
  clusters the authors left numbered are `unannotated` and held
  (`hold_unidentified: true`). With the one named type lacking a term (Hsp), 43
  clusters are held and not loaded; 82 Clusters are loaded.
- **Fresh VFBseq ids, no FBlc link.** Retiring the old load is handled outside
  this repo. The old FBbt assignments were used as a cross-check during review
  (crosswalked to the authors' types by name + cell count; since removed).
- **Sex mixed** (20 female + 20 male brains per run); **stocks** FBst0055026
  (DGRP-551, BDSC 55026) and FBst0003605 (w[1118], BDSC 3605), from the Key
  Resources Table via Chado; DGRP-551 also links its strain FBsn0000297 (w[1118] has
  none); stages = FBdv "day N of adulthood".
- Evidence for reports: the open-access JATS full text (PMC6086935) in the local
  index, plus Tables S2 (annotation method + references per cluster) and S3
  (markers per res-2.0 cluster) joined per author type in `supp_evidence.json`;
  reports are per author type (`reports/<type>.md`).

## Adding a new dataset

A checklist; each step's details are in the sections above. Nothing is loaded into
VFB until the release files are merged, so ids can still change during review.

1. **Scope with the curator first:** which part of the series (matrices / subsets),
   which author clusterings, where the authors' cluster labels live (GEO metadata,
   supplementary tables), whether the dataset was in the old FlyBase/SCEA load. For a
   dataset in the Single Cell Expression Atlas, check its FTP folder's
   `<acc>.cells.txt` first: it is the authors' complete per-cell table (clusters and
   labels); the experiment-design download covers only the cells SCEA's reprocessing kept.
2. **`projects/<name>/config.yaml`:** `source` (DOI, PMID, FBrf fallback; check with
   `check_sources_online.py --project <name>`: title, ids, year, first author and
   journal against PubMed, FlyBase and GEO; `fbrf_pending: true` while the FBrf is not
   yet in a FlyBase release),
   `dataset` (GEO / BioProject / SRA, or ArrayExpress), `sample_build` (GEO: title
   pattern, `sample_groups`, sex, stocks from the paper's Key Resources Table resolved in FlyBase
   Chado, `age_map` → FBdv stage + FBbt tissue, `tissue_map` when one series has
   several tissues, clusterings (each must select the Samples its cells came from:
   `sample_ids`, `all_samples`, or `sample_tissue_raw` / `sample_age`, from the
   authors' per-cell data where they exist; see *Clustering → Samples*); the title
   regex's `set` group is optional;
   `title_stages` for a more specific stage recorded in GSM titles; `tissue_labels` for
   the tissue shown in Sample labels; `age` for the paper's age when GEO records none; `stock` for a stock common to every
   sample, or `genotype_includes` for the genetic entities of a cross, found with
   `scripts/flybase_pub_entities.py`); ArrayExpress: also
   `sample_columns`, `assay_column` / `assay_regex`, `sex_column` / `sex_map`,
   `stock_map` / `genotype_includes_map`,
   `sdrf_include`, `sdrf_corrections`; both: `assay_label`, with a `pattern` where a
   Sample has several Assays), `annotation_build` (h5ad obs columns,
   `unannotated_values`), `annotations` (label/class/timepoint
   columns, extra clusterings, prefixes), `unidentified` (rule, held classes, hold reasons,
   class anchors), `expression` (matrix files, extra parts, `features_keyed_by` for
   matrices not keyed by FBgn; or `source: h5ad` with
   `values`, `gene_ids_from`, `gzip_tsv`), and `reuse` (Samples/Assays reused by
   VFBseq id from an already-curated project; see *General curation rules*).
3. **Clusters:** `build_annotations_from_geo.py` (one entry per author cluster;
   the main cluster label must be the authors' cluster, not a merged type). For
   layouts it can't express, a project script writes `cell_type_annotations.json`
   (as `projects/davie_2018/build_clusters.py` does), and a project
   `combine_matrices.py` puts per-library matrices side by side for the expression
   build (cells `<library>_<barcode>`).
   When the authors publish AnnData files (one per analysis), list each as an
   `h5ad` URL on its clustering, fetch with `fetch_h5ad.py` (into `.cache/h5ad/`; gzipped downloads are decompressed, and files the authors stored uncompressed are recompressed with HDF5's own gzip filter — lossless, verified dataset by dataset, read transparently by h5py — `--compress-existing` for files already cached) and
   build with `build_annotations_from_h5ad.py` (`annotation_build` config: the obs
   annotation / author ontology id / broad class / sex columns; `unannotated_values`
   are kept as one flagged entry per analysis, held and so not loaded). `ingest_h5ad.read_obs` reads obs with h5py from the
   old, 0.7 and 0.8+ AnnData layouts.
4. **Samples:** `build_samples_from_geo.py` (GEO) or `build_samples_from_arrayexpress.py`
   (ArrayExpress) → `samples.json`. Once clusters and samples exist, run `build_rdf.py`
   and `pytest`, so the Sample / Assay label-uniqueness test runs before the samples are
   committed.
5. **Paper index:** add the paper (JATS if open access, else PDF) with the
   Atlas-reporter clone (`local-paper-index` skill); keep supplementary tables in
   `projects/<name>/supp/` (gitignored).
6. **Reports:** dispatch `write-cell-type-report` subagents in batches of related
   types.
7. **Mapping:** dispatch `map-clusters-to-fbbt` subagents (the curation rules are in
   the agent); `assign_placeholders.py` for class-anchored unnamed clusters. Check
   that broad-match parents are true ancestors of the members.
   When author types recur across clusterings, map once per type into
   `type_mapping/` and copy per cluster with `expand_type_mappings.py` (config
   `type_mapping.from` lets another project share them, the project's own
   `type_mapping/` taking precedence; `type_mapping.aliases` maps a type to its name
   in that project, e.g. AFCA "epithelial cell_head" → FCA "epithelial cell").
8. **Review:** `collate_mapping.py` → `mapping.tsv` (optionally with a `prior_mapping`
   crosswalk to the old load); curator changes are made in the mapping JSON with a
   `manual_edit` block.
9. **Build:** `update_gene_ids.py` (current FlyBase genes) → `check_merged_genes.py`
   (the counts of genes FlyBase merged can be summed) → `build_rdf.py` (mints
   Cluster ids) → `build_expression.py` →
   `build_rdf.py` again (gene counts) → `verify_mappings.py`.
10. **Record:** `provenance.json` (ontology versions, files + sha256, software,
    models, curator decisions; the publication's title and ids copied from the config
    and the summary's numbers from the build outputs, in code); add the release files to the `metadata/` and
    `expression/` READMEs and the project to README.
11. **Term requests:** only with curator sign-off; add each to
    `checks/pending_fbbt_requests.json`.
12. **Check:** `pytest`, `validate_project_files.py`, `check_mapping_tsv.py`,
    `check_generic_types.py` (no cluster loaded as just cell or neuron),
    `check_sources.py` (provenance agrees with the config and expression_report.md),
    `check_entity_links.py` (every entity links the types it should),
    `write_fbgn_list.py --check` (the FBgn list covers every expressed gene); commit
    in stages on a branch and open a PR against `main` per stage (CI runs the same
    checks): 1 samples, 2 clusters, 3 FBbt mapping (after the curator's review in
    `mapping.tsv`), 4 expression, 5 build, provenance and docs.
13. **VFB site docs:** once the dataset is live on VFB (published and through a data
    release), add it to the VFB2 docs with a PR to
    [VirtualFlyBrain/VFB2](https://github.com/VirtualFlyBrain/VFB2): the Datasets table in
    `content/en/docs/Data/scRNAseq/_index.md` (dataset, id, stage, clusters, genes, study)
    and its row in `content/en/docs/Data/stages.md` (with the stage counts). Update both
    pages too when a dataset is renamed, removed or rebuilt with a different number of
    clusters.

## Fly Cell Atlas (Li et al. 2022)

Science 2022, PMID 35239393, FBrf0252876. Raw data only in ArrayExpress
(E-MTAB-10519 10x, E-MTAB-10628 Smart-seq2); the authors' analyses (annotations with
author-chosen FBbt ids, Leiden clusterings, counts) are h5ad/loom files at
flycellatlas.org. Previously in VFB from the SCEA reprocessing (FBlc0003846 / 4307 /
4785: SCEA's own cell calling, author annotations carried over, split by sex).

Curator decisions (2026-10-07):
- **Two projects, one per accession:** `li_2022_fca_10x`, `li_2022_fca_ss2`.
- **Analyses:** the 10x **Stringent** per-tissue analyses (17: 15 dissected tissues +
  whole head + whole body) and **all** Smart-seq2 per-tissue analyses (17: 15 tissues +
  dilp2 IPC + Akh CC). Left out: Relaxed (alternative filtering of the same cells),
  10x+SS2 Integrated (no head/body; mixing technologies would distort expression),
  cross-tissue (no finer neural/glial types — only hemocytes gained finer groups) and
  "All" (re-clustering of the same cells).
- **Unit:** one Cluster per author annotation per tissue analysis. FCA cell types were
  annotated by consensus across Leiden resolutions 0.8-8 ("a transcriptomic cluster
  detected at any clustering resolution"), so no single Leiden resolution matches the
  annotation; the (analysis, annotation) group is the authors' unit.
- **Samples:** 10x Sample = author sample (SDRF Extract Name = h5ad `sample_id`; 61),
  Assay = 10x library (160); Smart-seq2 Sample = tissue × sex × genotype × age (31),
  Assay = sorted plate (35). Tissue and sex follow the authors' SDRF annotation, not
  the drivers (e.g. oenocytes sorted with PromE800-GAL4 are "thorax" in 10x and
  "abdominal segment element" in Smart-seq2, as recorded). Samples overlap their
  tissues: "body" = adult postcephalic region (FBbt:00059181); "male reproductive
  gland" = accessory gland + ejaculatory duct + ejaculatory bulb. The supplement gives
  only one stock number (UAS-lamGFP, FBst0007378, a parent of the fat body and trachea
  crosses), none for w1118. The GAL4 > UAS samples are crosses, so they link the genetic
  entities instead of that stock (`genotype_includes_map`; curator 2026-10-17): FlyBase's
  alleles for the paper (`scripts/flybase_pub_entities.py --fbrf FBrf0252876`), i.e.
  Scer\GAL4[Cg.PU], [btl.PS], [Desat1.PB] (PromE800), [Drip-MI00887-TG4.0],
  [Ilp2.215-1] (dilp2) and [Akh.PL], Lam[UAS.GFP], plus tub-GAL80ts in the trachea cross
  (Scer\GAL80[ts.alphaTub84B], FBal0147425; in the supplement, not linked by FlyBase).
  UAS-nlsGFP (several constructs) and UAS-unc84GFP (not in FlyBase) are not linked.
  Fat body age: the SDRF says 3 days, the supplement 5 (all tissues are 5-day adults
  except male reproductive gland and testis, with stated reasons) — treated as an
  ArrayExpress error and corrected via `sdrf_corrections` (noted on the Samples).
- **Mapping:** the authors' FBbt ids as a first pass, upgraded where a better term now
  exists (adult-specific, or new terms for "Manual Annotation" types).
- **10x annotations** (`annotation` obs column of each Stringent h5ad; 370 entries,
  506,660 cells): the author ontology id (FBbt, several FBbt, or "Manual Annotation")
  is kept as `author_ontology_id` for the mapping step. Each analysis's "unannotated"
  (`leftover`) and "artefact" cells are one held entry each, not loaded. `R_annotation` (transferred relaxed
  label) is not used.
- **Smart-seq2 has no author clusters:** cells were typed one by one by a logistic-
  regression classifier trained on the 10x annotation (supplement, "Annotating
  Smart-Seq2 data"); the h5ad/loom carry only `transf_annotation` (235 tissue x label
  groups, many < 10 cells) and dilp2 IPC / Akh CC carry no annotation at all.
  Curator decision (2026-10-08): the predictions are the authors' typing, so each
  (tissue, predicted type) is a Cluster with `membership: label_transfer` (237 entries
  in all, 9,892 cells); "unknown" (`unassigned`) / "artefact" are held, not loaded. Author FBbt ids are copied
  from the same 10x tissue (`author_ontology_from`). dilp2 IPC and Akh CC are one
  Cluster each (`fixed_annotation`, `membership: sorted`), typed from the authors'
  sample description. Such Clusters are named "<type> cells, predicted / sorted (...)"
  and carry a `title` (IAO:0000115) saying they are not transcriptomic clusters.
- **Mapping (stage 3, FBbt 2026-10-01):** once per author type (252 types) in
  `li_2022_fca_10x/type_mapping/`, copied to every cluster of both projects by
  `expand_type_mappings.py`. 135 types with a single current author FBbt cell term were
  confirmed by script (`confirm_author_terms.py`: the author term, or its 'adult X'
  variant — 22 upgraded); the other 117 (no author term, several terms, tissue/organ or
  obsolete terms, stage-qualified labels) got reports and `map-clusters-to-fbbt`
  agents. Curator rules (2026-10-08): **cell-level terms only** — a tissue/organ author
  term maps to its cell-level equivalent, else the cluster is held; **no narrowing by
  dissected tissue** — generic types map at the authors' level in every tissue (refined
  2026-10-16: narrowed where the tissue makes the term exact — head fat body → *adult
  pericerebral fat cell*, body cell body glia → *adult VNC cell body glial cell*; the fat
  mappings were revisited after FBbt #2218, a review of the adult fat terms, was released
  in FBbt 2026-11-02: each non-head tissue's fat cluster narrowed by the dissection, per
  *General curation rules*, curator 2026-11-04).
  11 types are held (no adequate cell term; not loaded); 5 curator edits (`manual_edit`),
  plus the fat narrowings (10 in 10x, 8 in Smart-seq2, AFCA body). Haltere *neuron of
  haltere* re-mapped from *adult neuron* to *adult PNS neuron* (broad; the haltere has no
  CNS), and the fat body / oenocyte / trachea *adult neuron* clusters kept as published
  exceptions to `check_generic_types.py` (curator 2026-12-10).
- **Expression (stage 4):** from the same h5ad files, as CPM. 10x: each file's `raw.X`
  (all retained genes, log(counts per 10k + 1)); the main `X` is scaled HVGs only.
  Smart-seq2: `X` (all genes, log2(CPM + 1)). Genes keyed by symbol: FBgn from the 10x
  files' `ID` column (the leg file's raw IDs are undecodable; the Smart-seq2 files have
  none, so both take the other files' ids), the rest by symbol in Chado (FB2026_03):
  10x 16,270 current, 80 secondary, 15 synonym, 1 split; Smart-seq2 16,203 current,
  79 secondary, 26 synonym, 1 split, 2 unmatched (an unnamed gene and snRNA:U3).
  Held clusters get no expression rows; their cells still count towards the
  dataset-level gene counts. 10x: 16,363
  genes × 506,660 cells, 335 loaded clusters (35 held, 132,493 cells), 512,215 rows;
  Smart-seq2: 16,306 genes × 9,892 cells, 211 loaded clusters (26 held, 2,552 cells),
  426,111 rows.
  `expression.tsv.gz` is committed gzipped (too large otherwise).
- **Build (stage 5):** `build_rdf.py` for both projects (10x: 1 Dataset, 61 Samples,
  160 Assays, 17 Clusterings, 335 Clusters; Smart-seq2: 31 Samples, 35 Assays, 17
  Clusterings, 211 Clusters; held entries not loaded); publication FBrf0252876 from VFB production;
  `verify_mappings.py` OK (190 and 109 distinct FBbt terms), and every FBbt/FBdv/FBcv
  term on Samples, Assays and the Dataset checked current (FBdv 2026-09-30, FBcv
  2026-10-01). Recorded in each project's `provenance.json`.

## Aging Fly Cell Atlas (Lu et al. 2023)

Science 2023, PMID 37319212, FBrf0256843; GEO GSE218661 (`lu_2023_afca`). Whole head
and body, male and female, single-nucleus 10x, flies F1 of female W1118 × male Oregon R
(no stock numbers given). Replaces the old FlyBase/SCEA load FBlc0006422
(`scRNAseq_2023_AFCA`: per-age re-analyses with head and body merged and clusters
merged by type — D30 FBlc0006423, D50 FBlc0006887, D70 FBlc0007347, ~95–99 clusters
each, plus female/male sub-datasets), with fresh VFBseq ids; its type-level FBbt
assignments are a mapping cross-check only. Licence CC-BY-4.0. Curator decisions
2026-10-15.

- **New vs reused data.** GEO holds the new 30/50/70-day data: 72 GSMs (head/body ×
  sex × age × 6), each its own sample with one 10x library (the paper: "each age group
  had 12 samples with 6 females and 6 males"; heads and bodies processed separately).
  The 5-day data are the FCA's ("5d samples are from the FCA"): every 5-day cell in the
  authors' h5ad files is an FCA 10x Stringent Head / Body cell (same barcode and
  library, 100,311 head + 96,594 body; the files even carry the FCA annotation,
  identical to ours). So the 26 FCA head/body Samples (FCA1, FCA4–15; FCA2, FCA16–27)
  and their Assays are **reused** from `li_2022_fca_10x` by VFBseq id (config `reuse`),
  not re-minted — the first use of the entity-reuse rule.
- **Clusterings / Clusters are new.** The authors co-clustered the new ages with the
  5-day cells and re-annotated them all (`afca_annotation`: 91 head, 73 body types),
  so AFCA head and body are new Clusterings whose Clusters are the authors' types
  over all ages (not split by age; age stays on the Samples). The annotation differs
  from the FCA's for 23% of head / 36% of body 5-day cells (renamed with a tissue
  suffix, split, newly typed, a few moved), so a 5-day cell is in one FCA and one AFCA
  cluster. Each Clustering links (`associated_sample_for_clustering`) to its
  36 new and 13 reused Samples.
- **Samples (stage 1):** `build_samples_from_geo.py` — 72 Samples / 72 Assays; stage
  day 30 / 50 / 70 of adulthood (FBdv:00007105 / 00007125 / 0010010); tissue head →
  *adult head*, body → *adult postcephalic region* (as for the FCA); sex from GEO.
- **Clusters (stage 2):** `build_annotations_from_h5ad.py` (files fetched gzipped from
  GEO by `fetch_h5ad.py` and decompressed): one entry per `afca_annotation` type per
  analysis over all ages, 164 in all (91 head, 73 body; 566,254 cells), with the
  authors' broad class and cell counts by sex, age and source (`count_columns`: FCA
  5-day vs AFCA). Held (listed, not loaded): the two "unannotated" groups (`leftover`;
  108,647 head and 6,250 body cells) and "neuron 1"–"neuron 17" (`untyped`, via
  `unidentified.rule`). 145 named types to map; 143 share a name with an FCA type
  (10 of them with a `_head`/`_body` suffix), new: "cyst cell", "seminal vesicle &
  testis epithelia".
- **Mapping (stage 3, FBbt 2026-10-01).** The AFCA labels were transferred from the
  FCA's annotations (preprint methods: from "the body and individual tissues (e.g.,
  gut, wing, leg, testis, ovary, fat body etc)", then checked against markers), so
  each AFCA type takes the FCA's curator-reviewed type-level mapping by name
  (`type_mapping.from: li_2022_fca_10x`): 133 by the same name, 10 `_head`/`_body`
  types by alias to the FCA type (no narrowing by dissected tissue). The two types
  the FCA lacks got reports (`reports/`; the PMC text is only Science's short article,
  so the preprint methods were used) and agent mappings in `lu_2023_afca/type_mapping/`:
  "cyst cell" → *cyst cell of testis* (broad; a grouped call over the FCA testis
  cyst-cell stages) and "seminal vesicle & testis epithelia" → *adult epithelial cell*
  (broad; FBbt has no cell-level term for seminal vesicle epithelium — the FCA held
  "seminal vesicle"). 143 Clusters mapped (130 distinct FBbt terms, all current); held:
  the FCA's no-term types "Poxn neuron" and "female reproductive system", plus the 17
  untyped and 2 leftover entries.
- **Cross-checks.** (1) The old load's terms: 93 of its 100 FBbt terms are used here;
  the 7 others are granularity or newer-term differences (e.g. old *antennal lobe
  projection neuron* vs the adult term now used; generic "neurons"). (2) The 5-day
  cells: where the FCA head/body analysis called an AFCA type's 5-day cells something
  with a different, non-broader FBbt term (≥ 20% of them), listed in
  `fca_5d_conflicts.tsv` (`fca_5d_conflicts.py`; 16 types, e.g. AFCA "T neuron T4/T5"
  whose 5-day cells the FCA called LC17, and R7 vs R8). Information for review only:
  the AFCA label is the authors' typing for these clusters. Most other differences
  are expected — the FCA head/body calls were coarser ("muscle cell", unannotated).
- **Expression (stage 4):** from `X` of the same files (log1p(CP10k), all genes, no
  `raw`) → CPM, as for the FCA 10x. Gene ids: symbols only in the AFCA files, so ids
  from the FCA 10x files' `ID` column (`gene_ids_from`), else Chado by symbol
  (FB2026_03): 15,891 current, 80 secondary, 20 synonym, 1 split; none unmatched.
  15,989 genes × 566,254 cells; 143 Clusters, 133,771 rows (extent > 0.2); held entries
  left out (126,573 cells) but counted in the Dataset's gene counts (total 15,962,
  filtered 5,399). A reused FCA 5-day cell counts towards its AFCA cluster here, as
  the authors grouped it (and towards its FCA cluster in `li_2022_fca_10x`). Checks:
  per-cluster filtered gene counts close to (mostly a little below) the FCA's for
  the same types; markers in place (Rh3/Rh4 in R7, SP in male accessory gland main
  cells, apolpp in fat body; indirect flight muscle led by bt / sls / Zasp52 / up —
  Act88F is below the cutoff in the FCA cluster too).
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 72 Samples, 72 Assays, 2 Clusterings
  (each linked to its 36 new and 13 reused FCA Samples), 143 Clusters; publication
  FBrf0256843 from VFB production; `verify_mappings.py` OK (130 FBbt terms); every
  FBbt/FBdv/FBcv term on Samples, Assays and the Dataset current in OLS (FBdv day 70
  is `FBdv:0010010`). Recorded in `provenance.json`.
- **Author files:** `GSE218661_adata_{head,body}_S_v1.0.h5ad` (no `raw`; `X` = all
  15,992 genes as log1p(CP10k), symbols only); a cell's library is in its name
  (`…_AFCA_female_head_30_S1`, or the FCA sample id). Not annotated: 108,647 head /
  6,250 body cells ("unannotated"); 17 numbered head types "neuron 1"–"neuron 17"
  (new in the paper, unnamed).

## Özel 2021 (optic lobe developmental atlas)

Nature 2021, PMID 33149298, FBrf0247762; GEO GSE142787 (`ozel_2021`). Single-cell 10x
of female Canton-S optic lobes at five pupal stages and in 1-3-day adults. Replaces the
old FlyBase/SCEA load FBlc0005659 (SCEA E-CURD-134, 66 merged clusters) with fresh
VFBseq ids; licence CC-BY-4.0. Curator decisions 2026-10-16.

- **Data.** The authors' processed data are Seurat v3 objects, one per stage (P15,
  P30, P40, P50, P70, adult; ~8 GB compressed) plus an adult-male side analysis
  (not loaded; issue #21). GEO has no per-library matrices. The objects hold raw counts
  (`RNA@counts`) and per-cell metadata: the library, the stage's own unsupervised
  clusters, neural-network predictions and `FinalIdents` (each cell's final identity
  as an adult cluster number). The numbers are named in Supplementary Table 1
  (Nature MOESM4: 261 numbers; 141 named, 7 less confident `*`, 120 numbered only, low
  quality "LQ", 16 merged away). They are read with R (Homebrew `r`; base R reads the
  objects without Seurat) and exported once to `.cache`.
- **Scope (curator).** One Clustering per stage, one Cluster per final identity present
  at that stage (the per-stage unsupervised clusterings are an intermediate step; the
  adult-male analysis is a side analysis). Numbered identities held (`untyped`), LQ held
  (`artefact`); numbered glia (G01, G02, ...) mapped to a glial anchor (*adult optic lobe
  glial cell* for adult; pupal term to be chosen at mapping), as the optic-lobe-only
  dissection makes it exact; less-confident names (`*`) mapped and flagged
  `verification_needed`.
- **Samples (stage 1):** `build_samples_from_geo.py`: 38 Samples / 38 Assays, each GSM
  one 10x library (paper: 15 adult, 5 each P15/P30/P70, 4 each P40/P50). Stages: the
  authors' Pxx is % of pupal development at 25 C, i.e. ~hours APF of the 100 h FBdv pupal
  period, each inside one Bainbridge & Bownes stage by the FBdv definitions: P15 to
  *pupal stage P5* (12.2-18.7 h APF), P30 to *P6* (18.7-32.4 h), P40 to *P7* (32.4-44.3
  h), P50 to *pharate adult stage P8* (44.3-56.6 h), P70 to *P9* (56.6-74.5 h); adults
  ("1-3 days old", all past tanning) to *mature adult stage*, or to *day 1* / *day 3 of
  adulthood* where the authors give the age in the GSM title (`title_stages`; 3 and 4
  libraries; curator 2026-10-16). Tissue as for Kurmangaliyev:
  *embryonic/larval optic lobe* to the pupal stage (P5-P7), *adult optic lobe* from the
  pharate adult stage. Sample labels show the pupal tissue as "optic lobe" (GEO's
  "P70 optic lobe" repeats the stage; `tissue_labels`), replicate ids as in GEO. Sex from GEO (female; 2 adult libraries pooled-sex, unset). No
  stock number is given, so the Canton-S strain (FBsn0000274) alone is linked. Each stage Clustering links its samples
  (`sample_age`).
- **Clusters (stage 2):** `projects/ozel_2021/export_seurat.R` exports each stage's
  object once (Homebrew R; base R reads the objects, `Matrix` the counts; ~1 min per
  stage, <= 3 GB memory) to `.cache/ozel/<stage>/` (raw-count MatrixMarket, symbol
  features, barcodes, the authors' cell metadata). `projects/ozel_2021/build_clusters.py`
  then writes one entry per final identity per stage, named from Supplementary Table 1:
  1,238 entries — P15 217, P30 202, P40 201, P50 203, P70 207, adult 200 (109,743 adult
  cells, as in the paper), and 8 in a seventh Clustering, the authors' P50-only split of
  T4/T5 identities 234 / 235 into T4a-d / T5a-d (261-268; `FinalIdents.T45separate`;
  each a `parent_cluster` sub-cluster of 234 or 235; curator 2026-10-16). Held: 668
  numbered identities (`untyped`), 21 low-quality LQ / G/LQ (`artefact`) and identity 0
  in each stage (cells given no final identity, not in the table; median classifier
  confidence 0.50 vs 0.94; `unassigned`). 543 named entries (110 types) to map, 6-7 per
  stage less confident (`*`); numbered glia G01-G17 carry `class: glia`. The objects hold
  the authors' filtered genes (11,099-12,028 per stage).
- **Mapping (stage 3, FBbt 2026-10-01).** Two type-level sets (curator 2026-10-16:
  immature FBbt terms up to the pupal stage P15-P40, mature from the pharate adult
  stage): `type_mapping/` (P50, P70, adult, P50_T45) and `type_mapping/immature/`
  (`type_mapping.clustering_dirs`). `projects/ozel_2021/confirm_terms.py` writes those
  needing no judgement (159): a type whose name is the exact label / EXACT synonym of
  one FBbt neuron term (abbreviations that mean something else here — LPC, NB, PR —
  excluded); its 'immature X' where FBbt has one, else the most specific ancestor with
  an immature form (broad, `new_term_needed`); TEd / TEv (pupal terms from this paper);
  numbered glia G01-G17 → *adult optic lobe glial cell* (mature; exact for an optic-lobe
  dissection) / *glial cell* (immature; no immature optic lobe glia term). 36 type
  mappings by map-clusters-to-fbbt agents from reports (`reports/`, from the paper
  index and Supplementary Table 1 comments): developmental types (NB → *optic
  neuroblast*, GMC1-3 → *ganglion mother cell*, LPC → *lamina forming neuroblast*
  (synonym "lamina precursor cell"), Im01-12 → the immature form of the types the
  authors attach them to, hedged so `verification_needed`), grouped calls (T4-5a/b,
  T4-5c/d → *T neuron* / *immature T neuron*; Tm5ab → *Tm5*), PR → *eye photoreceptor
  cell* / *eye photoreceptor precursor cell*, Tm9d / Tm9v → *Tm9a* / *Tm9b* (FBbt lists
  Tm9d / Tm9v as their exact synonyms, sourced from this paper). Held for lack of a
  term: Apop (the authors' state call for apoptotic cells of no identity) and LPLC1 /
  LPLC2 at P15-P40 (FBbt has no immature LPLC term, and LPLC is not under *adult optic
  lobe neuron*, so the only immature ancestor is *immature neuron*; held until the
  terms exist, curator 2026-10-16). Result: 508 of 1,238 entries mapped (127 FBbt terms,
  all current); 52 `verification_needed`. Each entry carries the authors' table
  comment (`author_note`, a review column) — the basis of calls such as Im02 "probably
  immature Tm9 neurons".
- **Probable identities from the authors' comments (curator 2026-10-16).** Numbered
  identities whose Supplementary Table 1 comment gives a probable type are mapped,
  unless the comment points to low quality (config `probable_identities`; entries
  flagged `author_confidence: probable (author comment)` and `verification_needed`):
  93 "likely to be LC10c" → *lobula columnar neuron LC10c* (immature stages: *immature
  lobula columnar neuron*); 98 "Very likely to be a LC cell" → *lobula columnar neuron*
  / *immature lobula columnar neuron*; 112 "best match for all kenyon cells ... likely
  good quality" (P70, adult) → *adult Kenyon cell*. Not mapped: 5 and 48 ("might be"
  only), 102 ("could correspond to multiplets"), and those with low-quality features
  (38, 85, 120, G/LQ). 522 of 1,238 entries now mapped (130 FBbt terms). After FBbt #2216 and #2219 (below): 528 (150 terms).
- **Pending FBbt terms (curator 2026-10-16).** The P15-P40 T2 / T2a / T3 clusters waited
  on #2216 (requested for Kurmangaliyev; released in FBbt 2026-11-02 and remapped to
  *immature T2 / T2a / T3 neuron*, 2026-11-04), and the other immature types FBbt lacks
  (C2, C3, LC4, LC6, LC10a/b/d, LC12, LC16, LC17, LLPC1, LPC1, LPLC1, LPLC2, Lawf1,
  Lawf2, Tm5 / Tm5a, and LC10c by a later comment) were requested in FBbt #2219; both are tracked in
  `checks/pending_fbbt_requests.json` (the weekly check reminds when released). #2219 was
  released in FBbt 2026-11-02 and the P15-P40 clusters remapped (2026-11-04): each type to
  its new immature term (exact), Tm5ab to *immature transmedullary neuron Tm5* (broad, the
  common parent of Tm5a and Tm5b), and LPLC1 / LPLC2 no longer held (6 new Clusters).
- **Cross-checks.** 53 of 55 types shared with Kurmangaliyev 2020 (main) map alike;
  the two others are Dm3a / Dm3b: FBbt's *Dm3a* / *Dm3b* are defined from this paper,
  so they are exact here, while Kurmangaliyev keeps *Dm3* (equivalence of its Dm3a / b
  with Özel's is not established). The old load FBlc0005659 agrees on all 49 types matched by name; it
  names five types (LC10c, LC9, Dm15, Mt8, LPi3-4) that Supplementary Table 1 leaves
  numbered or does not use (identity 93 is noted "likely to be LC10c" but left numbered).
- **Expression (stage 4).** From the authors' raw UMI counts (`RNA@counts`, exported per
  stage by `export_seurat.R`) as CPM over each cell's own counts: the adult matrix is
  the main part and each pupal stage an extra part (labels `<stage>_<identity>`); at P50
  a T4/T5 cell is in its P50 identity and its subtype (a per-part `membership_file`,
  written by `build_clusters.py`). The objects carry gene symbols only
  (`expression.features_keyed_by: symbol`): a symbol takes the FBgn other projects'
  source files give it (`gene_ids_from`: Kurmangaliyev, Davie, FCA 10x, AFCA; symbols
  they disagree on skipped), else is looked up by symbol in Chado (FB2026_03), where an
  old symbol that is a synonym of several genes goes to the one the literature
  overwhelmingly uses it for (>= 10 publications and >= 5x the next gene, e.g. *Cha* →
  *ChAT*, 41 vs 2), else is dropped: 12,451 current, 727 synonym, 94 secondary, 30
  ambiguous and 4 split dropped. 13,265 genes x 275,683 cells; 522 clusters, 1,211,693
  rows (extent > 0.2); held entries left out (109,291 cells) but counted in the
  Dataset's gene counts (total 13,262, filtered 8,138). Checks: Tm9d *Wnt10* (0.84) /
  Tm9v *Wnt4* (0.40), each without the other (as FBbt defines Tm9a / Tm9b); identity 112
  *ey* / *Pka-C1* / *prt* (Kenyon cells); NB *dpn* / *ase* / *mira*; LPC *gcm* / *eya*; PR
  *ninaE*; Mi1 *hth*; L1 *svp*; G01 *repo*; Dm3b's *bi* is below the cut-off in adults.
  A cell total that counted cells once across parts undercounted where barcodes repeat
  between matrices (fixed 2026-10-16: Kurmangaliyev has 222,360 cells, not 208,976).
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 38 Samples, 38 Assays, 7 Clusterings
  (each linked to its stage's samples), 522 Clusters (8 sub-clusters); publication
  FBrf0247762 from VFB production; `verify_mappings.py` OK (130 FBbt terms); the 13
  FBbt / FBdv / FBcv terms on Samples, Assays and the Dataset current in OLS. Recorded in
  `provenance.json`.

## Konstantinides 2022 (larval optic lobe)

Nature 2022, PMID 35388222, FBrf0253187; GEO GSE167266 (`konstantinides_2022`).
Single-cell 10x of wandering third instar larval optic lobes (male and female
Canton-S). Replaces the old FlyBase/SCEA load FBlc0006404 (SCEA E-GEOD-167266, 14
clusters merged by type) with fresh VFBseq ids; licence CC-BY-4.0. Curator decisions
2026-10-16.

- **Data.** One Seurat object on GEO (`OL.L3_P15_merged.rds`): the 49,893 L3 cells of
  the 10 libraries plus 19,226 Özel 2021 P15 cells used for comparison (those are
  `ozel_2021`'s and are not loaded here). The L3 cells carry the authors' L3 clusters
  (`integrated_snn_res.2` = `Nikos_Neset_ID2`, L3_0-L3_94; 150 dims, resolution 2 — the
  clustering the paper cites: Mi1 "an immature (cluster 23) and a mature cluster
  (cluster 53)") and a neuropil class per cluster (`Neuropil`; `3_Figure1.R` in the
  authors' GitHub, NikosKonst/larva_scSeq2022).
- **Cluster typing (curator).** The paper and figures name only a few L3 clusters; the
  per-cluster key is the authors' labels as given to SCEA (E-GEOD-167266 experiment
  design, "inferred cell type - authors labels", numbered by L3 cluster, e.g. "glial cell
  44"), matched to the L3 clusters by barcode. The old load merged these by type and
  typed the 41 "medulla neuron" clusters as *medulla forming neuroblast* (SCEA ontology
  labels); its assignments are a cross-check only.
- **Samples (stage 1):** `build_samples_from_geo.py`: 10 Samples / 10 Assays, each GSM
  one 10x library ("10 libraries (biological replicates)"). GEO records no age, so the
  paper's (`sample_build.age`): wandering third instar larvae, *wandering third instar
  larval stage*; tissue *embryonic/larval optic lobe* (labels: "larval optic lobe").
  Pooled sex (unset). No stock number is given, so the Canton-S strain (FBsn0000274)
  alone is linked. One Clustering (L3).
- **Clusters (stage 2):** `projects/konstantinides_2022/export_seurat.R` exports the
  object once (Homebrew R, base R + `Matrix`; ~1 min) to `.cache/konstantinides/`: the
  cell metadata of all 69,119 cells and the raw counts of the 49,893 L3 cells (11,590
  genes, the authors' filtered set). `projects/konstantinides_2022/build_clusters.py`
  fetches the SCEA experiment design and SDRF (cached in `.cache/konstantinides/scea/`),
  matches its per-cell author labels to the L3 cells (BioSample -> GSM "rep n" -> `Lib<n>`,
  plus barcode; 45,392 L3 cells labelled) and writes one entry per L3 cluster: type = the
  label of most of its cells without the cluster number (every cluster >= 90% one label),
  with the label as given, its share and the authors' neuropil class. 95 entries, 23 author
  types (33 "medulla neuron", 14 "central brain neuron", 8 GMC, 8 glia, 5 neuroblasts, 4
  neuroepithelium, ...). Held as `untyped`: "unannonated" (sic) L3_2, L3_3, L3_88, and
  L3_0 (1,647 cells, no SCEA label); curator-held author types (`held_types`): the 14
  "central brain neuron" clusters (`untyped`: could only be typed as neuron) and
  "apoptotic cell" L3_41 (`artefact`).
- **FBbt mapping (stage 3):** once per author type (`type_mapping/`, map-clusters-to-fbbt
  agents, the Özel immature choices reused); wandering L3, so immature neuron terms, larval
  progenitor terms. 75 clusters loaded under 16 terms: "medulla neuron" (33) to
  *immature adult optic lobe neuron* (broad; curator 2026-10-16), GMC to *ganglion mother
  cell*, "neuroblasts" to *optic neuroblast* (not *larval optic neuroblast*: the paper does not say whether they delaminated in the embryo or the larva; curator 2026-10-16), "neuroepithelium" to *optic lobe
  neuroepithelial cell*, "lamina precursor cell" to *lamina forming neuroblast* (FBbt
  exact synonym from this paper), glia to *larval glial cell* (no larval optic lobe glial
  term), Mi1 (L3_23 and L3_53) to *immature medulla intrinsic neuron Mi1*, grouped calls
  (T4/T5, T2/T2a/T3, C2/C3, Tm1/2/4/6, Dm8/11, Lai/Dm9, lamina neuron) to the immature
  common parent. "C/T cell progenitor" L3_15 is held (`no term`: nothing in FBbt for
  progenitors of C/T neurons; the paper does not describe it further, and *inner optic anlage neuroblast* would commit to "neuroblast"; curator 2026-10-16; no request made).
- **Expression (stage 4):** from the authors' raw counts of the L3 cells (the
  `export_seurat.R` export; 11,590 genes, symbols only, so `features_keyed_by: symbol`
  with `gene_ids_from` the other projects' inputs): 10,772 current, 697 synonyms, 90
  secondary ids, 31 dropped (28 ambiguous symbols, mostly the same ones as for Özel, and 3
  split genes), 7 merges. CPM, extent > 0.2: 11,552 genes x 49,893 cells; 75 loaded
  clusters, 186,146 rows; 20 held clusters (11,020 cells) left out of the rows but
  counted in the Dataset gene counts (total 10,698, filtered 7,154). The authors' marker
  genes check out (repo in the glia, dpn in NE/NB/GMC, bsh in the two Mi1 clusters, acj6
  in T4/T5 and the lobula plate types).
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 10 Samples, 10 Assays, 1 Clustering
  (linked to the 10 samples, `sample_age`), 75 Clusters; publication FBrf0253187 from VFB
  production; `verify_mappings.py` OK (16 FBbt terms); the 4 FBbt / FBdv / FBcv terms on
  Samples, Assays and the Dataset current in OLS. Recorded in `provenance.json`.

## Hörmann 2020 (T4/T5 neurons, pupal development)

Development 2020, PMID 32238425, FBrf0245647; GEO GSE147987 (`hormann_2020`).
Single-cell 10x of GFP+ T4/T5 neurons FACS-sorted from the brains of
SS00324-splitGal4 > UAS-mCD8::GFP pupae (male and female), at 24, 36, 48, 60 and 72 h
APF. Replaces the old FlyBase/SCEA load FBlc0006305 (SCEA E-GEOD-147987; 5 stage
clusterings x 8 subtypes, all mapped to mature T4a-d / T5a-d) with fresh VFBseq ids;
licence CC-BY-4.0. Curator decisions 2026-10-16.

- **Data.** GEO has a filtered 10x matrix per library; no cluster labels, and the
  authors' GitHub (borstlab/TF_code_paper) holds only image-analysis code. The authors'
  labels are in SCEA E-GEOD-147987 ("inferred cell type - authors labels", ~44K cells,
  the paper's "~44 K high-quality cells"), e.g. "T4a neuron 0": the subtype the authors
  assigned the cell's cluster at its stage ("For each developmental stage, we manually
  assigned clusters ... all eight single cell clusters to four T4 and four T5
  subtypes"), then a number 0-8 that appears to be the cross-stage integrated clustering
  (Fig 3D, a check of the per-stage assignment; not loaded).
- **Scope (curator).** One Clustering per stage, one Cluster per author cluster (stage x
  subtype: 40). Immature subtype terms at 24 and 36 h APF, mature from 48 h (pharate
  adult).
- **Samples (stage 1):** `build_samples_from_geo.py`: 10 Samples / 10 Assays, each GSM one
  10x library (two replicates per stage). Stages by the Bainbridge & Bownes FBdv
  definitions (25 C), as for Özel: 24 h *pupal stage P6*, 36 h *P7*, 48 h *pharate adult
  stage P8*, 60 and 72 h *P9*. Tissue: whole brains were dissected, so *brain* to the pupal
  stage and *adult brain* from the pharate adult stage (curator); labels show GEO's
  "T4/T5 neurons" as "FACS-sorted T4/T5 neurons". Pooled sex (unset). Genotype (a cross,
  so no stock; curator): the split-GAL4 combination SS00324 = FBco0000215
  (`genotype_includes`, GENO has_genotype); the UAS-mCD8::GFP insertion is not
  identified in the paper, so not linked. Each stage Clustering links its two samples.
- **Clusters (stage 2):** `projects/hormann_2020/build_clusters.py` fetches the SCEA
  experiment design and SDRF (cached in `.cache/hormann/scea/`), takes each labelled
  cell's subtype from its label and its stage from its library (BioSample -> GSM title)
  and writes one entry per stage x subtype: 40 entries (8 per stage), 43,986 cells (all
  in the GEO matrices), cell numbers identical to the old load's. No clusters held. It
  also writes `.cache/hormann/memberships.tsv.gz` (cell -> cluster) for the expression
  build.
- **FBbt mapping (stage 3):** `projects/hormann_2020/write_type_mappings.py` writes the
  16 type mappings (no judgement needed: one exact FBbt term per subtype, read from OLS):
  *immature T4a neuron* ... *immature T5d neuron* (defined from Hörmann et al., 2020) at 24 and 36
  h APF (`type_mapping/immature/`), *T4a neuron* ... *T5d neuron* from 48 h APF
  (`type_mapping/`). All 40 clusters mapped and loaded. The old load used the mature
  terms at every stage.
- **Expression (stage 4):** the GEO filtered 10x matrices (raw UMI counts) side by side
  in one matrix (`projects/hormann_2020/combine_matrices.py`: 72,871 cells, cells named
  `<GSM title>_<barcode>`; each author cluster spans its stage's two libraries), cell ->
  cluster from `build_clusters.py`'s memberships (`expression.membership_file`; the
  authors' 43,986 labelled cells). Features are Ensembl 97 FBgn ids: 17,630 current, 119
  secondary, 3 split dropped, 5 merges; the 4 transgene features (GFP, GAL4 AD / DBD,
  pBPGw) dropped. CPM, extent > 0.2: 17,744 genes; 40 clusters, 105,521 rows; Dataset
  gene counts total 13,286, filtered 3,874. Markers as in the paper: *dac* in the a/b
  subtypes, *bi* (omb) in c/d, *grn* in b/c, *TfAP-2* in T4 only, *SoxN* / *Sox102F* in
  all.
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 10 Samples (each `has_genotype some`
  FBco0000215), 10 Assays, 5 Clusterings (each linked to its stage's two samples), 40
  Clusters, named "<subtype> neuron cluster (<clustering>)" (the authors' per-stage
  clusters have no numbers, so the subtype label is the cluster id); publication
  FBrf0245647 from VFB production; `verify_mappings.py` OK (16 FBbt terms); the 8 FBbt /
  FBdv / FBcv terms on Samples, Assays and the Dataset current in OLS. Recorded in
  `provenance.json`.

## Li 2017 (olfactory projection neurons)

Cell 2017, PMID 29149607, FBrf0237214; GEO GSE100058 (`li_2017`). Smart-seq2 of
FACS-sorted olfactory projection neurons (PNs), one GEO sample per cell (1,842). Not
previously in VFB. Curated first because Xie et al. 2021 reuses its 24 h APF GH146 cells
(*Reuse entities that are truly identical; curate the source study first*). Licence
CC-BY-4.0. Curator decisions 2026-10-17.

- **Data.** GEO has the counts (HTSeq / STAR tables) and the authors' library table
  (`GSE100058_df_libs.csv.gz`: library, sort `experiment`, Smart-seq2 `plate`, driver /
  stage `label`), but no cluster assignments, and SCEA E-GEOD-100058 has no author labels.
  The authors' repository (github.com/felixhorns/FlyPN, `data/`) has them:
  `labels_HDBSCAN.csv` (901 GH146 cells at 24 h APF: HDBSCAN clusters 0-29 on ICIM genes,
  -1 unclustered) and per-type, per-stage cell lists for the Mz19 developmental series
  (`names_{DA1,VA1d,DC3}_{24,36,48,72}hAPF.txt`, adult adPN classes, lPN). The paper names
  decoded clusters in its text (e.g. "Cluster #1 corresponds to DC2 PNs").
- **Scope (curator).** The GH146 24 h clusters and the Mz19 developmental series; not
  the astrocyte / C155 controls (not clustered). The single-type driver cells (NP5103,
  91G04) were used only to decode clusters.
- **Samples (stage 1):** `projects/li_2017/build_samples.py` (GEO titles carry no stage):
  one Sample per sort (`experiment` x driver / stage label) in scope, one Assay per plate
  (the pooled library where no plate is recorded): 10 Samples (5 GH146 sorts at 24 h APF;
  Mz19 at 24, 36, 48, 72 h APF and adult), 29 Assays, 1,686 cells. Stages Bainbridge &
  Bownes as for Özel (24 h P6, 36 h P7, 48 h P8, 72 h P9; adult *adult stage*, no age
  given); tissue *brain* to the pupal stage, *adult brain* from the pharate adult stage
  (as for Hörmann). Both sexes (unset). Genotype: crosses with UAS-mCD8GFP, linking the
  GAL4 alleles FlyBase curated for the paper (`genotype_includes`: Scer\GAL4[GH146]
  FBal0218122, Scer\GAL4[Mz19] FBal0155865); the reporter is not identified. Six
  Clusterings: GH146 24 h, and Mz19 at each of the five stages.
- **Clusters (stage 2):** `projects/li_2017/build_clusters.py` from the authors' files: 45
  entries, 1,379 cells.
  - GH146 24 h: the 30 HDBSCAN clusters plus the unclustered cells (held: unassigned). The
    paper names its decoded clusters by figure label (#1-#6'), not by HDBSCAN number, so
    `match_clusters.py` links them by the authors' own criteria (curator 2026-10-17): a
    random forest on the authors' ICIM genes, trained on the GH146 clusters, maps the
    driver cells as the paper did (91G04 -> 22, 23/23; Mz19 DA1 -> 8 (66) and 5 (8); Mz19
    VA1d -> 7, 12/12; Mz19 DC3 -> 12, 32/32; trol+ NP5103 -> 2, 25/28), and the defining
    markers agree (fru only in DA1 cluster 8, the paper's large #2; CG31676 in VA1d 7 not
    DC3 12; the remaining acj6-/CG31676+ clusters 20, 21 = DL3 #6/#6'). Eight clusters
    typed (config `decoded_clusters`, with the basis as `author_note`); the 22 the paper
    left undecoded are held (untyped).
  - Mz19: the authors' per-type, per-stage lists: DA1, VA1d, DC3 at 24-72 h APF; DA1 and
    "VA1d or DC3" (adPN; not separated in adults) in adults (14 entries). The two adult
    lists are swapped back (curator 2026-10-17): the paper defines DA1 PNs as
    Mz19+/acj6- and VA1d / DC3 as Mz19+/acj6+, and the pupal lists follow this, but the
    authors' adult files are reversed (names_DA1_adult: acj6 0.88, fru 0.62;
    names_adPN_adult: acj6 0.02, fru 0.98 in the authors' own expression table). The
    reason is recorded on both clusters (`author_note`).
- **FBbt mapping (stage 3):** `projects/li_2017/write_type_mappings.py` (no judgement
  needed). Mature terms from the pharate adult stage (Mz19 48 h, 72 h, adult): DA1 ->
  *adult antennal lobe projection neuron DA1 lPN*, VA1d -> *... VA1d adPN*, DC3 -> *... DC3
  adPN* (exact), adult "VA1d or DC3" -> *adult uniglomerular antennal lobe projection neuron
  adPN* (broad; their common parent). Up to the pupal stage (GH146 24 h, Mz19 24 h / 36 h)
  FBbt has no immature (or remodelling) projection neuron terms yet: requested in FBbt
  [#2220](https://github.com/FlyBase/drosophila-anatomy-developmental-ontology/issues/2220)
  with Xie 2021's (curator 2026-10-17); meanwhile those 14 typed clusters map to the
  stage-neutral class of their lineage, broad: *antennal lobe projection neuron adPN*
  (VA1d, DC3, DC2, VM2), *antennal lobe projection neuron of ALl1 lineage* (FBbt's former
  lPN: DA1, DL3). 22 clusters loaded; tracked in `checks/pending_fbbt_requests.json`.
  #2220 was released in FBbt 2026-11-02 and the 14 clusters remapped (2026-11-04) to the
  new *immature adult antennal lobe projection neuron … adPN / lPN* terms (exact).
- **Expression (stage 4):** GEO's raw HTSeq read counts (`GSE100058_htseq.tab.gz`; its
  "symbol" column holds r6.10 FBgn ids), exported for the 1,379 cells of the loaded
  analyses by `projects/li_2017/export_counts.py` (spike-ins and HTSeq summary rows
  dropped); FBgn ids mapped to current FlyBase genes (14,284 current, 176 secondary, 4 split
  and 2 withdrawn dropped, 3 merges). CPM, extent > 0.2: 14,457 genes; 8 loaded clusters,
  39,259 rows; 37 held clusters (1,101 cells) counted in the Dataset gene counts only.
  Markers as the paper defines the types: acj6 in VA1d / DC3 (adPN), not DA1; fru in DA1;
  CG31676 in VA1d and DA1, not DC3; in adults too, after the swap.
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 10 Samples (each `has_genotype some`
  its GAL4 allele), 29 Assays (named "<Sample>, Smart-seq2 plate <id>" via `assay_label`),
  6 Clusterings (each linked to its samples), 22 Clusters (8 at first; the 14 pupal ones with
  the lineage classes, FBbt #2220); the publication FBrf0237214 was
  added to the VFB KB by the curator (2026-10-18; linked from config until then); `verify_mappings.py` OK (4
  FBbt terms); the 9 FBbt / FBdv / FBcv terms on Samples, Assays and the Dataset current.
  Recorded in `provenance.json`.

## Xie 2021 (olfactory projection neurons through development)

eLife 2021, PMID 33427646, FBrf0247975; GEO GSE161228 (`xie_2021`). Smart-seq2 of
FACS-sorted olfactory projection neurons (PNs), one GEO sample per cell (11,509), at 0 h,
24 h and 48 h APF and adult. Not previously in VFB. Licence CC-BY-4.0. Curator decisions
2026-10-17.

- **Data.** GEO has three annotated h5ads (log2(CPM + 1) in X): the main pan-PN analysis
  (3,633 cells: `stage`, `PN_type` per cell, MARS / HDBSCAN clusters, `lineage`), the 24 h
  decoding analysis (1,784 cells; sparse drivers) and the knot analysis (464 kn+ PNs at
  24 h, 48 h, adult; `PN_type`). The live GEO SOFT endpoint fails for this series, so the
  family SOFT file is read from the FTP site.
- **Scope (curator).** The main analysis and the knot analysis, one Clustering per stage
  of each; not the 24 h decoding analysis (validation). The main analysis's 24 h cells
  (946) are Li et al. 2017's GH146 cells (GSE100058), so Li 2017 was curated first and its
  five 24 h GH146 Samples are reused (`reuse`).
- **Samples (stage 1):** `projects/xie_2021/build_samples.py`: one Sample per sort in scope
  (a GSM title group "PN_<stage>_<driver>"), one Assay per plate: 6 Samples (0 h
  VT033006, 48 h and adult GH146; kn+ at 24 h, 48 h, adult), 27 Assays, plus Li's 5
  reused Samples for the main 24 h stage. Stages: 0 h APF *prepupal stage P1* (0-0.3 h
  APF), 24 h P6, 48 h P8, adult *adult stage* (no age given); tissue *brain* to the pupal
  stage, *adult brain* from the pharate adult stage. Sex not given (unset). Genotypes
  (`genotype_includes`, the alleles FlyBase curated for the paper): Scer\GAL4[VT033006],
  Scer\GAL4[GH146]; kn+ PNs: Scer\GAL4[kn-MI15480-TG4.2] intersected with GH146-Flp
  (Scer\FLP1[o.GH146.PP]) and UAS-FRT-STOP-FRT-mCD8GFP (Mmus\Cd8a[FRT.UAS.cHa.GFP]).
- **Clusters (stage 2):** `projects/xie_2021/build_clusters.py` from the two h5ads: one entry
  per analysis x stage x the authors' `PN_type`: 118 entries over 4,097 cells (main 0 h 22,
  24 h 30, 48 h 23, adult 18; knot 24 h 8, 48 h 9, adult 8), 25 PN types (e.g. DA1_fru+ /
  DA1_fru-, VM7 or VM5v #1 / #2, DC3 and VA1d, vPN, vPN_DA1, APL). Held: cells given no type
  (`unassigned`) and the numbered `MARS_<n>` types (`untyped`): 24. The main 24 h cells all
  belong to Li 2017's five GH146 sorts (`cells_by_sample`).
- **FBbt mapping (stage 3):** `projects/xie_2021/write_type_mappings.py`. Mature terms from
  the pharate adult stage (48 h, adult): the adult PN type term of the authors' lineage
  (`lineage` column: adPN / lPN / vPN), e.g. *adult antennal lobe projection neuron DL1
  adPN*, *... VC2 lPN*, *... DA1 vPN* (knot `vPN_DA1`), unresolved vPNs *adult antennal lobe
  projection neuron vPN*, APL *adult mushroom body anterior paired lateral cell*; DA1_fru+ /
  DA1_fru- to *DA1 lPN* (broad: no fru subtypes); ambiguous groups to the common parent
  (curator): "VM7 or VM5v #1 / #2" and "DC3 and VA1d" -> *adult uniglomerular antennal lobe
  projection neuron adPN*. Up to the pupal stage (0 h, 24 h) FBbt has no immature or
  remodelling PN terms yet (requested: FBbt #2220, with Li 2017's; the curator will add
  remodelling forms for the embryonic-born PNs too); meanwhile the stage-neutral class of the
  lineage, broad (curator 2026-10-17); the APL clusters there, with no stage-neutral term,
  are held. 92 clusters loaded (19 FBbt terms), 26 held (2 APL `no term`, 19 `untyped`
  MARS clusters, 5 `unassigned`). #2220 was released in FBbt 2026-11-02 and the 0 h / 24 h
  clusters remapped (2026-11-04): larval-born PN types to *immature adult antennal lobe
  projection neuron … adPN / lPN*, the embryonic-born DA4l, VA2 and VA6 adPNs to the
  remodelling *pupal antennal lobe projection neuron … adPN*, vPN / vPN_DA1 to *pupal …
  vPN* / *DA1 vPN*, all exact; DA1_fru+ / DA1_fru- to *immature adult … DA1 lPN* and
  "VM7 or VM5v" to *immature adult uniglomerular antennal lobe projection neuron adPN*,
  broad; and the APL clusters, no longer held, to *pupal mushroom body anterior paired
  lateral cell* (2 new Clusters; main_0h_APL is a single cell). 94 clusters loaded
  (37 FBbt terms), 24 held.
- **Expression (stage 4):** from the authors' annotated h5ads (GEO): X is log2(CPM + 1)
  (each cell sums to 1e6 CPM after conversion; checked), converted back to CPM
  (`expression.values: log2_cpm1`). The h5ad route takes `expression.h5ad_files` (files in
  .cache holding several Clusterings) with each cell's cluster from
  `expression.membership_file` (build_clusters.py), instead of one h5ad per Clustering.
  Gene symbols mapped to current FlyBase genes (`gene_ids_from`: other projects' committed
  gene id maps; h5ad-sourced ones by their files): 17,005 current, 346 synonyms, 107
  secondary, 6 merges, 16 dropped. 17,452 genes x 4,097 cells; 92 loaded clusters, 425,729
  rows; 26 held (1,469 cells) in the Dataset gene counts only. Markers fit the authors'
  types: acj6 in adPNs (DL1, VM2, VA1v), vvl in lPNs (DA1, VC2), Lim1 in vPNs; trol in VM2;
  fru in DA1_fru+ not DA1_fru- (48 h).
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 6 Samples (each `has_genotype some` its
  driver alleles), 27 Assays, 7 Clusterings (main 24 h linked to Li 2017's five reused
  Samples), 92 Clusters; publication FBrf0247975 from VFB production; `verify_mappings.py`
  OK (19 FBbt terms); the FBbt / FBdv / FBcv terms on Samples, Assays and the Dataset
  current. Recorded in `provenance.json`.

## Allen 2020 (adult ventral nerve cord)

eLife 2020, PMID 32314735, FBrf0245499; GEO GSE141807 (`allen_2020`). Drop-seq of the
adult VNC of 5-day-old females and males (dsxGAL4 > UAS-Stinger flies). Replaces the old
FlyBase/SCEA load FBlc0005603 (SCEA E-GEOD-141807, 20 clusters merged by type) with fresh
VFBseq ids; licence CC-BY-4.0. Curator decisions 2026-10-17.

- **Data.** The paper's unit is 120 clusters (Seurat 2.3.4, CCA on the two sexes, Louvain
  at resolution 12), typed in Figure 1-source data 2 (110 neuronal: neurotransmitter,
  predicted hemilineage, peptides, Hox; 10 non-neuronal: cell type). The per-cell cluster
  assignments were never published: GEO has only the per-library DGE matrices; the eLife
  source data are cluster-level; the authors' GitHub (aaron-allen/VNC_scRNAseq) has code
  only; SCEA's per-cell "authors labels" are composites (neurotransmitter + hemilineage +
  neuromere: 141 labels for 120 clusters, non-neuronal cells unlabelled, hemilineage letters
  dropped, e.g. "11A" for the authors' 11B, which the old load inherited); Zenodo,
  Figshare, Dryad, Mendeley, CELLxGENE and the UCSC Cell Browser have nothing.
- **Clusters recovered (curator):** the authors' published pipeline (`R_preprocessing.R`)
  is re-run on the GEO matrices in a Docker image with their recorded versions (R 3.5.3,
  Seurat 2.3.4; CRAN snapshot of 2019-04-10): `projects/allen_2020/rerun/`. Same cells
  (26,768: 11,650 female, 15,118 male, as in the paper), and all 120 cluster sizes equal
  the paper's (Figure 1-source data 2). The cross-sex alignment (AlignSubspace) does not
  release memory between dimensions, so it runs in chunks of three dimensions in fresh
  R sessions (each dimension is aligned independently; a check aligning dimensions 2-3 on
  their own gives a maximum difference of 0); only the 45 aligned dimensions clustered on
  are needed.
- **Samples (stage 1):** `build_samples_from_geo.py`: 4 Samples / 4 Assays (one Drop-seq
  library per GSM: two replicates per sex); *day 5 of adulthood*; *adult ventral nerve
  cord*; sex from GEO. Genotype (a cross): Scer\GAL4[dsx.KI] (FlyBase's for the paper) and
  UAS-Stinger (Avic\GFP[Stinger.UAS.Tag:NLS(tra)], unambiguous); 13XLexAop2-IVS-tdTomato.nls
  not identifiable (and inert: no LexA driver). One Clustering.
- **Clusters (stage 2):** `projects/allen_2020/build_clusters.py`: one entry per author
  cluster (120; 26,768 cells; every size checked against Figure 1-source data 2), typed by
  the most specific author call: the predicted hemilineage (68 clusters, e.g. "hemilineage
  12B", "hemilineages 13A/19A"), else the neurotransmitter class (35), else the non-neuronal
  cell type (glia, salivary gland, sperm, neuronal/glial); the table's other fields kept as
  `author_*` (neurotransmitter, hemilineage, peptides, Hox). Held: 3 "undefined" clusters,
  7 typed only as neuron, the mixed-neurotransmitter cluster and the 2 neuronal/glial
  clusters (`untyped`: typeable only as neuron / cell; curator 2026-10-18), and the salivary
  gland contaminant (`artefact`). The re-run scripts are committed in `rerun/`
  (Dockerfile, rerun_clusters.R to the CCA checkpoint, align_chunk.R, cluster_aligned.R,
  run_chunks.sh).
- **FBbt mapping (stage 3, curator 2026-10-18):** per author type
  (`write_type_mappings.py`, `type_mapping/`): single hemilineages to their *hemilineage XY
  secondary neuron* (exact); 10B, 15B, 16B, 23B, which have no FBbt hemilineage term, to
  *lineage N secondary neuron* (broad); unseparated pairs to their common Notch class
  (13A/19A, 20A/22A *Notch ON*, 5B/6B *Notch OFF hemilineage secondary neuron*, broad);
  8A/24B (Notch ON / OFF: no common class) by the authors' neurotransmitter, *adult
  glutamatergic neuron* (broad); neurotransmitter classes to the adult class terms
  (monoaminergic: *adult aminergic neuron*); glia to *adult CNS glial cell*; sperm to
  *spermatozoon*. The authors' neurotransmitter for hemilineage clusters (it varies within
  some hemilineage types) is added per cluster as an additional match, broad
  (`add_neurotransmitter_matches.py`, run after `expand_type_mappings.py`; 59 clusters).
  106 clusters mapped (26 terms), 14 held. No neuromere terms from the
  authors' enriched Hox genes (curator): the authors assign cells, not clusters, to
  neuromeres, and only approximately (Figure 3E: no Hox ProNm, Antp MesoNm, Ubx MetaNm,
  abd-A / Abd-B ANm); per cluster this contradicts their hemilineage calls (the
  Antp-enriched 23B clusters; 23B is prothoracic, Figure 5).
- **Expression (stage 4).** From the GEO DGE matrices (raw UMI counts), the four libraries
  combined into one sparse matrix of the clustered cells (`combine_matrices.py`; cells
  `<Sex>_rep<n>_<barcode>`, as in the memberships), as CPM over each cell's own counts.
  The DGEs carry gene symbols only (`features_keyed_by: symbol`; `gene_ids_from` as for
  Konstantinides): 14,949 current, 105 secondary (3 merges), 1 synonym; 3 split and 6
  unmatched dropped (five numeric names, and *betapCOP*, FlyBase's *beta'COP*). 15,052
  genes x 26,768 cells; 106 clusters, 218,472 rows (extent > 0.2); the 14 held clusters
  (3,084 cells) left out. Markers agree with the author types (e.g. *Gad1* extent ~0.98
  in the GABAergic hemilineages, *VGlut1* (the DGEs' *VGlut*) ~1.0 in 8A/24B, 14A, 9B;
  *Vmat* 0.92 in the monoaminergic cluster).
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 4 Samples (each `has_genotype some`
  Scer\GAL4[dsx.KI] and UAS-Stinger), 4 Assays, 1 Clustering, 106 Clusters; publication
  FBrf0245499 from VFB production; `verify_mappings.py` OK (26 FBbt terms); the FBbt /
  FBdv / FBcv terms on Samples, Assays and the Dataset current. Recorded in
  `provenance.json` (with the re-run's inputs and image).

## Ing-Simmons 2021 (gastrulating embryos)

Nat Genet 2021, PMID 33795866, FBrf0248615; ArrayExpress E-MTAB-9304 (`ing_simmons_2021`).
10x scRNA-seq of whole embryos at 2.5-3.5 h after egg laying: two control replicates and
embryos from gd7, Toll rm9/rm10 and Toll10B mutant mothers (uniform nuclear Dorsal: only
dorsal ectoderm, neuroectoderm or mesoderm respectively). Replaces the old FlyBase/SCEA
load FBlc0006191 (controls only, 9 types merged from the authors' labels) with fresh
VFBseq ids; licence CC-BY-4.0. Curator decisions 2026-10-18.

- **Data.** The authors integrated all five libraries (Seurat 3.1.4, control replicate 1
  as reference) and clustered them together: 15 clusters (16,790 cells; Fig. 2,
  Supplementary Table 2). ArrayExpress has FASTQs only and the authors' code
  (vaquerizaslab/Ing-Simmons_et_al_dorsoventral_3D_genome) saves no labels; SCEA's
  "inferred cell type - authors labels" give the authors' cluster per cell (16,786 cells).
- **Scope (curator):** controls only. The mutant embryos are fate-transformed, so their
  cells would put non-wild-type cells into anatomical clusters. The authors' 15 clusters
  are loaded, restricted to their control cells.
- **Samples (stage 1):** `build_samples_from_arrayexpress.py` with `sdrf_include` (the two
  control sources): 2 Samples / 2 Assays (one 10x library each; SDRF rows are lanes).
  Stage *embryonic stage* (curator): 2.5-3.5 h at 25 C spans stage 5 (cellularisation)
  and the gastrula stage (6-8), as the paper says ("cellular blastoderm and gastrulation
  stages"); the SDRF's "stage 5 embryo" is too narrow, and no FBdv term covers stages 5-8
  only. Tissue *embryo*; sex mixed (unset). Genotype: replicate 1 is Blythe & Wieschaus's
  "yw; eGFP-PCNA" line (SDRF "w[*]; P{EGFP-PCNA}attP2"), FlyBase *PCNA[EGFP]*
  (FBal0366828; no FlyBase stock or insertion), linked by `genotype_includes`; replicate 2
  is w1118 (wild type). FlyBase curated no genetic entities for this paper. One Clustering.
- **Clusters (stage 2):** `projects/ing_simmons_2021/build_clusters.py`: the authors' 15
  clusters from SCEA's per-cell labels, each restricted to its control cells (7,739 of
  16,786; every cluster has control cells), labelled by the authors' cluster name
  ("mesoderm1", "pole cells", ...), typed by the cell identity without the number; the
  all-genotype size kept as `all_genotypes_cell_number`. None left untyped by the authors.
- **FBbt mapping (stage 3, curator 2026-10-18):** per author type
  (`write_type_mappings.py`, `type_mapping/`), all exact: ectoderm / mesoderm to the
  germ-layer cell terms (*somatic cell of ectoderm* / *of mesoderm*: the authors' words,
  and most embryos in the window are gastrulating; the old load used the anlage terms);
  cellularisation to *somatic cell of stage 5 embryo*, the two clusters also carrying
  Cluster `stage` *embryonic stage 5* from their own expression (bnk, slam, the authors'
  reading); amnioserosa and terminal to their *somatic cell of* terms; pole cells to
  *embryonic pole cell* (not *primordial germ cell*, their later fate); haemocytes to
  *embryonic/larval hemocyte*; trachea precursor to *tracheal precursor cell*. neural1 /
  neural2 held (`no term`): FBbt has no cell-level generic embryonic neural cell term, and
  *embryonic neuroblast* would go beyond the authors' typing (neural2's markers are
  neuronal). 13 clusters mapped (8 terms), 2 held.
- **Expression (stage 4).** ArrayExpress has FASTQs only and the authors published no
  count matrix, so the counts are SCEA's quantification of E-MTAB-9304 (alevin,
  "aggregated filtered counts": unnormalised UMI estimates, ~9% of values fractional),
  whose cell ids (`<BioSample>-<barcode>`) are those of the per-cell author labels; all
  7,739 control cells present. CPM over each cell's own counts; FBgn ids mapped to current
  genes (14,061 current, 76 secondary with 1 merge; dropped: 2,650 FBti
  transposable-element insertions, not genes (2026-10-22: `update_gene_ids.py` had kept
  them as current, as it took any current FlyBase feature), 148 withdrawn, 1 split).
  14,136 genes; 13 clusters, 46,789 rows (extent > 0.2); the 2 held neural clusters (695
  cells) left out. Markers agree with the author types (*twi* 0.92 in mesoderm2, *Ance*
  0.94 in amnioserosa, *fkh* in terminal, *pgc* 0.95 / *nanos* 0.95 in pole cells, *slam*
  in cellularisation2, *Osi7* in trachea precursor, *Apoltp* / *Tep4* in haemocytes2).
  Some of the authors' markers are weak here: *PPO1* (~0.03 in the haemocytes; probably
  SCEA's quantification of the near-identical *PPO1* / *PPO2*) and *Mlc2* (0.13 in control
  mesoderm1; the authors' markers were computed over all genotypes, integrated).
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 2 Samples (replicate 1 `has_genotype
  some` PCNA[EGFP]), 2 Assays, 1 Clustering, 13 Clusters (the 2 cellularisation clusters
  at *embryonic stage 5*); publication FBrf0248615 from VFB production;
  `verify_mappings.py` OK (8 FBbt terms); the FBbt / FBdv / FBcv terms on Samples, Assays,
  Clusters and the Dataset current. Recorded in `provenance.json`.

## Calderon 2022 (embryonic development, 0-18 h)

Science 2022, PMID 35926038, FBrf0254247; GEO GSE190147 (the sci-RNA-seq SubSeries of
GSE190149; sci-ATAC-seq GSE190130 not loaded) (`calderon_2022`). sci-RNA-seq3 of ~548,000
nuclei from wild-type (Canton S) embryos collected in 11 overlapping windows spanning
0-20 h at 25 C. Replaces the old FlyBase load FBlc0007797 (274 clusters merged by type,
per collection window and over all windows) with fresh VFBseq ids; licence CC-BY-4.0.
Curator decisions 2026-10-18.

- **Data.** The authors estimated each nucleus's age from its transcriptome (a neural
  network, NNv1), binned nuclei into non-overlapping 2-hour windows of modelled age and
  clustered each window separately, annotating each cluster by hand (Table S1 / the
  portal's `table_s1_withLineage.xlsx`: annotation, germ layer, lineage; 287 clusters in
  10 windows). Per-nucleus clusters are in the portal's per-window Seurat objects
  (`RNA/update/seurat_objects/pred_windows/NNv1/`), read with base R
  (`export_windows.R`). The authors also re-clustered the 6-18 h neuroectoderm (59,012
  nuclei, 20 sub-clusters) and its mature neurons (6,703 nuclei, 11 sub-sub-clusters;
  portal `neuronal_fine_scale_annotations/`, 2023). GEO has the count matrix and
  per-nucleus metadata (experiment, collection window, NNv1 age) but no clusters.
- **Scope (curator):** the modelled-window clusters without the 18-20 h window (the paper
  stops at 18 h: model edge effects; 9 windows, 268 clusters), plus both neuronal
  re-clusterings (two further Clusterings, their nuclei also in the window clusters).
  "ubiquitous", "maternal" and "unknown" clusters held (untyped).
- **Samples (stage 1):** `projects/calderon_2022/build_samples.py`. The 1,908 GSMs are
  sci-RNA-seq3 PCR wells pooling several collection windows (each nucleus's window comes
  from its RT barcode), so they are not Samples. The supplementary methods: each
  window's embryos were collected and frozen and their nuclei isolated as a batch, and
  the experiments (exp1-exp12) each drew on several windows. So 11 Samples (collection
  windows) and 41 Assays (experiment x window). Stage: the narrowest FBdv term covering
  the window's stages (Campos-Ortega & Hartenstein timings at 25 C, from the FBdv
  definitions): 0-2 h *cleavage stage*, 4-8 h *extended germ band stage*, 14-18 h *late
  embryonic stage*, 16-20 h *embryonic stage 17*, the others *embryonic stage*. Tissue
  *embryo*; Canton S, no stock named (Canton-S strain FBsn0000274 linked). Assay *single-cell combinatorial
  indexing RNA sequencing* (FBcv:0009056). 11 Clusterings, each with the Samples giving at
  least 1% of its nuclei (curator: every modelled window has thin tails from distant
  collections, e.g. 7 of the 0-2 h window's 122,331 nuclei from 16-20 h, likely mis-aged).
- **Clusters (stage 2):** `projects/calderon_2022/build_clusters.py`: 299 entries. 268 window
  clusters (label `<window>h_<n>`, typed by Table S1's manual annotation, one spelling
  variant of *spiracle (tracheal system)* unified; germ layer, lineage and automated call
  kept as `author_*`), with Cluster `stage` from the modelled window where an FBdv term
  narrower than *embryonic stage* covers it (0-2 h *cleavage stage*, 4-6 h *extended germ
  band stage*, 6-8 h *late extended germ band stage*, 10-12 h *dorsal closure stage*,
  14-16 h *embryonic stage 16*, 16-18 h *embryonic stage 17*; config `cluster_stages`); 20
  neuroectoderm sub-clusters and 11 mature-neuron sub-sub-clusters (label
  `neuronal[_mature]_<n>`, typed by the authors' annotation without its number, which is
  kept as `author_annotation`; no Cluster stage: they pool 6-18 h). Held (`untyped`): 43
  "ubiquitous", 16 "maternal" and 6 "unknown" window clusters. 64 types to map.
- **FBbt mapping (stage 3, curator 2026-10-18/19):** per author type
  (`write_type_mappings.py`, `type_mapping/`), then one cluster-level exception
  (`override_cluster_mappings.py`, run after `expand_type_mappings.py`). Embryonic,
  embryonic/larval or, for the late embryo, larval cell terms (FBbt's *larval CNS neuron* /
  *larval glial cell* cover the late embryo); primordium and anlage annotations to the
  *somatic cell of …* terms of those structures (e.g. *somatic cell of trunk mesoderm*,
  *of embryonic/larval midgut primordium*, *of presumptive embryonic salivary gland*).
  Curator calls: brain to *larval CNS neuron* at 14-18 h and *immature primary neuron* at
  10-14 h (cluster-level override), ventral nerve cord to *larval CNS neuron*, "Immature
  neurons" to *immature primary neuron*, spiracle to *larval tracheocyte* (broad); brain / VNC primordium
  and "Neural progenitors" to *embryonic neuroblast* (broad); peripheral nervous system to
  *larval PNS neuron*, PNS / sensory nervous system primordia to *peripheral sensory
  precursor cell*, sensory nervous system to *embryonic/larval sensory neuron* (broad);
  hindgut / anal pad to *somatic cell of embryonic/larval hindgut* (the anal pad is part of
  the hindgut in FBbt), foregut / hindgut (/ anal pad) to *somatic cell of ectoderm*
  (broad); Malpighian tubule to *embryonic specialized Malpighian tubule cell*, the 16-18 h
  cluster *embryonic/larval specialized Malpighian tubule cell*; yolk nuclei to *yolk
  nucleus* (a cell component, accepted: the data are nuclei); late-embryonic
  neurotransmitter and chordotonal neurons to the larval terms; "Germline" (neuronal
  re-clustering) to *germline cell*, the authors' term; muscle (unspecified) to *muscle
  cell* (broad). Held (`no term`): "anlage in statu nascendi", "cellular blastoderm / pole
  cell", "Head epid. /muscle", "Undiff.", "Chordotonal glia", "Ventral midline". 223 clusters
  mapped (52 terms), 76 held (65 untyped, 11 no term).
- **Expression (stage 4).** From the GEO count matrix (GSE190147_scirnaseq_gene_matrix:
  UMI counts, all 547,805 nuclei; features / barcodes written from its rows / columns
  files, column order checked against GEO's `nCount_RNA`), as CPM over each nucleus's own
  counts, nuclei assigned by the memberships (a nucleus in a neuronal re-clustering
  counts in its window cluster too). Genes named by symbol (`features_keyed_by:
  symbol`): 17,784 current, 81 secondary (3 merges), 2 synonym; dropped: 5,416 FBti
  transposable-element insertions and 162 "RR…-transposable-element" features (not
  genes), 485 miRNA transcripts named by FBtr id ("FBtr…-df-nrg", e.g. mir-995-RB; mature
  miRNAs are not captured by poly-A sci-RNA-seq3), 1 split and 1 withdrawn. 17,864 genes;
  223 clusters, 66,982 rows (extent > 0.2; ~300 genes per cluster: sci-RNA-seq3 is sparse,
  a few hundred UMIs per nucleus); the 76 held clusters (239,981 nuclei) left out. The most
  cluster-specific genes fit the author types (somatic muscle *Mhc*, *up*, *sls*; tracheal
  system Osiris genes; plasmatocytes *Ppn*, *Col4a1*, *Pxn*; germ cells *CycB*, *me31B*;
  yolk nuclei *apolpp*; glia *wrapper*; cholinergic *cac*, *Sh*, *para*).
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 11 Samples, 41 Assays, 11 Clusterings,
  223 Clusters (129 with a Cluster stage from their window); publication FBrf0254247 from
  VFB production; `verify_mappings.py` OK (52 FBbt terms); the FBbt / FBdv / FBcv terms on
  Samples, Assays, Clusters and the Dataset current. Recorded in `provenance.json`.

## Brunet Avalos 2019 (first-instar larval brain)

eLife 2019, PMID 31746739, FBrf0244302; GEO GSE134722 (`avalos_2019`). 10x scRNA-seq of
first-instar larval brains (ventral nerve cord removed), wild-type Canton S, fed (4
libraries) and starved for 4 h (3). Replaces the old FlyBase/SCEA load FBlc0005362 (fed
only, 10 types merged from SCEA labels) with fresh VFBseq ids; licence CC-BY-4.0. Curator
decisions 2026-10-19.

- **Data.** The paper's atlas is the fed cells only: 29 clusters typed from markers
  (Figure 1-source data 1: names, sizes, annotation references; 4,407 cells, the text's
  4,349 apparently an earlier count), some subgroups re-clustered further (figures only).
  A combined fed + starved analysis (17 clusters, Figure 7) compares conditions. GEO has
  the per-library and aggregated matrices only; the paper gives no code. SCEA's "authors
  labels" are the combined analysis and miss most fed cells (1,474 of 4,361 labelled:
  barcodes apparently mismatched across libraries). The authors' per-cell assignments
  are on the UCSC Cell Browser (`dros-brain`, submitted by the Sprecher lab): `normal`
  (4,407 cells, the 29 clusters; every size equals Figure 1-source data 1; all cells in
  GEO's fed `finalaggr` matrix) and `merge` (8,696 cells, 17 clusters). Searched without
  result: GitHub, Zenodo, Figshare, Dryad, CELLxGENE, the lab website.
- **Scope (curator):** fed only: the paper's 29-cluster atlas. The starved samples and
  the combined analysis left out; the sub-clusterings have no per-cell labels.
- **Samples (stage 1):** `build_samples_from_geo.py`, the title pattern matching the
  "Normal condition" GSMs only: 3 Samples / 4 Assays (one 10x library per GSM; Supplementary
  file 1: Normal A, Normal B with two libraries B.1 / B.2, Normal C, so B.1 and B.2 are one
  Sample, `sample_groups`, a new GEO-builder option). B.1 and B.2 share 577 cell barcodes
  in the authors' atlas (far above chance; 315 in the same cluster), so they appear to be
  two libraries of the same captured cells, counted twice by the authors; their clusters
  are kept as published. *first
  instar larval stage*; *larval brain* (the VNC was removed); sex mixed (unset); Canton S,
  no stock named (Canton-S strain FBsn0000274 linked). One Clustering.
- **Clusters (stage 2):** `projects/avalos_2019/build_clusters.py`: the authors' 29 clusters
  (4,407 cells) from their Cell Browser `meta.tsv`, labelled by the cluster name, typed
  without its number ("Glia cells" spelled "Glial cells", as in the paper); a cell's
  library from its aggregated-barcode suffix (-3 Normal A, -1 / -2 Normal B.1 / B.2, -4
  Normal C, matched with the per-library barcode files). None left untyped by the authors.  The numbered sub-clusters largely follow the libraries (e.g. Cholinergic neurons 2 and 5
  almost all Normal A, 3 and 4 Normal B, 1 mostly Normal C), so they look batch-driven;
  kept as the authors' clusters (they map to one term per type anyway).
- **FBbt mapping (stage 3, curator 2026-10-19):** per author type (`write_type_mappings.py`):
  the larval neurotransmitter-class terms; Glutamatergic/GABAergic neurons (validated
  co-expression) to *larval glutamatergic neuron* plus *larval GABAergic neuron*
  (`additional_matches`); Neural progenitor cells to *larval neuroblast* (broad); Mushroom
  Body to *larval Kenyon cell* (broad: the authors' re-clustering also finds MB
  neuroblasts and undifferentiated neurons); Undifferentiated neurons to *immature neuron*
  (not known to be secondary); *larval glial cell*, *optic lobe neuroepithelial cell*,
  *larval muscle cell*, *embryonic/larval hemocyte*; Prothoracic gland to *endocrine cell
  of the larval ring gland* (broad: the cluster also expresses Akh, corpora cardiaca).
  Held (`no term`): "Corpora allata, Ring gland, Gut". 28 clusters mapped (13 terms), 1
  held.
- **Expression (stage 4).** From GEO's aggregated fed matrix (`…NormalCondition_finalaggr_10X`:
  Cell Ranger aggr of the four fed libraries, 4,708 cells, raw UMI counts, FBgn ids; cells
  named as in the authors' Cell Browser), as CPM over each cell's own counts. Genes: 17,370
  current, 119 secondary (5 merges); 3 split and 1 withdrawn dropped. 17,484 genes; 28
  clusters, 80,346 rows (extent > 0.2); the held cluster (17 cells) left out. Markers fit
  the author types (*ChAT* 0.96 cholinergic, *Gad1* 0.93 GABAergic, *Vmat* 0.99 / *ple*
  monoaminergic, *repo* glia, *dpn* / *ase* neural progenitors, *ey* mushroom body, *Mhc*
  muscle, *Hml* hemocytes, *heca* (the authors' *hdc*) undifferentiated neurons). Note:
  *Ilp2* (and *Akh*) are detected in most cells of clusters drawn from libraries Normal A
  and C (*Ilp2* extent vs the fraction of a cluster's cells from Normal C: r = 0.79),
  apparently ambient RNA in those libraries; reported as computed.
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 3 Samples, 4 Assays (named by GEO sample
  number: Normal B's two libraries), 1 Clustering, 28 Clusters; publication FBrf0244302
  from VFB production; `verify_mappings.py` OK (13 FBbt terms); the FBbt / FBdv / FBcv
  terms on Samples, Assays and the Dataset current. Recorded in `provenance.json`.

## Mokashi 2021 (adult brain, developmental alcohol study)

Front Psychiatry 2021, PMID 34366927, FBrf0249767; GEO GSE172231 (`mokashi_2021`). 10x
scRNA-seq of adult brains (20 per sample) of wild-type Canton S (B) flies reared on
reference or ethanol-supplemented (10% v/v) medium, 2 sexes x 2 replicates. Replaces the
old FlyBase/SCEA load FBlc0005420 (reference samples only, types merged per sex from SCEA
labels) with fresh VFBseq ids; licence CC-BY-4.0. Curator decisions 2026-10-19.

- **Data.** The authors integrated all 8 samples (Seurat v3 SCTransform, 10 PCs) and
  clustered them together at resolution 0.9: 43 clusters, typed from markers (SCEA "authors
  labels", e.g. "GABAergic neuron 14", "undetermined cluster 19"). Their script is
  published (vshanka23/The-Drosophila-Brain-after-developmental-ethanol-exposure-at-Single-Cell-Resolution);
  GEO has each sample's Cell Ranger filtered matrix, its input. The paper's 108,571 cells are
  Cell Ranger's (the barcodes sum to it); the script's filters (min.cells 5, 300 <
  nFeature < 2500) keep 104,984. The authors' complete per-cell table is in SCEA's FTP
  folder (`E-GEOD-172231.cells.txt`: run, barcode, their "Inferred cell type", cluster, SCEA's
  standardised "authors labels"): all 104,984 cells, every sample's count equal to the
  filters'. (SCEA's experiment-design download labels only the 80,362 cells SCEA's own
  reprocessing kept.) Before `cells.txt` was found, the authors' script was re-run (Seurat
  3.2.3 / sctransform 0.3.2, CRAN snapshot 2021-01-15, on a 240 GB VFB server: the
  integration needs ~55 GB): 34 clusters, not 43 (ARI 0.72 against the authors' labels;
  pairs of their clusters merged), presumably from unrecorded versions and unseeded parallel
  steps; not used.
- **Scope (curator):** the reference-medium cells only (4 Samples): the authors' 43 clusters,
  made with all 8 samples, restricted to their reference cells.
- **Samples (stage 1):** `build_samples_from_geo.py`, the title pattern matching the
  "<Sex> Reference Rep<n>" GSMs only: 4 Samples / 4 Assays (one 10x library per GSM);
  *adult stage* (GEO "3-5 days post-eclosion": no FBdv term covers days 3-5 only);
  *adult brain*; sex from GEO; Canton S (B), no stock named (plain Canton-S strain FBsn0000274 linked). One
  Clustering.
- **Clusters (stage 2):** `projects/mokashi_2021/build_clusters.py`: the authors' 43
  clusters from `cells.txt`, restricted to the reference cells (56,165; every cluster has
  some); labelled `<cluster>_<inferred cell type>`, typed by the authors' own "Inferred cell
  type" (capitalisation normalised; SCEA's standardised label, which sometimes drops their
  hedges, e.g. cluster 18 "undetermined, perhaps optic lobe neurons" -> "adult optic lobe
  neuron", kept as `author_scea_label`). Held (`untyped`): the 8 "undetermined" clusters.
  26 types to map.
- **FBbt mapping (stage 3, curator 2026-10-21):** per author type (`write_type_mappings.py`;
  shared calls with Baker 2021): adult neurotransmitter-class terms (FBbt has no
  central-brain versions, so "... of central brain" maps to the class); 5-HT and DA neurons
  to *adult aminergic neuron* (broad); *adult astrocyte-like glial cell*, *adult Kenyon
  cell*, *adult olfactory projection neuron*, *adult optic lobe neuron*, *eye photoreceptor
  cell*, *adult brain surface glial cell* (brain-only dissection: exact); Tachykinin /
  neuropeptidergic neurons to *adult peptidergic neuron* (broad, their common class); ellipsoid / fan-shaped body cells to *adult central
  complex neuron* (broad); "Neuropeptides in perhaps cholinergic neurons" to *adult
  peptidergic neuron* (the part the authors are sure of). Held (`no term`): clusters naming
  different structures together; clusters the authors leave (mostly) undetermined; two
  classes in one name without stated co-expression ("Neuropeptides/cholinergic neurons";
  curator: two terms only where the annotations or paper state co-expression, else hold);
  "Developmental genes". 26 clusters mapped (13 terms), 17 held (8 untyped, 9 no term).
- **Expression (stage 4).** From the GEO matrices of the four reference libraries (Cell
  Ranger filtered, raw UMI counts), side by side (`combine_matrices.py`; cells `<GEO sample
  dir>_<barcode>`), as CPM. The features are FlyBase annotation ids from the authors' NCBI
  GenBank reference (`Dmel_CG17636`; the authors' script maps them with FlyBase's
  `fbgn_annotation_ID` table): `features_keyed_by: annotation_id` with `annotation_id_prefix:
  Dmel_` (a new `update_gene_ids.py` mode: the gene Chado records for the annotation id):
  17,451 current (3 merges), 30 annotation ids no longer recorded against a gene dropped.
  17,448 genes; 26 clusters, 35,643 rows (extent > 0.2); the 17 held clusters (15,037
  cells) left out. Markers fit the author types (*Gad1* 0.99 GABAergic, *VGlut1* 1.0
  glutamatergic, *ple* / *Vmat* dopaminergic, *alrm* astrocytes, *ey* / *Mef2* Kenyon cells,
  *ninaE* 0.88 photoreceptors, *Tk* 0.93 tachykinin / neuropeptidergic); *repo* is below the
  cutoff everywhere.
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 4 Samples, 4 Assays, 1 Clustering, 26
  Clusters; publication FBrf0249767 from VFB production; `verify_mappings.py` OK (13 FBbt
  terms); the FBbt / FBdv / FBcv terms on the Samples, Assays and Dataset current. Recorded
  in `provenance.json`.

## Baker 2021 (adult brain, acute cocaine study)

Genome Res 2021, PMID 34035044, FBrf0251482; GEO GSE152495 (`baker_2021`). 10x scRNA-seq of
adult brains (20 per sample) of wild-type Canton S (B) flies after acute consumption of
sucrose or sucrose with cocaine, 2 sexes x 2 replicates. Replaces the old FlyBase/SCEA load
FBlc0005515 (sucrose samples only, types merged per sex from SCEA labels) with fresh VFBseq
ids; licence CC-BY-4.0. Curator decisions 2026-10-19, as for Mokashi 2021 (same lab and
pipeline).

- **Data.** The authors integrated all 8 samples (Seurat v3 SCTransform, 10 PCs) and
  clustered them together at resolution 0.8: 36 clusters, named in SCEA's "authors labels"
  (e.g. "CNS glial cell 13"; cluster 16 under two spellings). Their script is published
  (vshanka23/The-Drosophila-Brain-on-Cocaine-at-Single-Cell-Resolution); GEO has each
  sample's Cell Ranger filtered matrix. The script's filters keep 86,223 of 88,991 cells
  (the paper 86,224). The authors' complete per-cell table is in SCEA's FTP folder
  (`E-GEOD-152495.cells.txt`): all 86,223 cells, every sample's count equal to the filters'
  (SCEA's experiment-design download labels only 74,511). A re-run of the authors' script
  (as for Mokashi) gave 36 clusters but a different partition (ARI 0.48 against the
  authors' labels); not used.
- **Scope (curator):** the sucrose (control) cells only (4 Samples): the authors' 36
  clusters, made with all 8 samples, restricted to their sucrose cells.
- **Samples (stage 1):** `build_samples_from_geo.py`, the title pattern matching the
  "<Sex> Sucrose Rep <n>" GSMs only (as corrected, below): 4 Samples / 4 Assays (one 10x
  library each); *adult stage* (methods: aged 3-5 d; GEO gives no age); *adult brain*; sex
  from the corrected titles; Canton S (B), no stock named (plain Canton-S strain
  FBsn0000274 linked). One Clustering.
- **GEO labels corrected (curator 2026-12-22).** GEO's (and the authors' R code's) sex /
  treatment labels are wrong: roX1 / roX2 are in ~98% of cells of libraries 1-4
  (GSM4616550-53) and <7% of 5-8, so 1-4 are male and 5-8 female, against GEO's female
  1-2 / 5-6. Allen et al. 2026, realigned from the FASTQs, label them male sucrose 1-2, male
  cocaine 3-4, female sucrose 5-6, female cocaine 7-8 (each of their samples matches one
  library by barcode), consistent with the sex; their labels are followed
  (`sample_build.title_corrections`). The controls are now libraries 1-2 (male; the former
  Female_Sucrose_1/2 Samples, ids kept under the corrected names) and 5-6 (female; new
  Samples); 3-4 (the former Male_Sucrose_1/2, VFBseq_00003270/3272) are male cocaine and no
  longer loaded. Treatment cannot be checked from the data (activity-regulated genes do
  not separate the libraries).
- **Clusters (stage 2):** `projects/baker_2021/build_clusters.py`: the authors' 36 clusters
  from `cells.txt`, restricted to the sucrose cells (41,562 after the 2026-12-22 correction; every cluster
  has some);
  labelled `<cluster>_<inferred cell type>`, typed by the authors' own "Inferred cell type"
  (SCEA's standardised label kept as `author_scea_label`; it spells cluster 16 two ways).
  Held (`untyped`): the 7 "undetermined" clusters. 22 types to map.
- **FBbt mapping (stage 3, curator 2026-10-21):** per author type (`write_type_mappings.py`;
  the calls shared with Mokashi 2021): adult neurotransmitter-class terms ("Central brain
  ..." to the class; type 2 monoaminergic to *adult aminergic neuron*); *adult CNS glial
  cell* (Glia), *adult astrocyte-like glial cell*, *adult Kenyon cell*, *adult olfactory
  projection neuron*, *adult optic lobe neuron* ("Optic lobe": broad), *eye photoreceptor
  cell*, *adult peptidergic neuron* (Tachykinin/neuropeptidergic: broad, their common class). Held (`no term`): clusters
  naming different structures together; two classes in one name without stated
  co-expression ("Neuropeptides/cholinergic neurons", "GABAergic and monoaminergic
  neurons"); "Central brain neurons type A" (typeable only as neuron). 22 clusters mapped
  (12 terms), 14 held (7 untyped, 7 no term).
- **Expression (stage 4).** As for Mokashi: the GEO matrices of the four sucrose libraries
  side by side (`combine_matrices.py`), as CPM; the features are FlyBase annotation ids
  from the same GenBank reference (`features_keyed_by: annotation_id`): 17,451 current (3
  merges), 30 dropped. 17,448 genes; 22 clusters, 33,197 rows (extent > 0.2); the 14 held
  clusters (14,290 cells) left out (after the 2026-12-22 correction). Markers fit the
  author types (*Gad1* 0.98 central-brain GABAergic, *VGlut1* 1.0 glutamatergic, *ple*
  0.74 / *Vmat* 0.86 dopaminergic, *alrm* / *repo* glia, *ey* Kenyon cells, *ninaE* 0.78
  photoreceptors, *Tk* 0.94 tachykinin / neuropeptidergic).
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 4 Samples, 4 Assays, 1 Clustering, 22
  Clusters; publication FBrf0251482 from VFB production; `verify_mappings.py` OK (12 FBbt
  terms); the FBbt / FBdv / FBcv terms on the Samples, Assays and Dataset current. Recorded
  in `provenance.json`.

## Saavedra 2023 (adult thorax)

Nat Commun 2023, PMID 37582831, FBrf0257286; GEO GSE227038 (`saavedra_2023`). 10x
single-nucleus RNA-seq of dissected adult male thoraces (30 per genotype): a driver-only
control (tub-Gal80ts/+ ; dMef2-GAL4/+) and muscle-specific overexpression of active REPTOR
or FoxO, two technical replicates each. Replaces the old FlyBase/SCEA load FBlc0006361
(control only, 11 types merged) with fresh VFBseq ids; licence CC-BY-4.0. Curator decisions
2026-10-20.

- **Data.** The authors integrated all six libraries (Seurat 4.3, Harmony) and clustered
  them together at resolution 0.3: 17 clusters, annotated against the Fly Cell Atlas
  (three "Unknown cluster"). GEO has the per-library matrices and the authors' per-nucleus
  metadata (`…metadata_Pedro_thorax_10K_final.csv`: barcode, cluster, sample) for all
  45,335 nuclei the paper reports, so no re-run is needed.
- **Scope (curator):** the control nuclei only (14,170): the authors' 17 clusters restricted
  to the control libraries, as for Mokashi and Baker.
- **Samples (stage 1):** `build_samples_from_geo.py`, the title pattern matching the
  "wildtype" GSMs only: 1 Sample / 2 Assays (methods: one nuclei preparation per genotype in
  two 10x channels, "technical replicates"; `sample_groups`); *adult stage* (GEO gives no
  age; methods: about 1-2 weeks, 4-5 d at 18 C then 4 d at 29 C); *adult thorax*; male. The
  control is a cross: `genotype_includes` Scer\GAL4[Mef2.PU] (FBal0288220, FlyBase's for
  the paper) and Scer\GAL80[ts.alphaTub84B] (FBal0147425, unambiguous). One Clustering.
- **Clusters (stage 2):** `projects/saavedra_2023/build_clusters.py`: the authors' 17 clusters
  from their GEO metadata (all 45,335 nuclei checked), restricted to the control libraries
  (14,170 nuclei; every cluster has control nuclei); labelled as the authors give them
  ("0_Indirect flight muscle"), typed by the name. Held (`untyped`): the three "Unknown
  cluster"s.
- **FBbt mapping (stage 3, 2026-10-20):** per author type (`write_type_mappings.py`): adult
  cell terms (*indirect flight muscle cell*, *adult muscle cell*, *adult alary muscle cell*,
  *adult epithelial cell*, *adult fat cell* (*adult thoracic fat cell* since FBbt #2218,
  2026-11-04), *adult tracheocyte*, *adult hemocyte*);
  narrowed by the dissected tissue only where exact (FCA rules): cell body glia to *adult
  VNC cell body glial cell* (CNS-only; the thorax's CNS is the VNC), perineurial glia to
  *adult perineurial glial cell* (not narrowed: the thorax's peripheral nerves have a
  perineurial sheath too); tissue types to their main cell type, broad (as for Calderon):
  ventral nervous system to *adult VNC neuron*, peripheral nervous system to *adult PNS
  neuron*, salivary gland to *adult salivary gland epithelial cell*. 14 clusters mapped (12
  terms), 3 held ("Unknown cluster").
- **Expression (stage 4).** From the GEO matrices of the two control libraries (Cell Ranger 7
  filtered, raw UMI counts, FBgn ids), side by side (`combine_matrices.py`; nuclei
  `<library>_<barcode>`), as CPM. The authors' metadata gives each library's barcodes an
  aggregation suffix (wt1 `-1`, wt2 `-2`, ...); `build_clusters.py` maps them to GEO's
  per-library `-1`, so all 14,170 control nuclei are assigned. Genes: 16,412 current, 80
  secondary (3 merges); 1 split and 2 withdrawn dropped. 16,489 genes; 14 clusters, 3,163
  rows (extent > 0.2; ~230 genes per cluster: single nuclei with ~400 UMIs); the 3 held
  clusters (540 nuclei) left out. The most cluster-specific genes fit the author types
  (muscle *sls*, *bt*, *Zasp52/66*; neurons *para*, *Snap25*; hemocytes *Hml*, *Ppn*;
  adipose *apolpp*; salivary gland *CAH1*).
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 1 Sample (`has_genotype some` the GAL4 and
  GAL80ts alleles), 2 Assays, 1 Clustering, 14 Clusters; publication FBrf0257286 from VFB
  production; `verify_mappings.py` OK (12 FBbt terms); the FBbt / FBdv / FBcv terms on the
  Sample, Assays and Dataset current. Recorded in `provenance.json`.

## Kurmangaliyev 2019 (T4/T5 neurons, 24 and 48 h APF)

eLife 2019, PMID 31687928, FBrf0244060; GEO GSE126139 (`kurmangaliyev_2019`).
Single-cell 10x of GFP+ T4/T5 neurons FACS-sorted from the optic lobes of female
23G12-GAL4 > UAS-H2A::GFP pupae at 24 and 48 h APF; the authors analysed the two stages
separately. Not in the old FlyBase/SCEA load (FlyBase curated only genes for the paper);
licence CC-BY-4.0. Curator decisions 2026-11-16, following Hörmann 2020.

- **Data.** GEO has a CellRanger matrix and the authors' per-cell cluster file per
  library (`GSM3592259_clust24.txt`, `GSM3592260_clust48.txt`: each barcode's subtype
  T4a-d / T5a-d, or "filtered"). SCEA E-GEOD-126139 has no `cells.txt` and labels every
  cell only "mixed T4 and T5", so it isn't used.
- **Samples (stage 1):** `build_samples_from_geo.py`: 2 Samples / 2 Assays (titles
  "T4/T5 <n>h APF", one library per stage, no replicate number: the title regex has no
  `biorep` group). Female (methods); 24 h *pupal stage P6* + *embryonic/larval optic
  lobe*, 48 h *pharate adult stage P8* + *adult optic lobe*, as for Özel. Genotype (a
  cross): `genotype_includes` FBti0134091 P{GMR23G12-GAL4}attP2; UAS-H2A::GFP (a gift
  from Pfeiffer and Rubin) is not identified in FlyBase, so not linked.
- **Clusters (stage 2):** `projects/kurmangaliyev_2019/build_clusters.py`: one entry
  per stage x subtype, 16, 6,631 cells (24 h: 3,071 of 3,833 barcodes; 48 h: 3,560 of
  3,894, the paper's 3,557); "filtered" cells left out. Writes
  `.cache/kurmangaliyev_2019/memberships.tsv.gz` for the expression build.
- **FBbt mapping (stage 3):** Hörmann 2020's type mappings (`type_mapping.from:
  hormann_2020`; `clustering_dirs` 24h: immature, looked up in the `from` project):
  *immature T4a-d / T5a-d neuron* at 24 h, *T4a-d / T5a-d neuron* at 48 h. All 16 loaded.
- **Expression (stage 4):** the two CellRanger matrices (raw UMI counts) side by side
  (`projects/kurmangaliyev_2019/combine_matrices.py`: 7,727 cells, named
  `<stage>_<barcode>`), cell -> cluster from the memberships. FlyBase 6.22 FBgn ids:
  17,369 current, 119 secondary, 3 split and 1 withdrawn dropped, 5 merges. CPM, extent
  > 0.2: 17,483 genes; 16 clusters, 39,484 rows; Dataset gene counts total 10,977,
  filtered 3,270. Markers as in the paper: *dac* in a/b, *bi* (omb) in c/d, *grn* in
  b/c, *TfAP-2* in T4 only, *SoxN* in all.
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 2 Samples, 2 Assays, 2 Clusterings, 16
  Clusters; the publication FBrf0244060 is not yet a VFB `:pub` node, so the minimal
  Publication entity comes from `source.fbrf`; `verify_mappings.py` OK (16 FBbt terms).
  Recorded in `provenance.json`.

## Palmateer 2023 (fru P1 neurons, 48 h APF)

eLife 2023, PMID 36724009, FBrf0255651; GEO GSE160370 (`palmateer_2023`). Single-cell
10x (v3) of fru P1-expressing neurons FACS-sorted (fru P1 > mCD8::GFP) from the CNS
(brain and VNC) of male and female pupae at 48 h APF, 2 libraries per sex. Not in the
old FlyBase/SCEA load; licence CC-BY-4.0. Curator decisions 2026-12-06.

- **Data.** GEO has the authors' Seurat objects for the full (male + female), male and
  female analyses, plus an integrated analysis added at review (not used: the paper's
  results use the merged data). `projects/palmateer_2023/export_seurat.R` reads them
  with base R + Matrix (no Seurat) into `.cache/palmateer/<analysis>/metadata.tsv.gz`,
  and the full object's raw counts as `matrix.mtx.gz` / `features.tsv.gz` (symbols) /
  `barcodes.tsv.gz`.
- **Samples (stage 1):** `build_samples_from_geo.py`: 4 Samples / 4 Assays (titles
  "48hrAPF_<Sex>_rep <n>", one library each); sex from GEO; *pharate adult stage P8* +
  *adult central nervous system*. Genotype (a cross): `genotype_includes`
  Scer\GAL4[fru.P1.B] (FBal0181610) and Mmus\Cd8a[IVS.10xUAS.GFP] (FBal0248274).
  Clusterings linked to their Samples from the objects' per-cell replicate (MR1, MR2,
  FR1, FR2).
- **Clusters (stage 2):** `projects/palmateer_2023/build_clusters.py`: the full analysis
  at `RNA_snn_res.1.2` (113 clusters), male at res.3 (76), female at res.0.7 (87): 276,
  named from the majority `FullAnnotation` (cluster-number suffixes stripped, joint names
  split on commas, "IIp7" read as Ilp7). Seurat cluster ids are the paper's numbering;
  number-only names (including stale numbers such as full clusters 90/91 named "87") are
  unnamed: 118 named, 158 numbered. KC calls the authors mark `*` carry
  `author_confidence: less confident`. Writes `.cache/palmateer/memberships.tsv.gz`
  (each cell in its full cluster and its male or female cluster).
- **FBbt mapping (stage 3):** 21 type mappings (`type_mapping/`). fru P1 is the sorting
  driver, so every cluster maps to *fruitless expressing neuron* (FBbt:00016687) where
  no other mapped term implies fru (none does): numbered clusters as their class anchor
  (`unidentified.class_anchors`, broad), named ones as an additional match. Named types
  map to the adult term of their name (48 h APF is the pharate adult): KC subtypes,
  aminergic and peptidergic neurons, clock neurons, VNC and dsx neurons; joint names to
  each class (e.g. "VNC, dsx"), except the five Kenyon-cell dual typings (e.g. "y_KCs,
  Dopamine"), which broad-match *fruitless expressing neuron* alone. Camta and Lgr3
  Median Bundle (no FBbt term) broad-match it too. All 276 loaded and reviewed.
- **Expression (stage 4):** the full object's raw counts (13,933 features x 25,518
  cells; all three analyses' cells), cell -> clusters from the memberships. Gene symbols
  (CellRanger, BDGP6 Ensembl 92): 13,828 current, 99 secondary, 2 synonyms, 2 split, 2
  merges; unmatched GFP and alphagamma-element:CR3286 dropped. CPM, extent > 0.2: 13,927
  genes; 276 clusters, 851,527 rows; Dataset gene counts total 13,925, filtered 6,411.
  Markers: *fru* in 271 clusters, *dsx* in all 3 dsx-named clusters, *ple* in 5 of 6
  Dopamine-named, *SerT* in 3 of 4 Serotonin-named.
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 4 Samples, 4 Assays, 3 Clusterings,
  276 Clusters; publication FBrf0255651 from `source.fbrf`; `verify_mappings.py` OK (15
  FBbt terms). Recorded in `provenance.json`.

## Park 2025 (Alzheimer's Disease Fly Cell Atlas, controls)

Neuron 2025, PMID 40381615, FBrf0262893; GEO GSE261656 (`park_2025`). Whole-organism
10x snRNA-seq of heads and bodies, female and male, at 10, 20 and 30 days at 29 C, of
flies expressing human Abeta42 or Tau 0N4R pan-neuronally (tub-GAL80ts; nSyb-GAL4 >
UAS-X) and of controls (> UAS-empty); co-clustered by the authors with the FCA and
AFCA. Not in the old FlyBase/SCEA load; no licence stated (CC-BY-4.0 used). Curator
decisions 2026-12-06/07.

- **Scope.** Controls only: the disease-model nuclei express neurotoxic human proteins.
  Only the control GSMs are Samples, and `annotation_build.cell_filter` ({genotype:
  [control]}) restricts the Clusters' counts and the expression to control nuclei
  (`stats.py` applies the same filter to h5ad sources).
- **Samples (stage 1):** `build_samples_from_geo.py`: 12 Samples / 12 Assays (titles
  `control_<age>_<sex>_<tissue>`, one library each); all ages *mature adult stage*;
  tissue *adult head* or *adult postcephalic region*. Genotype (a cross):
  `genotype_includes` Scer\GAL4[nSyb.PS] (FBal0147425) and Scer\GAL80[ts.alphaTub84B]
  (FBal0230185); UAS-empty is not in FlyBase.
- **Clusters (stage 2):** `build_annotations_from_h5ad.py` over the authors' head and
  body AnnData, one Cluster per `adfca_annotation_subcluster` type over all ages: 221
  (head 145 from 161,960 control nuclei, body 76 from 110,369). The subcluster column
  differs from `adfca_annotation` only in the head: 37 ORN subtypes by receptor, and
  'LDH-high cluster' named 'ABeta42-specific cluster' (644 control nuclei; held, no term).
- **FBbt mapping (stage 3):** `type_mapping.from: [lu_2023_afca, li_2022_fca_10x]` (the
  AD-FCA labels follow theirs), with `_head`/`_body` aliases; types neither has are mapped
  in `type_mapping/`: ORN subtypes to their receptor's ORN term (grouped calls to the
  common sensillum-class parent, broad), optic-lobe subtypes, olfactory projection
  neuron, male accessory gland main cells. Held as untyped: 'unannotated', 'neuron N',
  'uncharacterized CNS neuron' (spread over most leiden clusters), 'uncharacterized glial
  cell'. 'choriogenic main body follicle cell and corpus luteum' maps to main body
  follicle cell alone (the two terms are mutually exclusive; 80% of its nuclei express
  chorion genes), as in the FCA. 199 loaded (167 exact, 31 broad, 1 narrow), 22 held;
  all reviewed.
- **Expression (stage 4):** each h5ad's X (log1p CP10k, all 16,219 genes; per-cell CPM
  totals check at 1e6), control nuclei only. Gene symbols with the h5ad's `gene_ids`
  FBgn (`read_genes` reads `ID` or `gene_ids`): 16,132 current, 80 secondary, 4 synonyms,
  1 split, 2 merges; transgenes ABeta42 and hTau0N4Rfull unmatched, dropped. CPM, extent
  > 0.2: 16,214 genes; 199 clusters, 194,596 rows; Dataset gene counts total 16,008,
  filtered 6,913. Markers: own receptor in 18 of 21 single-receptor ORN subtypes,
  *Pka-C1* and *ey* in all three Kenyon cell types, *Cyp4g1* in all oenocyte nuclei.
- **Build (stage 5):** `build_rdf.py`: 1 Dataset, 12 Samples, 12 Assays, 2 Clusterings,
  199 Clusters; publication FBrf0262893 from `source.fbrf`; `verify_mappings.py` OK (180
  FBbt terms). Recorded in `provenance.json`.

## Lee 2025 (comparative drosophilid central brain atlases)

PLoS Biol 2025, PMID 40299832, FBrf0262217; GEO GSE247965 (`lee_2025`). 10x snRNA-seq of
the central brain (optic lobes removed) of 5-day-old mated females of *D. melanogaster*,
*D. simulans* and *D. sechellia*, integrated and annotated together; CC-BY-4.0. The
authors' Seurat object, CellRanger matrices, cell type frequencies and scripts are on
Zenodo (10.5281/zenodo.15016454). Curator decisions 2026-12-07.

- **Scope.** *D. melanogaster* only: 6 Samples / 6 Assays (`build_samples_from_geo.py`,
  titles `snRNA-seq, D. melanogaster central brain, biol rep<n>`); Canton-S; *day 5 of
  adulthood*, *adult central brain*.
- **Clusters (stage 1):** the labels are the Seurat object's identities (`active.ident`),
  not a meta.data column. `export_seurat.R` reads the 7.9 GB rds with base R `readRDS`
  (no Seurat needed); `build_clusters.py` keeps the 49,839 *D. melanogaster* nuclei, one
  Cluster per label (134), with `author_class` from the label. Per-type counts equal the
  authors' `cell_type_freq.tsv`. The 20 integer labels are top-level clusters the
  authors left untyped (12,480 nuclei): unannotated, held (untyped).
- **FBbt mapping (stage 2):** once per type in `type_mapping/` (expanded per cluster).
  Glia: astrocyte-like, ensheathing and cortex glia to the *adult central brain* terms
  (exact); perineurial and subperineurial to the *adult brain* terms (no central brain
  ones). Kenyon cells γ and α'β' exact, αβ subtypes broad; OPN exact. Neurotransmitter,
  monoamine, clock, fru and peptide types broad to the class term; combined peptide labels
  to each peptide's term; FMRFa and RYa (no neuron term) to *adult peptidergic neuron*.
  DOP/SER (a mixture) and Tbh (no Tdc2) to *adult aminergic neuron*. `Unanno_<class>` to
  the class term. Poxn types to *adult GABAergic neuron*: FBbt's *adult ellipsoid body
  R-neuron* has the synonym "DC Poxn-neuron", but that is not enough evidence. Clock_2
  stays *adult pacemaker neuron* (the authors' name) despite weak clock genes. 114 loaded
  (8 exact, 106 broad), 20 held; all reviewed.
- **Expression (stage 3):** from the Zenodo CellRanger 7.1.0 filtered matrices (the run
  the methods describe; GEO's per-sample matrices are an older 5.0.1 run), the six
  libraries side by side (`combine_matrices.py`; cells `rep<n>_<barcode>`). Features by
  FBgn (FlyBase 6.55): 17,841 current, 32 secondary, 1 merge (Or67c + lncRNA:CR44541).
  CPM, extent > 0.2: 17,872 genes; 114 clusters, 168,343 rows; Dataset gene counts total
  14,473, filtered 5,157. Markers: *alrm* in AST, *wrapper* in CTX, *Tret1* in PRN,
  *VGlut1* in all 15 Glu types, *SerT* in SER, *Tdc2* in OCTY, *Gad1* and *Poxn* in Poxn_1.
- **Build:** `build_rdf.py`: 1 Dataset, 6 Samples, 6 Assays, 1 Clustering, 114 Clusters;
  publication FBrf0262217 from `source.fbrf`; `verify_mappings.py` OK (31 FBbt terms).
  Recorded in `provenance.json`.

## Cachero 2026 (developmental VNC atlas, DevSeqVNC)

Nature 2026, PMID 42486976, FBrf0266327 (in FlyBase from the release after FB2026_03);
GEO GSE304221 (`cachero_2026`). 10x scRNA-seq of the ventral nerve cord at 6, 24, 36 and
48 h APF, both sexes; CC-BY-4.0. Each library pools animals of 2-3 stages, both sexes and
several crosses (a DGRP line x a driver/reporter stock), separated per cell by SNP
demultiplexing. The authors integrated all stages and annotated each cell once; their
per-cell metadata are on GitHub (FlyNeuroAtlas/DevSeqVNC, `metadata/`). Curator decisions
2026-12-07/08.

- **Samples:** 24 Samples / 24 Assays, one per 10x library; *P-stage* (the narrowest
  stage common to every library), *ventral nerve cord*, sex mixed, genotypes not linked
  (they vary within a library). GSM9145415 (SITTD8) has no cells in the authors' analysis.
- **Clusters (stage 1):** `export_metadata.R` reads the metadata RDS files with base R;
  `build_clusters.py` makes one Clustering per annotation set: hemilineage x birth time
  (primary / early secondary / secondary), fast neurotransmitter, amines, precursors (NB /
  GMC / earlyNeuron) and glia. Held: hemilineage Unclassified and 27X (no FBbt term),
  hemilineage neurons with no birth time, unassigned glia (86,669 cells).
- **FBbt mapping (stage 2):** once per type in `type_mapping/`. Secondary hemilineage
  clusters to the hemilineage (or single-hemilineage lineage) secondary neuron terms;
  primary clusters to the NB-named hemilineage primary terms where FBbt has them, else the
  lineage primary neuron term (broad); 15B primary (all motor neurons, per the authors) to
  *motor neuron*; classes to the generic terms (broad). MAP glia to *perineurial glial
  cell* (CG6126; "midline-associated perineurial glia" in Lago-Baldaia et al. 2023,
  preprint v1). 112 loaded (42 exact, 70 broad). New primary hemilineage terms
  (FBbt#2262) are tracked in `checks/pending_fbbt_requests.json`: 19 primary clusters are
  re-mapped once FBbt releases them, before publishing.
- **Expression (stage 3):** GEO's per-library CellRanger matrices are unfiltered (every
  barcode); `combine_matrices.py` keeps the authors' 372,561 cells (all genes, so CPM uses
  each cell's full library) from the 23 libraries with cells, named `<library>_<barcode>`.
  Features by FBgn: 17,787 current, 80 secondary, 3 merges (summed; inputs differ);
  FBti/FBtr/TE/transgene features dropped. CPM, extent > 0.2: 17,864 genes; 112 clusters,
  612,217 rows. Markers: *VGlut1*, *Gad1*, *ChAT* in the neurotransmitter clusters; *ple*/
  *DAT*, *SerT*, *Tdc2*, *Hdc* in the amine clusters; *alrm* in astrocytes, *moody* in
  subperineurial and *CG6126* only in MAP glia; *dpn* in NB; *Imp* high in primary and
  *dati* in secondary neurons.
- **Build:** `build_rdf.py`: 1 Dataset, 24 Samples, 24 Assays, 5 Clusterings, 112
  Clusters; `verify_mappings.py` OK (77 FBbt terms). Recorded in `provenance.json`.

## Ariss 2018 (wild-type third instar eye disc)

Nat Commun 2018, PMID 30479347, FBrf0240781; GEO GSE115476, ArrayExpress E-MTAB-7195
(`ariss_2018`). Drop-seq of wandering third instar eye discs, 11 wild-type replicates of
50 discs each; CC-BY-4.0. Not in the old FlyBase/SCEA load. The authors' per-cell
populations are in E-MTAB-7195 (`Cells_and_population.txt`); GEO has the raw DGE counts.
Curator decisions 2026-12-09.

- **Samples (stage 1):** 11 Samples / 11 Assays ("WT replicate <n>" = DMS<n>); *wandering
  third instar larval stage*, *eye-antennal disc* (the dissection kept part of the antennal
  domain; the authors have an antenna population), sex mixed, stock FBst0036303 (y, v;
  attP2; no FlyBase strain). Out of scope: the 3 Rbf mutant replicates and the joint
  wild-type + Rbf clustering (E-MTAB-7194).
- **Clusters (stage 1):** `build_clusters.py`: one Clustering, one Cluster per author
  population (15, named as in the paper), 'other' (146 cells in no population) held.
- **FBbt mapping (stage 2):** per population in `mapping/`. Exact: the dorsal / ventral
  peripodial epithelium and ocellar complex precursor cell terms (defined from this paper),
  embryonic/larval hemocyte, interommatidial precursor cell (INT), and the migratory optic
  stalk surface glial cell for the authors' undifferentiated, dividing 'perineurial glia'.
  Broad: photoreceptors (early / late) to eye photoreceptor precursor cell, SMW to
  interommatidial precursor cell, WG+SPG to larval retinal basal glial cell, PPN and UND to
  eye disc visual progenitor cell, MF / EAB / ANT to epithelial cell of eye-antennal disc.
  New terms requested for MF, PPN, ANT and EAB cells (FBbt#2265, in
  `checks/pending_fbbt_requests.json`): re-mapped once released.
- **Expression (stage 3):** `combine_matrices.py` puts the author cells of the eleven GEO
  DGE matrices side by side (11,415 of 11,416; one DMS2 cell is not in GEO). The DGEs
  carry symbols only; each takes the FBgn of the authors' annotation (Ensembl 90 GTF, every
  symbol unique; by symbol in Chado 35 were ambiguous). Then 16,379 current, 247 secondary,
  9 split and 1 withdrawn, 8 merges (summed); 5 transgene features dropped. CPM, extent >
  0.2: 12,126 rows over 15 clusters. Markers: *Dll* only in ANT, *Lim1* only in EAB, *Hml*
  / *He* only in HEMO, *repo* / *moody* only in WG+SPG, *PCNA* only in SMW, *ImpL2* highest
  in VPE, *elav* in the photoreceptors.
- **Build:** `build_rdf.py`: 1 Dataset, 11 Samples, 11 Assays, 1 Clustering, 15 Clusters;
  `verify_mappings.py` OK (10 FBbt terms). Recorded in `provenance.json`.

## Yeung 2022 (adult compound eye)

Commun Biol 2022, PMID 36517671, FBrf0255275; GEO GSE214510 (`yeung_2022`). 10x
scRNA-seq of dissected compound eyes of Canton-S adults: 1-, 3- and 7-day-old males and
1-day-old females, one library of 40 eyes each; CC-BY-4.0. Not in the old FlyBase/SCEA
load. Each sample was analysed separately; the authors' Seurat objects (one per sample)
are on Zenodo (10.5281/zenodo.23356581), their code on GitHub
(kygithubtokenaccount/Adult-Eye-scRNA-seq-R-codes). Curator decisions 2026-12-09.

- **Samples (stage 1):** 4 Samples / 4 Assays; *day <n> of adulthood*, *eye*, Canton-S
  (FBsn0000274). GEO has no sex characteristic: the GSM title gives it
  (`title_pattern`'s `sex` group, added to `build_samples_from_geo.py` for this).
- **Clusters (stage 1):** `export_seurat.R` exports each object (base R) and
  `build_clusters.py` takes each cell's active identity (the authors' cell type), splitting
  R7 and R8 by rhodopsin (Rh3 / Rh4 / DRA / dorsal-third R7; Rh5 / Rh6) with the cluster
  numbers of `2_Seurat_code.R`. That code matches the 1- and 3-day objects exactly; the
  7-day object holds only the resolution-0.8 clusters, so DRA and dorsal-third R7 are not
  split off there (in Rh3 and Rh4); the female object has its own clusters and only four
  types (R1-6, R7, R8, 2,3_Pigments), so R7 and R8 are not split. One Clustering per
  sample, Clusters named `<clustering>_<type>`: 32, 29,084 cells, none held.
- **FBbt mapping (stage 2):** per author type (`type_mapping/`), copied to each cluster.
  Exact: outer photoreceptor (R1-6), R7, R8, pale / yellow R7 (Rh3 / Rh4), pale / yellow
  R8 (Rh5 / Rh6), cone cell, primary pigment cell; 7-day Rh3 (with DRA cells) pale R7 at
  medium confidence. Broad: DRA to dorsal margin photoreceptor cell (the paper reads it as
  DRA R7s and R8s), dorsal-third R7 to yellow R7, 2,3_Pigments to pigment cell. Reviewed.
- **Expression (stage 3):** from GEO's CellRanger 6 filtered matrices (raw counts, FBgn
  ids), the four libraries side by side (`combine_matrices.py`; every clustered cell is in
  them; cells the authors removed are unassigned). Not the objects' counts: those are
  SoupX-corrected and non-integer, and correction only trims the ambient photoreceptor
  signal (*ninaE* in 1-day male 2,3_Pigments: 98% of cells raw, 86% corrected). 13,885
  current, 77 secondary, 1 split, 1 withdrawn; 1 merge (CG11566 + stg1, zero everywhere).
  CPM, extent > 0.2: 57,667 rows over 32 clusters. Markers: each *Rh* gene at 98-100% in
  its own clusters (*Rh3* also in DRA and dorsal-third R7, *Rh4* in dorsal-third R7);
  *hth* only in DRA; *ct* in Cone (and 3-day 1_Pigment). Ambient *ninaE* is in every
  cluster.
- **Build:** `build_rdf.py`: 1 Dataset, 4 Samples, 4 Assays, 4 Clusterings, 32 Clusters;
  `verify_mappings.py` OK (11 FBbt terms). Recorded in `provenance.json`.

## Park 2022 (adult central brain, thirst)

Curr Biol 2022, PMID 35963239, FBrf0254641; GEO GSE207799 (`park_2022`). 10x scRNA-seq
of adult central brains (3-day-old, 1:1 male:female) of 0273-GAL4 > UAS-mCD8::mCherry
flies, sated, water-deprived 6 h or 12 h, or rehydrated, two libraries each; CC-BY-4.0.
The authors' integrated Seurat object (all eight libraries, 184 cell types) is on GEO.
Curator decisions 2026-12-09: **sated libraries only** (the deprivation series is a
perturbation), all 184 types loaded.

- **Samples (stage 1):** 2 Samples / 2 Assays (`title_pattern` keeps the sated GSMs);
  *day 3 of adulthood*, *adult central brain*, sex mixed; genotype includes
  Scer\GAL4[0273-G4] (FBal0283998; the UAS-mCherry names no construct, so left out).
- **Clusters (stage 1):** the object's per-cell metadata, exported to
  `.cache/park_2022/metadata.tsv.gz`, read by `build_clusters.py`: one Cluster per
  `celltype_ann` type (e.g. `31_ACh`, `13_LF-EB`), counting sated cells (`stim` sat00)
  only, `author_class` from `celltype`. 184 clusters, 15,464 cells; 12 types have 3-5
  sated cells.
- **FBbt mapping (stage 2):** 28 author types (`type_mapping/`), copied to each cluster.
  A type the authors split into numbered subclusters maps broad to the type's term (the
  ACh / GABA / Glut subclusters to adult cholinergic / GABAergic / glutamatergic neuron,
  PAM, KC subtypes, glia); a single-cluster type maps exact (olfactory PNs, LF-EB ring
  neurons, gamma KCs, 5HT, OA, IPCs, clock neurons). Reviewed 2026-12-10: SF-EB as ring
  neuron (broad, medium; FBbt files ring neurons as large field); mFB as adult central
  complex neuron (no ple / DAT, all Gad1, so not PPM3 mFB); Other-ACh-DA as adult
  dopaminergic neuron (ple 96%, ChAT 40%: two classes only where both apply to most
  cells); OtherNeurons held (typeable only as neuron). 175 broad, 7 exact, 2 held.
- **Expression (stage 3):** from GEO's CellRanger filtered matrices (`.h5`, raw counts,
  FBgn ids) of the two sated libraries side by side (`combine_matrices.py`, reads the
  `.h5` with h5py). Every clustered cell is present, and its UMI / feature totals equal
  the object's `nCount_RNA` / `nFeature_RNA`; 3,995 other barcodes are unassigned. The
  object's SCT data are normalised, so not used. 17,591 current, 119 secondary, 3 split
  dropped, 1 withdrawn (snRNA:U3), the 3 transgene features (mCherry, Gal4AD, Gal4DB)
  dropped; 5 merges. CPM, extent > 0.2: 515,399 rows over 182 clusters; Dataset gene
  counts total 13,485, filtered 7,995. Clusters of 3-5 cells keep ~4,000 genes each (one
  cell passes 0.2). Markers: *ple* at 100% in DA / PAM; *VGlut1*, *Gad1* in their
  classes; *Trhn* / *SerT* in 5HT; *Tdc2* in OA and TA; *repo* in glia; *Ilp2 / 3 / 5*
  top in IPCs (46%). *Pdf* is in no cluster (LNv somata likely outside the dissection).
- **Build:** `build_rdf.py`: 1 Dataset, 2 Samples, 2 Assays, 1 Clustering, 182 Clusters;
  `verify_mappings.py` OK (23 FBbt terms). 13 new FBgns (genes release at publish).
  Recorded in `provenance.json`.
