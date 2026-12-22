# vfb-scRNAseq

Produce RDF metadata for *Drosophila* single-cell RNA-seq data: dataset / sample
/ cluster annotations, linking clusters to **FBbt** anatomy terms, plus summary
expression statistics (extent and level per cluster × gene) computed the FlyBase way.

This repo is built on the [atlas-chat](https://github.com/Cellular-Semantics/atlas-chat)
template and is the **master copy** of the VFB scRNAseq LinkML schema. It replaced
[`VirtualFlyBrain/vfb-scRNAseq-ontology`](https://github.com/VirtualFlyBrain/vfb-scRNAseq-ontology)
(FlyBase/SCEA data, FBlc ids), which was archived in November 2026.

See [`docs/DESIGN.md`](docs/DESIGN.md) for the design decisions and external
conventions behind the structure below (the two-schema split, the `VFBseq` id
policy, FBbt mapping & term-request intake, and the FlyBase expression-stat
definitions).

## Two schemas, two jobs

- **Working / annotation format** — `projects/<id>/cell_type_annotations.json`
  (atlas-chat shape). Where curation happens: cluster labels, the generated
  literature reports, and the proposed FBbt mapping.
- **Publishing format** — `src/vfb_scrnaseq/schema/VFB_scRNAseq_schema.yaml`
  (LinkML). The RDF target: `Dataset / Sample / Assay / Clustering / Cluster`,
  the FBbt `cell_type` link, and the expression slots. **This file is the master
  copy** (imported from the old repo and extended here since).

## Pipeline (cell-type-annotation focus)

```
project config (+ project script for bespoke clusterings)
  -> author clusters + samples    (GEO: build_annotations_from_geo.py, build_samples_from_geo.py;
                                   ArrayExpress + h5ad: build_samples_from_arrayexpress.py,
                                   fetch_h5ad.py, build_annotations_from_h5ad.py;
                                   other author files: a project build_clusters.py)
  -> per-type reports             (write-cell-type-report agent)
  -> FBbt mapping + human review  (map-clusters-to-fbbt agent; expand_type_mappings.py;
                                   collate_mapping.py -> mapping.tsv)
  -> metadata RDF/OWL             (build_rdf.py -> metadata/)
  -> current FlyBase gene ids     (update_gene_ids.py)
  -> expression stats + OWL       (build_expression.py -> expression/)
```

To add a dataset, follow *Adding a new dataset* in [`docs/DESIGN.md`](docs/DESIGN.md#adding-a-new-dataset).

## Identifiers

Every published entity gets an opaque, registry-backed **`VFBseq_########`** IRI
(`src/vfb_scrnaseq/ids.py`, registry in `id_registry/`). GEO/SRA accessions
(GSE/GSM/PRJNA/SRP/GPL) are **cross-references**, carried in the schema's
`site` / `accession` slots — never used as the IRI. (Identifiers previously came
from FlyBase; that authority is being dropped.)

Ids are not final until published on the live VFB site: until an entity is in a VFB
release it may still be re-keyed, re-minted or dropped (docs/DESIGN.md, *Identifiers*).

## Projects

- `projects/kurmangaliyev_2020/` — Kurmangaliyev et al. 2020, *Drosophila* visual
  system developmental atlas ([GSE156455](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156455),
  PMID 33125872): the 24-96h main dataset (196 clusters) and the 0-24h early
  dataset (110 clusters); 232 with an FBbt term are loaded. Replaces the old FlyBase/SCEA
  load (FBlc0006237).
- `projects/davie_2018/` — Davie et al. 2018, ageing adult brain atlas
  ([GSE107451](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107451),
  PMID 29909982), 57K 10x set (125 clusters; 82 with an FBbt term are loaded).
  Replaces the old FlyBase/SCEA load (FBlc0006090).
- `projects/li_2022_fca_10x/` and `projects/li_2022_fca_ss2/` — Fly Cell Atlas, Li et
  al. 2022 (PMID 35239393), from ArrayExpress
  ([E-MTAB-10519](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-10519) 10x,
  [E-MTAB-10628](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-10628)
  Smart-seq2) and the authors' per-tissue h5ad analyses: 17 analyses each, one entry
  per author annotation (370 and 237; 335 and 211 with an FBbt term are loaded).
  FBbt mappings are made once per author type and shared. Replaces the old SCEA-based
  loads (FBlc0003846 / 4307 / 4785).
- `projects/ozel_2021/` — Özel et al. 2021, optic lobe developmental atlas (PMID
  33149298; [GSE142787](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142787)):
  five pupal stages and adult, one Clustering per stage (plus the authors' P50 T4/T5
  subtypes): 1,238 author identities, 528 with an FBbt term loaded (immature terms to
  the pupal stage). Replaces the old FlyBase/SCEA load (FBlc0005659).
- `projects/li_2017/` — Li, Horns et al. 2017, olfactory projection neurons (PMID
  29149607; [GSE100058](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100058)):
  Smart-seq2 of sorted PNs, the GH146 24 h APF clusters and the Mz19 developmental
  series (per-cell assignments from the authors' repository): 45 entries, 22 loaded (mature
  PN types from 48 h APF; FBbt's pupal PN types, FBbt #2220, at 24 h / 36 h). Curated before Xie 2021, which reuses its 24 h cells.
- `projects/xie_2021/` — Xie et al. 2021, olfactory projection neurons through development
  (PMID 33427646; [GSE161228](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161228)):
  Smart-seq2 of sorted PNs at 0 h, 24 h, 48 h APF and adult (main pan-PN and knot⁺
  analyses, per stage): 118 author types per stage, 94 loaded (adult PN terms by lineage
  from 48 h; FBbt's pupal PN and APL terms, FBbt #2220, at 0 h / 24 h); its 24 h cells are Li 2017's,
  whose Samples are reused.
- `projects/allen_2020/` — Allen et al. 2020, adult ventral nerve cord atlas (PMID
  32314735; [GSE141807](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141807)):
  Drop-seq, 5-day-old females and males; the authors' 120 clusters, with per-cell
  assignments recovered by re-running their published pipeline: 120 clusters, 106 loaded
  (hemilineage secondary neuron terms, with the authors' neurotransmitter class; Notch
  classes for unseparated hemilineage pairs; neurotransmitter classes; glia, sperm).
  Replaces the old FlyBase/SCEA load (FBlc0005603).
- `projects/ing_simmons_2021/` — Ing-Simmons et al. 2021, gastrulating embryos (PMID
  33795866; [E-MTAB-9304](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-9304)):
  10x, whole embryos at 2.5-3.5 h; controls only (the gd7 / Toll mutant embryos left out),
  the authors' 15 clusters restricted to the control cells: 13 loaded (embryonic germ-layer
  and structure cell terms), 2 neural clusters held. Replaces the old FlyBase/SCEA load
  (FBlc0006191).
- `projects/calderon_2022/` — Calderon et al. 2022, embryonic development 0-18 h (PMID
  35926038; [GSE190147](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190147)):
  sci-RNA-seq3 of nuclei from 11 overlapping collection windows; the authors' clusters
  in 2-hour windows of modelled nuclear age (9 windows, 268 clusters) and their neuronal
  re-clusterings: 299 clusters, 223 loaded (embryonic cell terms and somatic cell terms of
  primordia). Replaces the old FlyBase load (FBlc0007797).
- `projects/avalos_2019/` — Brunet Avalos et al. 2019, first-instar larval brain (PMID
  31746739; [GSE134722](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134722)):
  10x, fed larvae only (starved samples left out); the authors' 29 clusters, per-cell
  assignments from their UCSC Cell Browser dataset: 28 loaded (larval neuron, neuroblast,
  Kenyon cell, glia and other larval cell terms), 1 held. Replaces the old FlyBase/SCEA
  load (FBlc0005362).
- `projects/mokashi_2021/` — Mokashi et al. 2021, adult brain, developmental alcohol study
  (PMID 34366927; [GSE172231](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172231)):
  10x, reference-medium samples only; the authors' 43 clusters, per-cell assignments from
  their per-cell table in SCEA: 26 loaded (adult neurotransmitter-class and brain cell-type
  terms), 17 held. Replaces the old FlyBase/SCEA load (FBlc0005420).
- `projects/baker_2021/` — Baker et al. 2021, adult brain, acute cocaine study (PMID
  34035044; [GSE152495](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152495)):
  10x, sucrose (control) samples only; the authors' 36 clusters, per-cell assignments from
  their per-cell table in SCEA: 22 loaded (adult neurotransmitter-class and brain cell-type
  terms), 14 held. Replaces the old FlyBase/SCEA load (FBlc0005515).
- `projects/saavedra_2023/` — Saavedra et al. 2023, adult thorax (PMID 37582831;
  [GSE227038](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227038)): 10x
  single-nucleus, driver-only controls; the authors' 17 clusters from their GEO metadata:
  14 loaded (adult muscle, glia, neuron, fat, trachea, hemocyte, epithelial and salivary
  gland cell terms), 3 held. Replaces the old FlyBase/SCEA load (FBlc0006361).
- `projects/hormann_2020/` — Hörmann et al. 2020, T4/T5 neurons through pupal
  development (PMID 32238425; [GSE147987](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147987)):
  FACS-sorted T4/T5 neurons at five pupal stages, one Clustering per stage of the
  authors' 8 subtype clusters (from their labels in the Single Cell Expression Atlas):
  all 40 loaded (immature subtype terms to the pupal stage); samples linked to the
  split-GAL4 genotype (FBco). Replaces the old FlyBase/SCEA load (FBlc0006305).
- `projects/kurmangaliyev_2019/` — Kurmangaliyev et al. 2019, T4/T5 neurons at 24 and 48 h
  APF (PMID 31687928; [GSE126139](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126139)):
  FACS-sorted T4/T5 neurons from female optic lobes, one Clustering per stage of the
  authors' 8 subtype clusters (from their per-cell files on GEO): all 16 loaded, with
  Hörmann 2020's mappings (immature subtype terms at 24 h); samples linked to the GAL4
  insertion (FBti). Not in the old FlyBase/SCEA load.
- `projects/palmateer_2023/` — Palmateer et al. 2023, fru P1 neurons at 48 h APF
  (PMID 36724009; [GSE160370](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160370)):
  FACS-sorted fru P1-expressing neurons from male and female pupal CNS, one Clustering
  each for the authors' full, male and female analyses (from their Seurat objects on
  GEO): all 276 clusters loaded, every one as a fruitless expressing neuron and the
  named ones also as their type; samples linked to the fru P1 GAL4 and UAS-mCD8::GFP
  alleles (FBal). Not in the old FlyBase/SCEA load.
- `projects/park_2025/` — Park et al. 2025, Alzheimer's Disease Fly Cell Atlas
  (PMID 40381615; [GSE261656](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261656)):
  whole-organism snRNA-seq of heads and bodies at 10, 20 and 30 days, controls only
  (12 Samples), one Clustering each for the authors' head and body analyses (from their
  AnnData files on GEO), one Cluster per `adfca_annotation_subcluster` type counting
  control nuclei only: 199 of 221 loaded, with the AFCA/FCA mappings plus 37 ORN
  subtypes; samples linked to the nSyb-GAL4 and tub-GAL80ts alleles (FBal). Not in the
  old FlyBase/SCEA load.
- `projects/lee_2025/` — Lee et al. 2025, comparative central brain atlases of three
  drosophilids (PMID 40299832; [GSE247965](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247965)):
  D. melanogaster only, 5-day-old mated females, optic lobes removed (6 Samples). One
  Clustering with the authors' final cell type labels (identities of their Seurat object
  on Zenodo): 114 types loaded, 20 untyped clusters held; expression from their
  CellRanger 7.1.0 matrices on Zenodo.
- `projects/cachero_2026/` — Cachero et al. 2026, developmental atlas of the ventral
  nerve cord (PMID 42486976; [GSE304221](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE304221)):
  6-48 h APF, both sexes, 24 libraries. Five Clusterings of the authors' per-cell labels
  (hemilineage x birth time, neurotransmitter, amines, precursors, glia): 112 loaded, 4
  held; expression from GEO's per-library matrices.
- `projects/ariss_2018/` — Ariss et al. 2018, wild-type third instar eye disc (PMID
  30479347; [GSE115476](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115476),
  ArrayExpress E-MTAB-7195): Drop-seq, 11 replicates. One Clustering of the authors'
  per-cell populations: 15 loaded, 'other' held; expression from GEO's per-replicate DGE
  counts.
- `projects/yeung_2022/` — Yeung et al. 2022, adult compound eye (PMID 36517671;
  [GSE214510](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214510)): 10x, 1-, 3-
  and 7-day males and 1-day females, one library each. One Clustering per sample of the
  authors' cell types (Seurat objects on Zenodo), R7 / R8 split by rhodopsin where their
  code applies: 32 loaded; expression from GEO's per-library CellRanger matrices.
- `projects/park_2022/` — Park et al. 2022, adult central brain under thirst (PMID
  35963239; [GSE207799](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207799)):
  10x, the two sated libraries only. One Clustering of the authors' 184 cell types
  (integrated Seurat object on GEO), sated cells: 182 loaded, 2 held; expression from
  GEO's per-library CellRanger matrices.
- `projects/dopp_2024/` — Dopp et al. 2024, adult central brain across the sleep-wake
  cycle (PMID 38263460; [GSE221239](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221239)):
  10x, DGRP lines pooled per run; undisturbed sleep and wake cells only, one Sample per
  line x run. One Clustering of the authors' 25 annotated cell types (SCope loom): 25
  loaded; expression from GEO's per-run CellRanger matrices.
- `projects/konstantinides_2022/` — Konstantinides et al. 2022, larval optic lobe
  atlas (PMID 35388222; [GSE167266](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167266)):
  wandering L3 optic lobes, one Clustering of the authors' 95 L3 clusters, typed from the
  authors' labels in the Single Cell Expression Atlas; 75 with an FBbt term loaded
  (immature neuron and larval progenitor terms). Replaces the old FlyBase/SCEA load
  (FBlc0006404).
- `projects/lu_2023_afca/` — Aging Fly Cell Atlas, Lu et al. 2023 (PMID 37319212;
  [GSE218661](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE218661)): head and
  body at 30/50/70 days, co-analysed with the FCA's 5-day head/body samples (reused
  from `li_2022_fca_10x`, not duplicated): 164 author types over all ages, 143 with an
  FBbt term loaded. Replaces the old FlyBase/SCEA load (FBlc0006422: per-age
  FBlc0006423 / 6887 / 7347 and their sex sub-datasets).

## Layout

```
src/vfb_scrnaseq/
  schema/VFB_scRNAseq_schema.yaml   # MASTER LinkML schema
  schemas/                          # JSON Schemas: FBbt mapping, term request, samples, provenance
  templates/                        # generic reports/ README
  ids.py        # VFBseq id minting (registry-backed, idempotent)
  build.py      # curated annotations + samples -> entity records (+ mints Cluster ids)
  emit.py       # entities -> validate + flat RDF (linkml-convert) + OWL (linkml-owl)
  stats.py      # FlyBase-style expression extent/level per cluster x gene
  project_config.py / ingest.py / pub.py   # config knobs, GEO SOFT ingest, :pub lookup
  ingest_arrayexpress.py / ingest_h5ad.py  # ArrayExpress IDF/SDRF; AnnData obs/var/matrix (h5py)
  h5ad_compress.py                  # lossless HDF5-gzip recompression of cached h5ad files
scripts/                                 # dataset-agnostic pipeline + CI check scripts
tests/                                   # pytest suite (run in CI)
docs/DESIGN.md                           # design decisions, curation rules, per-project notes
.claude/agents/map-clusters-to-fbbt.md   # FBbt mapper (curation rules built in)
.claude/agents/write-cell-type-report.md # per-type background reports
.claude/agents/fbbt-term-request.md      # draft FBbt term request (curator sign-off only)
.claude/hooks/                           # validate mapping/report/sample/provenance files on write
.claude/skills/                          # local-paper-index, anndata-zarr-summary
checks/                                  # FBbt / FlyBase release-check records + pending term requests
projects/kurmangaliyev_2020/             # first worked example (visual system development)
projects/davie_2018/                     # adult brain, ageing
projects/li_2022_fca_10x/, li_2022_fca_ss2/  # Fly Cell Atlas (ArrayExpress + h5ad)
projects/lu_2023_afca/                   # Aging Fly Cell Atlas (GEO + h5ad; reuses FCA samples)
projects/ozel_2021/                      # optic lobe developmental atlas (GEO + Seurat objects via R)
projects/konstantinides_2022/            # larval optic lobe (GEO + Seurat object; SCEA author labels)
projects/hormann_2020/                   # pupal T4/T5 neurons (GEO matrices; SCEA author labels)
projects/allen_2020/                     # adult VNC (GEO DGE matrices; clusters by re-running the authors' Seurat 2 pipeline)
projects/li_2017/                        # olfactory PNs (GEO per-cell samples; authors' repo assignments)
projects/xie_2021/                       # olfactory PNs through development (GEO h5ads; reuses Li 2017 samples)
projects/ing_simmons_2021/               # gastrulating embryos (ArrayExpress; SCEA author labels; controls only)
projects/calderon_2022/                  # embryonic development (GEO; authors' portal Seurat objects via R)
projects/avalos_2019/                    # first-instar larval brain (GEO; authors' UCSC Cell Browser labels; fed only)
projects/mokashi_2021/                   # adult brain (GEO; authors' SCEA per-cell table; reference medium only)
projects/baker_2021/                     # adult brain (GEO; authors' SCEA per-cell table; sucrose controls only)
projects/saavedra_2023/                  # adult thorax (GEO; authors' per-nucleus metadata; controls only)
projects/kurmangaliyev_2019/             # pupal T4/T5 neurons (GEO matrices + authors' per-cell clusters; Hörmann's mappings)
projects/palmateer_2023/                 # pupal fru P1 neurons (authors' Seurat objects on GEO, read with base R)
projects/park_2025/                      # AD Fly Cell Atlas head + body (authors' AnnData on GEO; controls only)
projects/lee_2025/                       # adult central brain cell types (authors' Seurat object + matrices on Zenodo)
projects/cachero_2026/                   # pupal VNC hemilineages and glia (authors' metadata on GitHub + GEO matrices)
projects/ariss_2018/                     # larval eye disc (GEO DGE counts + authors' per-cell populations on ArrayExpress)
projects/yeung_2022/                     # adult compound eye (authors' Seurat objects on Zenodo + GEO matrices)
projects/park_2022/                      # adult central brain, sated (authors' Seurat object + matrices on GEO)
projects/dopp_2024/                      # adult central brain, sleep / wake (authors' SCope loom + GEO matrices)
metadata/                                # VFB-loadable metadata OWL, one per project
expression/                              # VFB-loadable expression OWL (.owl.gz), one per project
id_registry/                             # minted-id registry (JSON)
```

## Develop & run

The environment is managed with **uv** (`pyproject.toml` + `uv.lock`); run
everything via `uv run` so the locked deps (linkml, linkml-owl, …) are used.

```sh
uv sync                      # create/update the .venv from uv.lock
uv run pytest                # tests

# full pipeline for a project (GEO -> working JSON -> RDF + OWL):
uv run python scripts/build_annotations_from_geo.py --project kurmangaliyev_2020
uv run python scripts/build_samples_from_geo.py     --project kurmangaliyev_2020
uv run python scripts/flybase_pub_entities.py   --fbrf FBrf0247594              # genetic entities FlyBase curated for the paper (scoping samples)
uv run python scripts/assign_placeholders.py        --project kurmangaliyev_2020
uv run python scripts/collate_mapping.py            --project kurmangaliyev_2020
uv run python scripts/verify_mappings.py            --project kurmangaliyev_2020   # FBbt terms current (OLS)
uv run python scripts/build_rdf.py                  --project kurmangaliyev_2020   # -> .ttl + .ofn + metadata/*.owl (mints Cluster ids)
uv run python scripts/update_gene_ids.py            --project kurmangaliyev_2020   # needs psql (FlyBase Chado)
uv run python scripts/check_merged_genes.py         --project kurmangaliyev_2020   # merged genes' counts can be summed
uv run python scripts/build_expression.py           --project kurmangaliyev_2020   # -> expression/*.owl.gz
uv run python scripts/build_rdf.py                  --project kurmangaliyev_2020   # again: adds the gene counts

# ArrayExpress + h5ad projects (e.g. the Fly Cell Atlas) start differently:
uv run python scripts/build_samples_from_arrayexpress.py --project li_2022_fca_10x
uv run python scripts/fetch_h5ad.py                      --project li_2022_fca_10x   # -> .cache/h5ad/
uv run python scripts/build_annotations_from_h5ad.py     --project li_2022_fca_10x
uv run python scripts/expand_type_mappings.py            --project li_2022_fca_10x   # type_mapping/ -> mapping/
# (bespoke layouts use a project script, e.g. projects/davie_2018/build_clusters.py)

# the CI checks
uv run python scripts/validate_project_files.py
uv run python scripts/check_mapping_tsv.py
uv run python scripts/check_generic_types.py             # no cluster loaded as just cell/neuron
uv run python scripts/check_sources.py                   # provenance agrees with config + build outputs
uv run python scripts/check_sources_online.py            # config ids/titles against PubMed, FlyBase, GEO (also weekly)
uv run python scripts/check_entity_links.py              # every entity links the types it should
uv run python scripts/write_fbgn_list.py --check         # FBgn list covers every expressed gene

# the weekly release checks (also run by .github/workflows/fbbt-release-check.yml)
uv run python scripts/check_fbbt_release.py [--force] [--dry-run]
uv run python scripts/check_flybase_release.py [--dry-run] [--epseq PATH]   # one issue per FlyBase release
```

Cell-type FBbt mapping itself runs as Claude Code subagents (`map-clusters-to-fbbt`)
against the OLS MCP — see `docs/DESIGN.md`.

## Curation rules (summary)

One row per author cluster (never merged by type); typing from the authors, not
re-analysis; *composed primarily of*; no FBbt term → held (listed in `mapping.tsv`
with a reason, not loaded); no routine new-term
requests from expression alone; stage on Samples, on Clusters only when determined
from the cluster's expression. Details: [`docs/DESIGN.md`](docs/DESIGN.md#general-curation-rules).

## Getting changes into VFB

**Merging here does not update VFB.** VFB loads these files from its OWL server
(<http://virtualflybrain.org/data/VFB/OWL/>), and nothing copies them there
automatically. After a change to `metadata/` or `expression/` is merged:

1. Someone with access to the VFB cluster runs the vfb-k8s `scrnaseq-publish` workflow:
   `argo -n pipeline submit --from wftmpl/scrnaseq-publish`. It publishes this repo's
   `main` (`scripts/release_files.py`: `VFB_scRNAseq_metadata_<project>.owl` and the
   unzipped `VFB_scRNAseq_exp_<project>.owl`, replacing every earlier
   `VFB_scRNAseq_*` dataset file). The genes file, `VFB_scRNAseq_genes.owl` from
   [vfb-scRNAseq-gene-annotations](https://github.com/VirtualFlyBrain/vfb-scRNAseq-gene-annotations),
   is published separately, after a release there, by the `genes-publish` workflow:
   `argo -n pipeline submit --from wftmpl/genes-publish`.
2. The change reaches the site with the next VFB data release, which reads the files
   from the OWL server.

When a dataset is added, removed or renamed, or its number of clusters changes, update
the dataset tables on the VFB site docs once the release is live
([VFB2](https://github.com/VirtualFlyBrain/VFB2): `content/en/docs/Data/scRNAseq/_index.md`
and `content/en/docs/Data/stages.md`; step 13 of *Adding a new dataset* in
`docs/DESIGN.md`).

When the expressed genes change (`expression/FBgn_list.txt`), rebuild and release
vfb-scRNAseq-gene-annotations first, so every gene has its Gene class. The loaders'
expectations are listed under *What VFB's loaders and indexers expect* in
`docs/DESIGN.md`.

## Licence

MIT (`LICENSE`), which also carries the notice for the parts adapted from the
atlas-chat / [Atlas-reporter](https://github.com/Cellular-Semantics/Atlas-reporter)
template (MIT, Cellular Semantics). `projects/allen_2020/rerun/` reproduces the analysis
of [aaron-allen/VNC_scRNAseq](https://github.com/aaron-allen/VNC_scRNAseq) (GPL-3.0); see
its README.

## Status

All seventeen projects are curated and built. Every mapped cluster has been reviewed, and
each project has validated metadata OWL (`metadata/`), summary expression OWL
(`expression/`, CPM for every dataset) and a `provenance.json`. Gene ids in the
expression output are mapped to current FlyBase genes (`scripts/update_gene_ids.py`;
see *Expression statistics* in `docs/DESIGN.md`). A weekly workflow
(`fbbt-release-check.yml`) re-checks the FBbt terms on each new FBbt release, opens
an issue when a FlyBase release changes a gene id in use, and reminds when a pending
FBbt term request is closed (`checks/`).

The files are published to VFB's OWL server (see *Getting changes into VFB*), replacing
the 24 old FlyBase/SCEA scRNAseq files (FBlc ids), which stay in the archived
VirtualFlyBrain/vfb-scRNAseq-ontology repo.
No FBbt requests are pending: those tracked in `checks/pending_fbbt_requests.json`
(#2216, #2218, #2219, #2220) were all released in FBbt 2026-11-02 and their clusters
remapped.
