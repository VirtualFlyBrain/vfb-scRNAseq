# vfb-scRNAseq

RDF/OWL metadata (+ summary expression) for *Drosophila* scRNAseq datasets, with
clusters mapped to FBbt, for loading into Virtual Fly Brain. Read `README.md`, then
`docs/DESIGN.md` — especially **General curation rules** and **Adding a new dataset**.

## Curation rules (summary; details in docs/DESIGN.md)

- One row per **author cluster**; never merge clusters by cell type.
- Type clusters from what the **authors** say (GEO metadata / paper / supp tables);
  do not overturn or hedge their typing from our own reading of the data.
- Cluster → FBbt is *composed primarily of* (RO:0002473).
- No adequate FBbt term → the cluster is **held** (no generic fallback): listed in
  `mapping.tsv` with a `hold_reason`, but **not loaded** (no id, entity or expression).
- New FBbt terms from gene expression alone are the exception. **Never open an FBbt
  term-request issue without explicit curator sign-off**; when one is opened, add it
  to `checks/pending_fbbt_requests.json`.
- Stage goes on Samples; on a Cluster only if determined from its own expression.
- Narrow a generic type by the dissected tissue only where the tissue makes the
  tissue-specific FBbt term exact; hold clusters that could only be typed as *cell* or
  *neuron* (CI: `scripts/check_generic_types.py`; published exceptions in
  `checks/generic_type_exceptions.json`).
- Samples from a defined line link its FlyBase strain (`strain`, FBsn) wherever one
  exists, plus the FlyBase stock (`stock`) where the paper names one (strain alone if
  none is named or FlyBase dropped it; `scripts/flybase_stock_strains.py`); samples from
  a cross (e.g. split-GAL4 > UAS) link the genetic entities instead
  (`genotype_includes`, GENO:0000222: FBco / FBal / FBtp / FBti).
- Every entity links each related entity type (docs/DESIGN.md *Entity links*;
  `scripts/check_entity_links.py`). A Clustering links the Samples its cells came
  from, taken from the authors' per-cell sample/library data where it exists; a gap
  needs a recorded reason (`unclustered_samples`, `no_clusters`).
- Reuse identical Samples/Assays from another study by their existing VFBseq ids
  (never mint duplicates); if that study isn't curated yet, tell the curator and
  suggest curating it first.

## Conventions

- Environment: `uv` (`uv sync`, `uv run ...`). Run the CI checks locally before
  committing: `uv run pytest`, `uv run python scripts/validate_project_files.py`,
  `uv run python scripts/check_mapping_tsv.py`, `uv run python scripts/check_generic_types.py`,
  `uv run python scripts/check_sources.py` (provenance against config and build outputs),
  `uv run python scripts/check_entity_links.py`,
  `uv run python scripts/write_fbgn_list.py --check` (fails when new expression adds genes),
  `uv run python scripts/write_flybase_entity_list.py --check` (fails when samples link a
  new FlyBase strain/stock/genotype id).
- Paper and dataset identifiers and titles are written by hand only in `config.yaml`
  (`source`, `dataset`), copied from the source records; check them with
  `uv run python scripts/check_sources_online.py --project <p>` (PubMed, FlyBase, GEO).
  In `provenance.json`, copy them from the config and the numbers from the build
  outputs in code, never retype them (`check_sources.py` fails on a mismatch).
- Project-specific knowledge lives in `projects/<name>/config.yaml` (or a project
  script); `scripts/` and `src/` stay dataset-agnostic.
- Mapping JSON is written with the Write tool so `.claude/hooks/check_fbbt_mapping.py`
  validates it. Agents never set `manual_edit`; it records a curator's hand edit.
- After changing mappings, re-run `scripts/collate_mapping.py` (CI fails on a stale
  `mapping.tsv`). Where mappings are made per author type (`type_mapping/`), first
  copy them to `mapping/` (`scripts/expand_type_mappings.py`, or Davie's
  `projects/davie_2018/build_clusters.py`).
- VFBseq ids come from `id_registry/registry.json` (idempotent on natural keys).
  GEO/SRA accessions are xrefs, never IRIs.
- Large inputs (GEO matrices/metadata, ArrayExpress SDRFs, h5ad files) go in `.cache/`
  (gitignored); paper full text
  and supplementary tables stay out of git.
- The paper index runs from a sibling Atlas-reporter clone pinned to `2acd38e`
  (`local-paper-index` skill).
- Pub lookup env overrides are `VFBSEQ_KB_*` / `VFBSEQ_PDB_URL` (not `VFB_KB_*`,
  which may hold writable-KB credentials).
- Commit in stages on a branch and open a PR; CI must pass.
