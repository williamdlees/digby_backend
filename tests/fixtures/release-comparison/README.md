# Release-comparison fixtures and reference evidence (issue #47, stage 3)

Synthetic builder fixtures for the required G1/G2 release comparisons, plus the
reference-only (Python 3.9) builder execution evidence gathered during stage-3
preparation. This tree is the durable location the maintainer review asked for:
fixtures, generator, runner scripts and expected-record dumps live together so a
later Sandcastle run can regenerate and re-verify everything without access to
disposable workspace directories.

## Layout

- `make_fixtures.py` — generator for both fixture trees (deterministic; synthetic
  sequence literals are fixed in the file). Regenerate with
  `python3 make_fixtures.py <out_root>`; outputs land as `<out_root>/vdjbase_fixture/`
  and `<out_root>/genomic_fixture/`. The committed `vdjbase_fixture/` and
  `genomic_fixture/` trees are exactly its output (input files only, no build
  artifacts).
- `vdjbase_fixture/` — G1 repertoire-builder input tree: `projects.yml`,
  `reference/gene_order.py`, `reference/alleles.fasta`, `reference/aliases/` and one
  sample (`P1/P1_F001_S1`) with genotype TSV, haplotype TSV and ogrdb report/plots.
- `genomic_fixture/` — G2 genomic-builder input tree: `dataset.yml` (no reference
  assemblies -> dummy RefSeq), `reference/genomic_fixture.fasta` (gapped V-REGION),
  `gene_order.py`, `alias_sets/aliases/`, empty `bam/`, 93-column `metadata.csv`,
  two-row `annotation.csv` (one matched allele, one novel).
- `scripts/` — runner/diagnostic helpers used to gather evidence:
  - `driver_g1.py`: programmatic G1 driver (`create_single_database(Job(), 'Human',
    dataset, cwd + '/', True)` from the fixture cwd). The trailing slash in
    `upload_path` is deliberate and documented below.
  - `dump_g1.py`: dumps every table of a SQLite database to JSON (expected records).
  - `q_boundary.py`, `q_boundary2.py`: read-only boundary-case queries over the
    approved reference databases.
- `evidence/g1-reference/` — successful G1 build evidence at revision `c258641`
  (Python 3.9): `stdout.txt`, full DB dump (`db_dump.json`, all tables), the CWD-side
  artifacts `allele_audit_log.csv` and empty `novels.fasta`.
- `evidence/g1-reference-cli-failure/stdout.txt` — deterministic CLI failure evidence
  at `c258641` (see caveat below); kept as honest failure evidence, not discarded.
- `evidence/g2-reference/` — G2 build evidence at `c258641`: `stdout.txt`, full DB
  dump (`db_dump.json`), and `build-output/` (the deterministic `samples/` artifacts:
  `FixtureStudy/missing.html`, the annotation split copy, header-only
  `Human_dummy*.gff3/.sam` files).
- `evidence/supplement-reference.json`, `evidence/supplement-candidate.json` —
  supplementary probe records for the issue #47 comparison at the reference
  (`c258641`, Python 3.9) and candidate (Python 3.14) revisions: corrected
  repertoire-listing request shapes (B1c/B2c/B3c), the M5 multi-sample boundary
  record (M5b) and Decimal-warning checks (DEC_single/DEC_all). The two files are
  identical apart from the M5b payload sha256, which differs because of issue #78's
  deterministic sample selection; outcomes are summarized in
  `docs/release-comparison-results.md`. These are committed copies of run output, so
  they can be re-read without access to the disposable run workspace.

## Reference builder runs (how the evidence was produced)

- Reference code: `digby_backend` at `c258641` (detached checkout under the run
  workspace; clone path was recorded in the proposal document).
- G1 success path: `scripts/driver_g1.py <fixture_dir> <dataset_name>` from the fixture directory
  (the evidence build passed dataset `FixtureProject`), Python 3.9.25 environment
  `/home/agent/miniconda/envs/digby_backend39`.
- G2: `python /path/to/repo/make_genomic_db.py Human FixtureG2` with cwd set to a
  copy of `genomic_fixture/` (the CLI resolves dataset paths relative to cwd).

## Caveats recorded with the evidence (do not re-derive silently)

1. **G1 CLI crashes deterministically at `c258641` on Linux.** For any sample with a
   genotype file, `db/vdjbase_genotypes.py` lines ~62–64 strip the absolute `ds_dir`
   prefix and then require a `/samples/` substring; after the strip the path is
   `samples/P1/...`, which has none -> `IndexError: list index out of range`. The CLI
   passes `os.getcwd()` (no trailing slash) as `upload_path`. Master replaced this with
   `_strip_ds_dir` (issue #85), which leaves non-matching paths alone and does not
   crash. The approved airr reference DB stores relative `samples/...` genotype paths,
   consistent with normalization succeeding in builds where the prefix strip did not
   happen. The evidence build therefore used `scripts/driver_g1.py`, which passes the
   identical builder code with a trailing-slash `upload_path`; the strip does not match
   and `/samples/` survives to the split. Both behaviors are documented in the proposal;
   the CLI failure must be recorded at comparison time, never reported as a pass.
2. **`Details.created_on` is nondeterministic** (build timestamp) — exclude it from
   exact comparisons or compare only its presence/format. Everything else captured here
   is deterministic for these fixtures.
3. **GFF/SAM outputs are header-only by design here**: the fixture has no reference
   assemblies (dummy RefSeq `dummy`, LN:0), and every `build_gff` writer filters
   features on `Feature.refseq_id == RefSeq.id` while fixture features carry null
   `refseq_id`. The real genomic snapshot differs: all 4697 feature rows are refseq-
   linked, so real-data rebuilds must produce non-empty GFF/SAM outputs — that check
   belongs to the comparison run, not to this fixture.
4. Regenerating fixtures must produce byte-identical input trees; any diff is a
   generator change and must be re-reviewed before reuse.

## Digests of approved artifacts referenced by the proposal

- airr `db.sqlite3`: `09c42404df0cfba6204561c315414336ae65701eb92953e349065468a2ff2bb9`
- genomic `db.sqlite3`: `c463bad7a9d85660873155fa0646759064c4e547bdce74b2eca42ad6f3e3445e`
- QTL zip (`db_20260919-112242.zip`, source
  `http://vdjbase-distribution.s3-website-us-east-1.amazonaws.com/`):
  `1fcf4946401afd7f8f759ccc3dbf1367f5855b4a6a65a7b975bb4131915512fb`
- extracted QTL `db.sqlite3`: `f94aa3f12220c1dd9a734f5eef027792ae06a6c23fe5e6c39b2868c26ce71035`

Verified at stage-3 preparation and re-verified against the independent reset copies
before this commit; they must be re-checked again at execution time.
