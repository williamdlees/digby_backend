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

## QTL / refbook comparison scripts (issue #112)

Scripts and compact evidence for the issue #112 comparison of the approved QTL
and refbook scenarios between reference `c258641007d9542218213acccb4f8d4188e03c5c`
(Python 3.9) and candidate `6d8528fae27c8de3887d3221c880afb57af56fb1` (Python
3.14). Full narrative, per-scenario outcomes and repeat commands:
`docs/release-comparison-qtl-refbook.md`.

- `qtl-refbook/probe_qtl_refbook.py` — drives all 22 approved scenarios (E1–E10b,
  F1–F7, T1–T3) through `tests/support.load_app(integration=True)` against one
  revision tree and a freshly rebuilt static tree; records status, sha256 over
  sorted-key JSON payloads, approved-fact checks, pre/post-startup database
  digests, MADC index summary and startup warnings to an evidence directory
  (`probe.json`, `payload-<sid>.json`, `startup-<side>.log`). A startup that fails
  is still recorded with post-startup database digests and `Sample.asc_genotype`
  presence before the error is returned, so the comparison can state what a
  crashing side mutated. Usage:
  `<env>/bin/python -I probe_qtl_refbook.py --side {ref,cand} --tree <worktree>
  --revision <sha> --static <static-root> --out <evidence-dir>`. Application
  startup mutates the VDJbase/Genomic databases in place, so every run must start
  from a rebuilt, digest-verified static tree.
- `qtl-refbook/compare_results.py` — exact-first comparison of two `probe.json`
  records. PASS requires matching status, matching expected status, all recorded
  facts true on both sides, identical payload sha256 **and established input
  identity** (pre-startup database digests present on both sides and equal across
  them); no tolerance is applied. The compared case list comes from the single
  approved scenario table in `probe_qtl_refbook.APPROVED`, so every approved
  scenario is reported even when one or both startups failed — a vanished side
  yields UNVERIFIED, never a silently smaller tally. Per-side startup mutations
  are recorded in provenance (`ref_databases_changed_at_startup` /
  `cand_databases_changed_at_startup`). Usage:
  `<env>/bin/python -I compare_results.py --ref <dir> --cand <dir>
  --out comparison.json [--markdown comparison.md]`. Regression coverage:
  `tests/unit/test_qtl_refbook_comparison_tooling.py`.
- `qtl-refbook/manifest_check.py` — verifies a target environment satisfies a
  pinned requirements manifest (pip-name normalization). Usage:
  `<env>/bin/python -I manifest_check.py <requirements.txt> [expected_count]`.
- `qtl-refbook/select_f6_asc.py` — deterministic F6 ASC selection from the
  approved airr+genomic union (total 3 / novel 1 / baseline 2). Usage:
  `<env>/bin/python -I select_f6_asc.py <airr-db.sqlite3> <genomic-db.sqlite3>`;
  records that 4 candidates exist and `IGH-D1-1` is the first alphabetically.
- `evidence/qtl-refbook/` — committed compact evidence: `probe-ref.json` (22
  scenarios recorded at the reference revision), `probe-cand.json` (candidate
  startup failure record: `NoSuchTableError: Allele` during application import,
  with post-startup digests showing the candidate databases were topped up before
  the crash — all 22 candidate scenarios UNVERIFIED), `comparison.json`/
  `comparison.md` (0 PASS, 0 FAIL, 22 UNVERIFIED). Full payload dumps and startup
  logs stayed in the disposable run workspace and are regenerable with the
  documented commands.

Caveat recorded with this evidence (do not re-derive silently): the candidate
stack cannot boot against the approved genomic snapshot — it has no `Allele`
table, and `db/vdjbase_db.py` reflects `get_columns('Allele')` unguarded after
the `sample` guard; SQLAlchemy 2.0 raises where 1.3 returned `[]` silently. The
crash happens after the `Sample.asc_genotype` ALTER commits, so the candidate's
databases end in the same topped-up state as the reference's before startup fails;
pre-startup approved bytes are unchanged on both sides (digest-verified). This is
a release-readiness gap for maintainer review, reported per issue #112 rules
rather than worked around (no code fix applied to either revision). See
`docs/release-comparison-qtl-refbook.md` section 4 for the discrepancy note
against the earlier issue #47 candidate record.

The subsequent rerun after issue #109 used candidate `ed34b1d` and recorded
22 PASS, 0 FAIL and 0 UNVERIFIED. Compact, path-redacted evidence is under
`evidence/qtl-refbook-rerun-20261230/`; the rerun method, independently checked
input digests, warnings and remaining limitations are documented in
`docs/release-comparison-qtl-refbook.md`.
