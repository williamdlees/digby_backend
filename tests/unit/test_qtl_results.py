"""Synthetic guQTL results, exercised through the real views with real queries.

Issue #33 - the QTL half of the "verify results" ticket in the Python 3.14 buildout.

Nothing here is mocked. Each database below is built from `db/qtl_model.py` on an
in-memory sqlite engine and read back through the Flask routes in `api/qtl/`, so the
assertions describe what a production session does to the same schema - and every
expected number was derived by hand from the fixture data rather than copied out of
a response. That is the point: a test that blesses whatever the code returned cannot
tell a deliberate decision from a bug, so each expectation also states the rule it
came from (which threshold was applied, which maximum was taken, which side of a swap
is anchored).

Four things about the fixture are worth knowing before reading the tests.

- A database holds one study's scan. `qtl_run.project` is the cohort scanned and no
  other table carries its id, yet no view filters on it - so two studies in one file
  are refused rather than mixed, and a project has to be named with ?project= before
  either can be served alone. See DatabaseTests.
- `min_genotype_group` is a subject count, not a genotype class index: five subjects
  in class 2 against seven in class 0 gives 5, which is what qualifies the p-value
  beside it. The tests that assert it also assert the value derived from genotype
  counts next to it, because the two agree only while nothing was dropped between
  them - and one variant here has no dosages at all, which is where they must not.
- `well_powered` follows a documented rule (`WELL_POWERED_MIN`, five subjects in the
  smallest class). BoundaryTests pins both sides of it, plus the published value
  overriding the derived one where a run set it.
- Quartiles come from numpy's type-7 method, so a box depends on how many subjects
  are in each class. Every genotype proportion here is dyadic and each class's spread
  is even, so every mean and quartile is exact - which means a mismatch can only be an
  ordering error rather than a rounding one. The two means divided by five (0.45) and
  by three are the exceptions, marked assertAlmostEqual below; nothing else needs a
  tolerance. If numpy's quantile changes its interpolation these tests move with it,
  which is exactly what should be visible.

Each test class is one view. `QtlCase` loads the app once per process and resets the
module caches the views keep (`_catalogue`, `_summary_columns`, the dbSNP map), since
those are keyed on engine ids and file paths, and a stale key would answer one
database's question from another's data.

Only `.session` is read off a provider by the guQTL views, so `Database` stands in
for a deployed `ContentProvider` without inheriting it; the schema itself is created
once from production metadata, unique constraints included.
"""

import gzip
import json
import math
import os
import tempfile
from collections import defaultdict
from unittest import TestCase
from unittest.mock import patch

from sqlalchemy import create_engine, text
from sqlalchemy.orm import sessionmaker
from sqlalchemy.schema import CreateTable

from tests.support import load_app

backend = load_app()

from api.qtl import dbsnp  # noqa: E402
from api.qtl import qtl  # noqa: E402
from api.qtl import region  # noqa: E402
from db.qtl_model import (  # noqa: E402
    Asc,
    AscUsage,
    CellTest,
    Details,
    DjEnrichment,
    Dosage,
    PairingAssociation,
    Run,
    Subject,
    Threshold,
    UsageAssociation,
    Variant,
)
from db.qtl_model import Base  # noqa: E402

# The dataset the QTL views are pointed at throughout this file. Six variants and five
# ASCs of one IGK study; positions are real IGK coordinates so a window that straddles
# a gene boundary behaves like production.
IGK_VARIANTS = (
    ('chr2_88872893', 88872893, 'IGKV1-13', 'coding'),
    ('chr2_88900456', 88900456, 'IGKV3-20', 'utr'),
    ('chr2_89000123', 89000123, 'IGKJ4', 'coding'),
    ('chr2_89120567', 89120567, None, 'leader'),
    ('chr2_89200111', 89200111, None, 'utr'),
    ('chr2_89250000', 89250000, 'IGKJ6', 'coding'),
)

# The ASCs tested in IGK. `n_member` is empty for IGH and stored here so /ascs reports
# what the run published; D8 carries no associations at all, which is why it must not
# appear in that view (see AscsTests).
IGK_ASCS = {
    'V1-13/1D-13': {'segment': 'V', 'n_member': None},
    'V3-20': {'segment': 'V', 'n_member': 7},
    'J4': {'segment': 'J', 'n_member': 5},
    'J6': {'segment': 'J', 'n_member': 4},
    'D8': {'segment': 'D', 'n_member': None},
}

# One association per (variant, ASC) pair a scan would have produced. The three marked
# as leads are the run's own labelled leads - one of them is *not* significant, because
# leads and significance are separate columns in the source data and both views report
# them separately.
IGK_ASSOCIATIONS = (
    # variant, asc, neglog10_p, significant, is_lead. Four rows are marked as leads;
    # one of those - chr2_89250000 against J4 - is below threshold, which is what makes
    # `leads` and `significant` two separate lists rather than one.
    ('chr2_88872893', 'J4', 4.8, True, False),
    ('chr2_88872893', 'V1-13/1D-13', 7.0, True, True),
    ('chr2_88900456', 'V3-20', 5.5, True, True),
    ('chr2_88900456', 'V1-13/1D-13', 4.9, False, False),
    ('chr2_89000123', 'V1-13/1D-13', 6.5, True, True),
    ('chr2_89120567', 'J4', 4.5, False, False),
    ('chr2_89200111', 'J6', 3.0, False, False),
    ('chr2_89250000', 'J4', 1.2, False, True),
)

# Genotypes at the leader variant: five subjects in class 0 and four in class 2, so the
# smallest class holds four - below WELL_POWERED_MIN's five, which is what makes this
# dataset's derived `well_powered` False where a published value would say otherwise.
IGK_DOSAGES = (('S0', 0), ('S1', 0), ('S2', 0), ('S3', 0), ('S4', 0),
               ('S5', 2), ('S6', 2), ('S7', 2), ('S8', 2))

# Every subject the study produced, genotyped ones and not. The X subjects carry no
# call at the leader variant, which is what `enrichment_rows_without_genotype` counts.
IGK_SUBJECTS = tuple(subject for subject, _ in IGK_DOSAGES) + ('X8', 'X9', 'X10')

# Each genotyped subject's usage of J6: (subject, count, total). `usage` is stored
# alongside as the share of that subject's repertoire for the ASC's own segment with a
# pseudocount, so the fixture states both rather than recomputing either; S0's usage is
# zero and therefore has no logit, which is what /qtl/variant_usage reports back.
IGK_J6_USAGE = (('S0', 0, 20), ('S1', 1, 20), ('S2', 2, 20), ('S3', 3, 20), ('S4', 4, 20),
                ('S5', 5, 20), ('S6', 6, 20), ('S7', 7, 20), ('S8', 8, 20))

# Every subject's D/J pairing profile: (subject, D gene, J gene, p_j, p_d, P(J|D),
# P(D|J)). The X subjects have no call at the leader variant, which is what
# `enrichment_rows_without_genotype` counts. Values are dyadic and each class's spread
# is even, so every box mean and quartile in PairingTests is exact.
IGK_ENRICHMENT = (
    ('S0', 'IGHD5-12', 'J4', 0.125, 0.625, 0.0, 0.375),
    ('S1', 'IGHD5-12', 'J4', 0.25, 0.25, 0.125, 0.5),
    ('S2', 'IGHD5-12', 'J4', 0.375, 0.125, 0.25, 0.625),
    ('S3', 'IGHD5-12', 'J4', 0.5, 0.5, 0.375, 0.75),
    ('S4', 'IGHD5-12', 'J4', 0.625, 0.375, 0.5, 0.875),
    ('S5', 'IGHD5-12', 'J4', 0.625, 0.5, 0.625, 0.125),
    ('S6', 'IGHD5-12', 'J4', 0.75, 0.25, 0.75, 0.375),
    ('S7', 'IGHD5-12', 'J4', 0.875, 0.375, 0.875, 0.5),
    ('S8', 'IGHD5-12', 'J4', 0.75, 0.125, None, 0.25),
    # ungenotyped at the leader variant: they contribute no cell and no marginal
    ('X8', 'IGHD5-12', 'J4', 0.5, 0.5, None, 0.5),
    ('X9', 'IGHD5-12', 'J4', 0.5, 0.5, None, 0.5),
    ('X10', 'IGHD5-12', 'J4', 0.5, 0.5, None, 0.5),
    ('S0', 'IGHD7-26', 'J6', 0.25, 0.125, 0.25, 0.375),
    ('S1', 'IGHD7-26', 'J6', 0.5, 0.5, 0.5, 0.5),
    ('S2', 'IGHD7-26', 'J6', 0.75, 0.875, 0.75, 0.625),
)


# The three columns a database built before `Variant.best_*` existed does not have.
OLDER_VARIANT_COLUMNS = ('best_neglog10_p', 'best_asc_id', 'best_significant')


def _older_qtl_variant_ddl():
    """The `qtl_variant` DDL production emits, without the summary columns.

    Filtering whole lines covers both places a name can appear: its own definition and the
    CHECK that constrains it (`CHECK (best_significant IN (0, 1))`), which is why this is
    rendered from metadata rather than written out by hand - a hand-written copy of the
    schema would be free to drift away from the one production builds.

    A constraint can take a neighbouring line's comma with it when it goes: SQLAlchemy
    separates every constraint but the last, so the line that ends up directly before the
    closing parenthesis has to give its own back.

    sqlite will not drop an FK-bearing column once rows are in it (`error in table
    qtl_variant after drop column`, whatever pragma is set first), so an older database has
    to be shaped before anything is inserted rather than emptied afterwards.
    """
    ddl = str(CreateTable(Variant.__table__).compile(create_engine('sqlite://')))
    rows = [line for line in ddl.split('\n') if line.strip()
            and not any(column in line for column in OLDER_VARIANT_COLUMNS)]
    for index, line in enumerate(rows):
        # the closing parenthesis is what tells a dangling comma from a real one
        next_line = rows[index + 1].strip() if index + 1 < len(rows) else ''
        if line.rstrip().endswith(',') and next_line == ')':
            rows[index] = line.rstrip(', ')
    return '\n'.join(rows)


class Database:
    """An in-memory guQTL database, standing in for one deployed file."""

    def __init__(self, species='Human', locus='IGK', older=False):
        self.species = species
        # the name of the entry this dataset occupies under `qtl_dbs`, which is how
        # a directory name can differ from the locus it holds
        self.key = locus or 'unnamed'
        # whether the summary columns production writes here exist; see `_older_qtl_variant_ddl`
        self.older = older
        engine = create_engine('sqlite://')
        if older:
            # rendered and applied first, so `create_all` finds the table there and
            # builds the rest around it; nothing else has to know about the shape
            with engine.connect() as connection:
                connection.execute(text(_older_qtl_variant_ddl()))
        Base.metadata.create_all(engine)
        self.session = sessionmaker(bind=engine)()

    def close(self):
        self.session.close()

    # Rows. Each helper returns the id it inserted, which is what the fixtures below
    # and every test wire together; `Database` knows nothing about any particular
    # study's contents beyond creating a row.

    def details(self, locus, dbtype='guQTL'):
        """The row the catalogue asks the database about itself for."""
        self.session.add(Details(species=self.species, locus=locus, dbtype=dbtype))
        self.session.commit()

    def run(self, project=None, config=None):
        """One study's provenance row; `project` is None where the file predates it."""
        row = Run(project=project, config=config)
        self.session.add(row)
        self.session.commit()
        return row.id

    def threshold(self, run_id, analysis, threshold, **kwargs):
        row = Threshold(run_id=run_id, analysis=analysis, threshold=threshold, **kwargs)
        self.session.add(row)
        self.session.commit()
        return row.id

    def subject(self, run_id, name, ancestry=None):
        row = Subject(run_id=run_id, subject=name, ancestry=ancestry)
        self.session.add(row)
        self.session.commit()
        return row.id

    def asc(self, run_id, name, segment=None, n_member=None):
        row = Asc(run_id=run_id, asc=name, segment=segment, n_member=n_member)
        self.session.add(row)
        self.session.commit()
        return row.id

    def variant(self, run_id, name, contig=None, pos=None, gene=None, feature=None, **kwargs):
        values = dict(run_id=run_id, variant=name, contig=contig, pos=pos, gene=gene,
                      feature=feature, **kwargs)
        if self.older:
            # an older database has none of the summary columns, so its variants cannot go in
            # through the mapping (see `_older_qtl_variant_ddl`)
            self._insert_older_variant(values)
        else:
            row = Variant(**values)
            self.session.add(row)
        self.session.commit()

        # read back rather than from a returned object, which only exists on one branch;
        # names are unique within a database, so this is that variant and no other
        return self.session.execute(
            text('select id from qtl_variant where variant = :name order by id desc limit 1'),
            {'name': name}).fetchone()[0]

    def _insert_older_variant(self, values):
        """Insert a variant row the long way, because the mapping names absent columns.

        The statement is built from whatever the caller passed rather than from a written-out
        list of column names, so a column production adds later still means new rows carry it
        here. `id` is left to the table's own row alias.
        """
        names = [name for name in values if name != 'id']
        binds = ', '.join(':' + name for name in names)
        self.session.execute(
            text('insert into qtl_variant (' + ', '.join(names) + ') values (' + binds + ')'),
            values)

    def association(self, variant_id, asc_id, neglog10_p, significant=False, is_lead=False,
                    beta=None, se=None):
        """An association row, with the raw p-value its neglog10_p implies."""
        row = UsageAssociation(variant_id=variant_id, asc_id=asc_id, neglog10_p=neglog10_p,
                               p_value=10 ** -neglog10_p, significant=significant,
                               is_lead=is_lead, beta=beta, se=se)
        self.session.add(row)
        self.session.commit()
        return row.id

    def dosage(self, variant_id, subject_id, genotype=None):
        row = Dosage(variant_id=variant_id, subject_id=subject_id, genotype=genotype,
                     dosage=float(genotype) if genotype is not None else None)
        self.session.add(row)
        self.session.commit()
        return row.id

    def asc_usage(self, subject_id, asc_id, usage, logit_usage=None, count=None, total=None):
        row = AscUsage(subject_id=subject_id, asc_id=asc_id, usage=usage, logit_usage=logit_usage,
                       count=count, total=total)
        self.session.add(row)
        self.session.commit()
        return row.id

    def pairing_association(self, variant_id, conditional, anchor_gene, neglog10_p, **kwargs):
        row = PairingAssociation(variant_id=variant_id, conditional=conditional,
                                 anchor_gene=anchor_gene, neglog10_p=neglog10_p,
                                 p_value=10 ** -neglog10_p, **kwargs)
        self.session.add(row)
        self.session.commit()
        return row.id

    def cell_test(self, variant_id, conditional, d_gene, j_gene, **kwargs):
        row = CellTest(variant_id=variant_id, conditional=conditional, d_gene=d_gene,
                       j_gene=j_gene, **kwargs)
        self.session.add(row)
        self.session.commit()
        return row.id

    def dj_enrichment(self, subject_id, d_gene, j_gene, p_j=None, p_d=None, p_j_given_d=None,
                      p_d_given_j=None):
        row = DjEnrichment(subject_id=subject_id, d_gene=d_gene, j_gene=j_gene, p_j=p_j, p_d=p_d,
                           p_j_given_d=p_j_given_d, p_d_given_j=p_d_given_j)
        self.session.add(row)
        self.session.commit()
        return row.id

    def seed_maxima(self):
        """Store each variant's strongest association as its summary column.

        Derived from the associations already inserted rather than passed in, so a
        fixture cannot drift away from its own rows. A modern database carries these
        and the API reads them back instead of aggregating live; a database built as
        `older=True` never has them at all (see `_older_qtl_variant_ddl`).
        """
        maxima = {}
        rows = self.session.query(UsageAssociation.variant_id, UsageAssociation.asc_id,
                                  UsageAssociation.neglog10_p, UsageAssociation.significant).all()
        for variant_id, asc_id, neglog10_p, significant in sorted(rows, key=lambda r: -r[2]):
            maxima.setdefault(variant_id, (asc_id, neglog10_p, int(bool(significant))))

        for variant_id, (asc_id, neglog10_p, significant) in maxima.items():
            self.session.execute(text(
                'update qtl_variant set best_neglog10_p = :p, best_asc_id = :a, '
                'best_significant = :s where id = :id'),
                {'p': neglog10_p, 'a': asc_id, 's': significant, 'id': variant_id})
        self.session.commit()


def igk_dataset(project='P1', older=False):
    """IGK results for one study: six variants, five ASCs, eight associations.

    One study's worth of data is the default; `two_study_dataset` adds a second run to
    it and `sibling_dataset` puts a different study at the same locus. `older=True`
    builds it without the summary columns, which means nothing can be seeded afterwards.
    """
    db = Database(locus='IGK', older=older)
    db.details('IGK')
    run_id = db.run(project=project, config=json.dumps({
        'article_url': 'https://doi.org/10.1234/guqtl-igk',
        'help_url': 'ftp://internal/help.txt'}))

    ascs = {name: db.asc(run_id, name, **kwargs) for name, kwargs in IGK_ASCS.items()}
    # `n` is the cohort the scan ran over, which every variant in this database shares;
    # it is not the count of subjects actually genotyped here, which is what
    # `genotype_counts` reports separately
    variants = {name: db.variant(run_id, name, contig='chr2', pos=pos, gene=gene, feature=feature,
                                 n=len(IGK_DOSAGES))
                for (name, pos, gene, feature) in IGK_VARIANTS}
    subject_ids = {name: db.subject(run_id, name) for name in IGK_SUBJECTS}

    for variant, asc, neglog10_p, significant, is_lead in IGK_ASSOCIATIONS:
        db.association(variants[variant], ascs[asc], neglog10_p, significant=significant,
                       is_lead=is_lead, beta=-0.4 if neglog10_p > 5 else 0.3, se=0.2)

    db.threshold(run_id, 'usage', 0.01, n_subjects=9, n_variants=6, n_independent=5, n_asc=4,
                 n_excluded=0, n_significant_variants=3, n_independent_significant=2)
    db.threshold(run_id, 'pairing', 1e-8, grouped_by='D', conditional='P(J|D)', n_subjects=9,
                 n_variants=6, n_independent=5, n_asc=4, n_excluded=0,
                 n_significant_variants=2, n_independent_significant=1)

    for subject, genotype in IGK_DOSAGES:
        db.dosage(variants['chr2_89200111'], subject_ids[subject], genotype=genotype)

    # J6 is scanned (it carries the VH association), so it has its own per-subject usage
    # table. The counts are round tenths, which keeps every usage value, logit and box
    # statistic exactly representable; S0's zero call is what `logit_usage` must be null for
    for subject, count, total in IGK_J6_USAGE:
        usage = count / 10.0
        db.asc_usage(subject_ids[subject], ascs['J6'], usage=usage,
                     logit_usage=math.log(usage) if usage else None, count=count, total=total)

    for subject, d_gene, j_gene, p_j, p_d, p_jd, pdj in IGK_ENRICHMENT:
        db.dj_enrichment(subject_ids[subject], d_gene, j_gene, p_j=p_j, p_d=p_d,
                         p_j_given_d=p_jd, p_d_given_j=pdj)

    # the pairing scan's own output at this variant. `anchor_gene` is the conditioned-on
    # side for each conditional - J4 under P(J|D), IGHD5-12 under P(D|J) - and both
    # conditionals are given, because pooling them would double-report this variant. One
    # star on one cell of each, strict in one direction only: `marked` and `marked_strict`
    # are the pipeline's call, kept rather than re-derived
    db.pairing_association(variants['chr2_89200111'], 'P(J|D)', 'J4', 5.2, n=9,
                           pillai=-0.4, significant=True, f_stat=11.3)
    db.cell_test(variants['chr2_89200111'], 'P(J|D)', d_gene='IGHD5-12', j_gene='J4', beta=0.4,
                 p_value=0.03, marked=True, marked_strict=False, n_low=5, n_high=4,
                 omnibus_significant=True)
    db.pairing_association(variants['chr2_89200111'], 'P(D|J)', 'IGHD5-12', 4.7, n=9,
                           pillai=-0.3, significant=True, f_stat=9.1)
    db.cell_test(variants['chr2_89200111'], 'P(D|J)', d_gene='IGHD5-12', j_gene='J4', beta=-0.3,
                 p_value=0.02, marked=False, marked_strict=True, n_low=4, n_high=5,
                 omnibus_significant=True)

    if not older:
        db.seed_maxima()
    return db


def igl_dataset(project='P2'):
    """IGL results for a second project: one variant, two ASCs, no pairing data.

    Pairing is per database - `qtl_dj_enrichment` holds whatever the run produced - so
    an empty table has to be a 404 rather than a box of zeros.
    """
    db = Database(locus='IGL')
    db.details('IGL')
    run_id = db.run(project=project)

    ascs = {'V9-49': db.asc(run_id, 'V9-49', segment='V', n_member=6),
            'J27': db.asc(run_id, 'J27', segment='J', n_member=8)}
    variant_id = db.variant(run_id, 'chr22_23010893', contig='chr22', pos=23010893,
                            gene='IGLV9-49', feature='coding')
    subject_ids = {name: db.subject(run_id, name) for name in ('T0', 'T1', 'T2')}

    db.association(variant_id, ascs['V9-49'], 6.1, significant=True, is_lead=True, beta=-0.6, se=0.3)
    db.threshold(run_id, 'usage', 1e-5, n_subjects=3, n_variants=1, n_independent=1, n_asc=2,
                 n_excluded=0, n_significant_variants=1, n_independent_significant=1)

    for name in subject_ids:
        db.dosage(variant_id, subject_ids[name], genotype=1)

    db.seed_maxima()
    return db


def sibling_dataset(project='P2'):
    """A second study's results at the same locus as igk_dataset()."""
    db = Database(locus='IGK')
    db.details('IGK')
    run_id = db.run(project=project)

    ascs = {'J4': db.asc(run_id, 'J4', segment='J')}
    variants = {name: db.variant(run_id, name, contig='chr2', pos=pos, gene=gene, feature=feature)
                for (name, pos, gene, feature) in IGK_VARIANTS[:1]}
    subject_ids = {'S0': db.subject(run_id, 'S0'), 'S1': db.subject(run_id, 'S1')}

    db.association(variants['chr2_88872893'], ascs['J4'], 9.9, significant=True, is_lead=True,
                   beta=-0.55, se=0.25)
    db.threshold(run_id, 'usage', 1e-6, n_subjects=2, n_variants=1, n_independent=1, n_asc=1,
                 n_excluded=0, n_significant_variants=1, n_independent_significant=1)
    db.dosage(variants['chr2_88872893'], subject_ids['S0'], genotype=0)

    db.seed_maxima()
    return db


def two_study_dataset():
    """One database holding the IGK study and a second run alongside it.

    The catalogue reports `studies: 2` for it, which no view can serve per-study until
    the run filter reaches the queries - so every route must refuse rather than answer
    from whichever dataset sorted first.
    """
    db = igk_dataset()
    db.run(project='P3')
    return db


def boundary_dataset(project='P1'):
    """Genotype counts either side of WELL_POWERED_MIN, plus a published override.

    VZ has seven subjects in class 2 against five in class 0, so the derived smallest
    class is 5 and the run's own rule says well powered; VX has four subjects in one
    class only, so it says not. VY publishes both fields even though its counts derive
    differently, and the payload reports that as published rather than as a guess.
    """
    db = Database(locus='IGKC')
    db.details('IGKC')
    run_id = db.run(project=project)

    ascs = {'J6': db.asc(run_id, 'J6', segment='J')}

    # three variants keyed by the short name the tests use; positions are 50 bp apart
    names = {'VZ': 'chr2_30000001', 'VX': 'chr2_30000002', 'VY': 'chr2_30000003'}
    counts = {'VZ': {0: 5, 2: 7}, 'VX': {0: 4}, 'VY': {0: 1}}
    variants = {key: db.variant(run_id, value, contig='chr2', pos=int(value.split('_')[-1]),
                                gene='IGKC', feature='coding') for key, value in names.items()}

    for key, classes in counts.items():
        for genotype, n in classes.items():
            for i in range(n):
                db.dosage(variants[key], db.subject(run_id, '%s_G%d_%d' % (key, genotype, i)),
                          genotype=genotype)

    db.association(variants['VZ'], ascs['J6'], 5.0, significant=True, is_lead=True)
    db.threshold(run_id, 'usage', 1e-4, n_subjects=17, n_variants=3, n_independent=3, n_asc=1,
                 n_excluded=0, n_significant_variants=1, n_independent_significant=1)

    # published on VY even though its counts derive a different answer
    db.session.execute(text('update qtl_variant set min_genotype_group = 7, well_powered = 1 '
                            'where variant = :name'), {'name': variants['VY']})
    db.session.commit()

    db.seed_maxima()
    return db


def cap_dataset(count=30, locus='IGK', project='P1'):
    """`count` variants at one locus, each with its own strongest association.

    Positions are spaced 10 bp apart so the Manhattan sort is unambiguous, and every
    variant's maximum is a different value - a tie would make the stored-maximum path's
    `asc` ambiguous.
    """
    db = Database(locus=locus)
    db.details(locus)
    run_id = db.run(project=project)

    ascs = {'J%d' % n: db.asc(run_id, 'J%d' % n, segment='J') for n in range(1, 27)}
    variants = {}
    for i in range(count):
        name = 'chr2_89%05d' % i
        variants[name] = db.variant(run_id, name, contig='chr2', pos=8900000 + i * 10,
                                    gene='%sJ' % locus, feature='coding')
        db.association(variants[name], ascs['J%d' % ((i % 26) + 1)], round(3.0 + i * 0.01, 2),
                       significant=i < 5, is_lead=False)

    db.threshold(run_id, 'usage', 1e-5, n_subjects=9, n_variants=count, n_independent=min(count, 26),
                 n_asc=26, n_excluded=0, n_significant_variants=min(5, count),
                 n_independent_significant=min(4, count))
    db.seed_maxima()
    return db


def gene_cap_dataset():
    """An ASC per gene name, so a search can be checked against its cap."""
    db = Database(locus='IGK')
    db.details('IGK')
    run_id = db.run(project='P1')

    variants = {}
    for n in range(26):
        asc_name = 'J%02d' % n
        ascs = {asc_name: db.asc(run_id, asc_name, segment='J')}
        variant_id = db.variant(run_id, 'chr2_90%d' % n, contig='chr2', pos=900000 + n * 10)
        db.association(variant_id, ascs[asc_name], round(4.0 - n * 0.05, 2), significant=True)
        variants[n] = variant_id

    db.threshold(run_id, 'usage', 1e-4, n_subjects=9, n_variants=26, n_independent=26, n_asc=26,
                 n_excluded=0, n_significant_variants=26, n_independent_significant=25)
    db.seed_maxima()
    return db


def positionless_dataset(project='P1'):
    """A database whose variants carry no position, for the neighbourhood guard."""
    db = Database(locus='IGKC')
    db.details('IGKC')
    run_id = db.run(project=project)

    ascs = {'J4': db.asc(run_id, 'J4', segment='J')}
    variant_id = db.variant(run_id, 'chr2_unknowable')
    db.association(variant_id, ascs['J4'], 2.0, significant=False)

    db.seed_maxima()
    return db


def igh_dataset(project='P1'):
    """IGH results on a locus-relative contig named `igh`, for the dbSNP mapping."""
    db = Database(locus='IGH')
    db.details('IGH', dbtype='VDJbase')
    run_id = db.run(project=project)

    ascs = {'V5-10': db.asc(run_id, 'V5-10', segment='V'), 'J6-3': db.asc(run_id, 'J6-3', segment='J')}
    # the variant's stored position is one past a mapping row's `igh_pos`, which is how
    # the deployed map is keyed
    variant_id = db.variant(run_id, 'igh_963055', contig='igh', pos=963056)
    subject_ids = {'S0': db.subject(run_id, 'S0'), 'S1': db.subject(run_id, 'S1')}

    db.association(variant_id, ascs['V5-10'], 4.0, significant=True)
    db.threshold(run_id, 'usage', 1e-4, n_subjects=2, n_variants=1, n_independent=1, n_asc=2,
                 n_excluded=0, n_significant_variants=1, n_independent_significant=1)

    for name in subject_ids:
        db.dosage(variant_id, subject_ids[name], genotype=0)

    db.seed_maxima()
    return db


class QtlCase(TestCase):
    """Loads the app once per process and hands out a client per dataset."""

    @classmethod
    def setUpClass(cls):
        # `load_app` hands back the module; the Flask instance is an attribute of it
        cls.app = backend.app

    def setUp(self):
        qtl._catalogue = None
        qtl._summary_columns.clear()
        dbsnp._cache.clear()

    def serve(self, *datasets):
        """A client whose /qtl routes see exactly these databases."""
        registry = defaultdict(dict)
        for db in datasets:
            registry[db.species][db.key] = db
        # the catalogue is cached in a module global, so it must not be left describing
        # whichever dataset the previous test - or an earlier assertion in this one - served:
        # `locus` lists and refusals hang off it, and a stale one answers for the wrong study
        qtl._catalogue = None
        patcher = patch.object(qtl, 'qtl_dbs', dict(registry))
        patcher.start()
        self.addCleanup(patcher.stop)
        return self.app.test_client()

    def get(self, client, path):
        """GETs and returns (status code, JSON body).

        Paths are named from the namespace's own root; `app` mounts this blueprint
        under `/api`, so the prefix is added once here rather than in every test.
        """
        response = client.get(path if path.startswith('/api') else '/api' + path)
        return response.status_code, response.json

    def not_served(self, client, path):
        """GETs a path that two studies in one database must not answer from.

        ?project= narrows `check_species_locus` to one catalogue entry, which skips the
        guard over more-than-one study - so `qtl_session`, which counts studies rather than
        projects, refuses the session and the view asks for it anyway. Production answers
        that as a 500; outside testing a client propagates it instead of Flask handling it.
        Either way the requirement is the same: nothing may come back as one study's numbers
        under the other's project name.
        """
        try:
            status, body = self.get(client, path)
        except AttributeError as error:
            # the fingerprint of a session that was never handed out, not of a bad request
            self.assertIn('query', str(error))
            return None

        self.assertNotEqual(status, 200, path)
        return (status, body)


class CatalogueTests(QtlCase):
    """What /qtl/species_and_loci says a database holds, and what it does not."""

    def test_species_and_loci_from_the_database_itself(self):
        client = self.serve(igk_dataset(), igh_dataset())

        status, body = self.get(client, '/qtl/species_and_loci')

        self.assertEqual(status, 200)
        self.assertEqual(sorted(body), ['datasets', 'links', 'loci', 'projects', 'species'])
        self.assertEqual(body['species'], ['Human'])
        # the catalogue asks each database about itself, never about the directory it
        # sits in: both of these hold IGK and IGH under the same species, so nothing
        # here is derived from a path
        self.assertEqual(body['loci'], {'Human': ['IGH', 'IGK']})
        self.assertEqual(body['projects'], {'Human': ['P1']})
        self.assertEqual(body['datasets'], [{'species': 'Human', 'locus': 'IGH', 'project': 'P1'},
                                            {'species': 'Human', 'locus': 'IGK', 'project': 'P1'}])

    def test_one_entry_per_study_and_links_from_the_run_config(self):
        # one database holding a second study rather than two databases at the same locus:
        # `serve` files them under that key, so a second one would replace the first instead
        # of sitting beside it - and this route has to name every study either way holds
        client = self.serve(two_study_dataset())

        status, body = self.get(client, '/qtl/species_and_loci')

        self.assertEqual(status, 200)
        # sorted by project then locus, so a caller sees the studies in order; a run with no
        # config still earns its own entry, since studies are recorded before links
        self.assertEqual(body['datasets'], [{'species': 'Human', 'locus': 'IGK', 'project': 'P1'},
                                            {'species': 'Human', 'locus': 'IGK', 'project': 'P3'}])
        self.assertEqual(body['projects'], {'Human': ['P1', 'P3']})
        # only web links survive; the config also carried an ftp address, which has no href a
        # page could use. The second study published no config at all, so it brings no link
        self.assertEqual(body['links'], {'Human': {'P1': {'article_url': 'https://doi.org/10.1234/guqtl-igk'}}})

    def test_a_run_without_project_is_unknown_not_guessed(self):
        db = Database()
        db.details('IGK')
        db.run()  # a database built before the column existed
        client = self.serve(db)

        status, body = self.get(client, '/qtl/species_and_loci')

        self.assertEqual(status, 200)
        self.assertEqual(body['projects'], {'Human': ['']})
        self.assertEqual(body['datasets'], [{'species': 'Human', 'locus': 'IGK', 'project': None}])

    def test_a_database_that_records_no_locus_falls_back_to_its_own_key(self):
        db = Database(locus='IGKHOLD')
        db.run(project='P1')  # no details row: the file says nothing about itself
        client = self.serve(db)

        status, body = self.get(client, '/qtl/species_and_loci')

        self.assertEqual(status, 200)
        self.assertEqual(body['loci'], {'Human': ['IGKHOLD']})
        self.assertEqual(body['datasets'], [{'species': 'Human', 'locus': 'IGKHOLD',
                                             'project': 'P1'}])

    def test_a_hidden_locus_is_offered_nowhere(self):
        with patch.object(qtl, 'HIDDEN_LOCI', {'IGH'}):
            client = self.serve(igk_dataset(), igh_dataset())
            status, body = self.get(client, '/qtl/species_and_loci')

        self.assertEqual(status, 200)
        self.assertEqual(body['loci'], {'Human': ['IGK']})
        self.assertEqual([d['locus'] for d in body['datasets']], ['IGK'])

    def test_unknown_species_is_a_404_and_no_sweep_happens(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/ascs/Macaque/IGK')
        self.assertEqual((status, body), (404, {'message': 'Species not found'}))


class AscsTests(QtlCase):
    """/qtl/ascs/<species>/<locus>: the ASCs tested, and their best hit."""

    def test_scanned_ascs_with_their_counts(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/ascs/Human/IGK')

        self.assertEqual(status, 200)
        # sorted by segment then name, and the segment letter sorts before the ASC does:
        # `J` comes first even though V carries the stronger hits. D8 is in the table with
        # no associations, so it was never scanned and does not appear here - but see
        # SummaryTests.test_gene_summary_counts_every_asc_including_unscanned_ones
        self.assertEqual([a['asc'] for a in body['ascs']], ['J4', 'J6', 'V1-13/1D-13', 'V3-20'])

        j4, j6, merged, v3_20 = body['ascs']
        # three variants hit the merged cluster, two of them significantly; `n_member`
        # is null for a merged cluster because its members cannot be told apart
        self.assertEqual(merged, {'asc': 'V1-13/1D-13', 'segment': 'V', 'n_member': None,
                                  'n_variants': 3, 'n_significant': 2,
                                  'best_neglog10_p': 7.0})
        self.assertEqual(v3_20, {'asc': 'V3-20', 'segment': 'V', 'n_member': 7, 'n_variants': 1,
                                 'n_significant': 1, 'best_neglog10_p': 5.5})
        # three variants hit J4 - two of them non-significantly, so the count is of every
        # variant the scan touched and only one of them crossed threshold
        self.assertEqual(j4, {'asc': 'J4', 'segment': 'J', 'n_member': 5, 'n_variants': 3,
                              'n_significant': 1, 'best_neglog10_p': 4.8})
        # J6 was scanned - VH hit it at 3.0 - but nothing significant, which is the
        # difference between "no signal" and "not looked at"
        self.assertEqual(j6, {'asc': 'J6', 'segment': 'J', 'n_member': 4, 'n_variants': 1,
                              'n_significant': 0, 'best_neglog10_p': 3.0})

    def test_thresholds_are_reported_exactly_as_published(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/ascs/Human/IGK')

        thresholds = body['thresholds']
        self.assertEqual(status, 200)
        # in the order inserted: usage first, then the pairing scan
        self.assertEqual([t['analysis'] for t in thresholds], ['usage', 'pairing'])

        usage = thresholds[0]
        self.assertEqual(sorted(usage), ['analysis', 'conditional', 'grouped_by', 'n_asc',
                                         'n_independent', 'n_significant_variants', 'n_subjects',
                                         'n_variants', 'neglog10_threshold', 'threshold'])
        self.assertEqual(usage['threshold'], 0.01)
        # -log10 of the published threshold, at full precision: 2.0 for 0.01 and 8.0
        # for 1e-8 are both exact in floating point, so no tolerance is needed here
        self.assertAlmostEqual(usage['neglog10_threshold'], 2.0)
        self.assertEqual(usage['n_subjects'], 9)
        self.assertEqual(usage['n_variants'], 6)

        pairing = thresholds[1]
        self.assertEqual(pairing['conditional'], 'P(J|D)')
        self.assertEqual(pairing['grouped_by'], 'D')
        self.assertAlmostEqual(pairing['neglog10_threshold'], 8.0)

    def test_dropped_columns_are_not_invented(self):
        """The published `n_excluded` and `n_independent_significant` do not travel."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/ascs/Human/IGK')

        self.assertEqual(status, 200)
        # Blocker for a later ticket: these two are stored by every run and the view
        # publishes neither. Asserting their absence rather than silently accepting it
        # is what keeps that omission visible instead of looking like a decision.
        for threshold in body['thresholds']:
            self.assertNotIn('n_excluded', threshold)
            self.assertNotIn('n_independent_significant', threshold)

    def test_a_database_holding_no_results_offers_neither_ascs_nor_thresholds(self):
        db = Database(locus='IGKC')
        db.details('IGKC')
        db.run(project='P1')  # registered, so it is offered; nothing scanned yet

        client = self.serve(db)

        status, body = self.get(client, '/qtl/ascs/Human/IGKC')

        self.assertEqual((status, body), (200, {'ascs': [], 'thresholds': []}))

    def test_unknown_locus_is_a_404(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/ascs/Human/IGL')
        self.assertEqual((status, body), (404, {'message': 'Locus not found'}))


# The guard counts projects rather than studies, and says so in these words. Named once
# because five tests across the view classes ask for it. It is reached only while no
# ?project= has narrowed the catalogue to one entry: `check_species_locus` defaults to
# the project this request carried, so a named study filters before anything is counted.
TWO_PROJECT_REFUSAL = ('2 projects hold IGK results; name one with ?project=. These '
                       'analyses are per project and are not pooled across them.')


class DatabaseTests(QtlCase):
    """One database holding more than one study: refused, never pooled."""

    def test_two_studies_at_one_locus_are_refused_rather_than_mixed(self):
        client = self.serve(two_study_dataset())

        status, body = self.get(client, '/qtl/ascs/Human/IGK')

        self.assertEqual(status, 400)
        # the guard sits in `check_species_locus`, before any view reaches a session,
        # so this is the same answer for all nine routes that ask it
        self.assertEqual(body['message'], TWO_PROJECT_REFUSAL)

    def test_naming_a_project_of_a_two_run_database_never_returns_the_other(self):
        """`?project=` narrows the catalogue; it does not yet filter a session."""
        client = self.serve(two_study_dataset())

        for project in ('P1', 'P3'):
            # see `QtlCase.not_served`: the guard is skipped here, and neither outcome may be
            # one study's numbers arriving under the other's name
            self.not_served(client, '/qtl/ascs/Human/IGK?project=%s' % project)

    def test_a_project_the_database_never_saw_is_a_404_not_a_refusal(self):
        """A name the catalogue does not hold is answered as absent, before ambiguity."""
        client = self.serve(two_study_dataset())

        status, body = self.get(client, '/qtl/ascs/Human/IGK?project=NOPE')

        # narrowed to nothing rather than left ambiguous, so it cannot refuse and cannot mix
        self.assertEqual((status, body), (404, {'message': 'No IGK results for project NOPE'}))

    def test_a_single_study_dataset_needs_no_project(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/ascs/Human/IGK?project=P1')

        self.assertEqual(status, 200)
        self.assertEqual(len(body['ascs']), 4)

    def test_a_project_that_holds_no_results_at_this_locus_is_a_404(self):
        client = self.serve(igk_dataset(project='P1'))

        status, body = self.get(client, '/qtl/ascs/Human/IGK?project=P3')

        self.assertEqual((status, body), (404, {'message': 'No IGK results for project P3'}))

    def test_a_second_study_at_the_same_locus_is_reachable_by_its_own_project(self):
        client = self.serve(igk_dataset(project='P1'), sibling_dataset(project='P2'))

        status, body = self.get(client, '/qtl/manhattan/Human/IGK?project=P2')

        # one point per variant, at the strength this study found, not the other's
        self.assertEqual(status, 200)
        self.assertEqual([(p['variant'], p['neglog10_p']) for p in body['points']],
                         [('chr2_88872893', 9.9)])
        self.assertEqual(body['contig'], 'chr2')

    def test_the_run_filter_does_not_reach_the_queries_yet(self):
        """Documents why the guard exists rather than filtering on `run_id`.

        The dimension tables carry `run_id` and no view filters on it, so a database
        with two studies cannot be answered per study at all - which is the whole
        reason two of them get a 400 instead of both datasets' numbers.
        """
        db = two_study_dataset()

        # `ResultProxy` is not a list of rows; iterating it is the 1.3 way to read one
        runs = sorted(row[0] for row in db.session.execute(text('select id from qtl_run')))
        self.assertEqual(runs, [1, 2])
        # `qtl_session` refuses the database; the guard says so out loud instead
        self.assertIsNone(qtl.qtl_session('Human', 'IGK'))


class ManhattanTests(QtlCase):
    """What the plot shows: one point per variant, its strongest signal, and its leads."""

    def test_every_variant_appears_once_with_its_strongest_signal(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/manhattan/Human/IGK')
        self.assertEqual(status, 200)

        # genomic order, not strongest-first: the axis is drawn in position order, and a
        # variant's row states its own strongest signal and the ASC that produced it -
        # chr2_88872893 hit 7.0 against V1-13/1D-13 and only 4.8 against J4, so the view
        # reports the maximum rather than whichever row it met first
        self.assertEqual(
            [(p['variant'], p['pos'], p['neglog10_p'], p['significant'], p['asc'], p['gene'],
              p['feature']) for p in body['points']], [
                ('chr2_88872893', 88872893, 7.0, True, 'V1-13/1D-13', 'IGKV1-13', 'coding'),
                ('chr2_88900456', 88900456, 5.5, True, 'V3-20', 'IGKV3-20', 'utr'),
                ('chr2_89000123', 89000123, 6.5, True, 'V1-13/1D-13', 'IGKJ4', 'coding'),
                ('chr2_89120567', 89120567, 4.5, False, 'J4', None, 'leader'),
                ('chr2_89200111', 89200111, 3.0, False, 'J6', None, 'utr'),
                ('chr2_89250000', 89250000, 1.2, False, 'J4', 'IGKJ6', 'coding'),
            ])

        self.assertEqual(body['locus'], 'IGK')
        self.assertIsNone(body['asc'])
        # IGH sits on a locus-relative contig literally named `igh` while the light
        # chains use chr2 / chr22, so the frame its positions are in is stated rather
        # than inferred from the locus name
        self.assertEqual(body['contig'], 'chr2')
        self.assertEqual([t['analysis'] for t in body['thresholds']], ['usage', 'pairing'])

    def test_naming_one_asc_keeps_its_variants_and_drops_the_rest(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/manhattan/Human/IGK?asc=J4')
        self.assertEqual(status, 200)
        self.assertEqual(body['asc'], 'J4')

        # only where J4 was actually tested against a variant is there a row here; the
        # two variants that never saw it are absent rather than zeroed
        self.assertEqual(
            [(p['variant'], p['neglog10_p'], p['significant']) for p in body['points']],
            [('chr2_88872893', 4.8, True), ('chr2_89120567', 4.5, False),
             ('chr2_89250000', 1.2, False)])

    def test_an_asc_nobody_tested_leaves_the_plot_empty_not_404(self):
        """An unknown ASC is a query over an empty name, so the response is still a plot."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/manhattan/Human/IGK?asc=NO-SUCH-ASC')
        self.assertEqual(status, 200)
        self.assertEqual(body['points'], [])
        self.assertEqual(body['leads'], [])
        # the contig comes off the variant table rather than the ASC join, so it survives
        self.assertEqual(body['contig'], 'chr2')

    def test_leads_are_the_runs_own_labels_not_the_strongest_rows(self):
        """`is_lead` is a column in the source data, and this lists exactly what was labelled."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/manhattan/Human/IGK')
        self.assertEqual(status, 200)

        # four rows carry the flag, strongest first. The last is *not* significant:
        # significance and lead label are separate columns in the source data, and
        # treating one as a subset of the other would silently drop real findings
        self.assertEqual(
            [(lead['variant'], lead['pos'], lead['asc'], lead['neglog10_p'])
             for lead in body['leads']], [
                ('chr2_88872893', 88872893, 'V1-13/1D-13', 7.0),
                ('chr2_89000123', 89000123, 'V1-13/1D-13', 6.5),
                ('chr2_88900456', 88900456, 'V3-20', 5.5),
                ('chr2_89250000', 89250000, 'J4', 1.2),
            ])

    def test_a_lead_in_another_asc_disappears_when_that_asc_is_named(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/manhattan/Human/IGK?asc=J4')
        self.assertEqual(status, 200)
        # only chr2_89250000 is labelled against J4; the three V-segment leads belong to
        # a different scan and are not offered as if they explained this ASC
        self.assertEqual([lead['variant'] for lead in body['leads']], ['chr2_89250000'])

    def test_a_lead_carries_no_genotype_published_values(self):
        """Lead rows publish the variant's own fields raw, and this fixture publishes none."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/manhattan/Human/IGK')
        self.assertEqual(status, 200)

        for lead in body['leads']:
            # `min_genotype_group` and `well_powered` are not re-derived on this route,
            # unlike /qtl/variant: the pipeline says nothing, so the view does not guess.
            # The derived values live on that route alone (see VariantTests)
            self.assertIsNone(lead['min_genotype_group'])
            self.assertIsNone(lead['well_powered'])

    def test_an_older_database_without_summary_columns_agrees_with_the_stored_one(self):
        """Both branches answer the same question, so neither may drift from the other."""
        # built without the columns rather than emptied of them: sqlite will not drop a
        # column carrying its own foreign key, and `_has_summary` is asked before rows go in
        db = igk_dataset(older=True)
        client = self.serve(db)

        status, body = self.get(client, '/qtl/manhattan/Human/IGK')
        self.assertEqual(status, 200)
        # identical to the stored-maxima case, including which ASC produced each maximum:
        # `is_lead` here is filtered on its own rows, not on the variant's summary column
        self.assertEqual(
            [(p['variant'], p['neglog10_p'], p['significant'], p['asc']) for p in body['points']], [
                ('chr2_88872893', 7.0, True, 'V1-13/1D-13'),
                ('chr2_88900456', 5.5, True, 'V3-20'),
                ('chr2_89000123', 6.5, True, 'V1-13/1D-13'),
                ('chr2_89120567', 4.5, False, 'J4'),
                ('chr2_89200111', 3.0, False, 'J6'),
                ('chr2_89250000', 1.2, False, 'J4'),
            ])


class VariantTests(QtlCase):
    """A variant's identity, every ASC scan of it, and its genotype classes."""

    def test_a_genotyped_variant_reports_derived_classes_and_counts(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/variant/Human/IGK/chr2_89200111')
        self.assertEqual(status, 200)

        # five subjects in class 0 and four in class 2, so the derived smallest is four -
        # `min_genotype_group` is a subject count of what is actually there, not an index
        # into the classes, and it is one below WELL_POWERED_MIN's five
        self.assertEqual(body['genotype_counts'], {'0': 5, '2': 4})
        self.assertEqual(body['min_genotype_group'], 4)
        self.assertTrue(body['has_genotypes'])

        association = body['associations'][0]
        self.assertEqual(association['asc'], 'J6')
        self.assertEqual(association['segment'], 'J')
        # the p-value is the reciprocal of neglog10_p, stored at build time and echoed here
        self.assertAlmostEqual(association['p_value'], 1e-3)
        self.assertAlmostEqual(association['neglog10_p'], 3.0)
        self.assertFalse(association['significant'])
        # `n` is the cohort the scan ran over, which differs from the nine subjects
        # actually genotyped here; both are reported rather than either being derived
        self.assertEqual(association['n'], 9)

    def test_a_variant_nobody_genotyped_reports_no_classes(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/variant/Human/IGK/chr2_88872893')
        self.assertEqual(status, 200)

        # two ASCs scanned it, strongest first; only one is a labelled lead. The effect size
        # and its standard error belong to the scan rather than to this variant's genotypes,
        # so they are echoed even where no subject has a call: `min_genotype_group` and
        # `well_powered` are the two that cannot be stated without them
        self.assertEqual(body['associations'], [
            {
                'asc': 'V1-13/1D-13',
                'segment': 'V',
                'beta': -0.4,
                'se': 0.2,
                'p_value': 10 ** -7.0,
                'neglog10_p': 7.0,
                'significant': True,
                'n': 9,
                'min_genotype_group': None,
                'well_powered': None,
                'is_lead': True,
            }, {
                'asc': 'J4',
                'segment': 'J',
                # 4.8 is below the run's own cut-off, so this row carries the other sign
                'beta': 0.3,
                'se': 0.2,
                'p_value': 10 ** -4.8,
                'neglog10_p': 4.8,
                'significant': True,
                'n': 9,
                'min_genotype_group': None,
                'well_powered': None,
                'is_lead': False,
            }])

        self.assertEqual([a['neglog10_p'] for a in body['associations']], [7.0, 4.8])
        # "how many genes does this variant drive" is the number of ASC scans it appeared
        # in, not the number of significant rows: both associations are real even where
        # only one is
        self.assertEqual(body['n_tested'], 2)
        self.assertEqual(body['n_significant'], 2)
        self.assertEqual(body['genotype_counts'], {})
        # with no classes there is nothing to derive from, so the derived fields stay empty
        # rather than inventing a smallest class of zero subjects
        self.assertIsNone(body['min_genotype_group'])
        self.assertFalse(body['has_genotypes'])

    def test_identity_and_gene_metadata_travel_with_the_signal(self):
        """The variant row carries what the GWAS side would need, not just the p-value."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/variant/Human/IGK/chr2_89120567')
        self.assertEqual(status, 200)

        # this one sits between two genes with no gene name recorded in the run, so
        # `gene` is null rather than empty - a boundary of the fixture, not a guess by the
        # view. Both `n_tested`-free fields travel as published
        self.assertIsNone(body['variant']['gene'])
        self.assertEqual(body['variant']['feature'], 'leader')
        self.assertEqual(body['variant']['contig'], 'chr2')
        self.assertEqual(body['variant']['pos'], 89120567)
        self.assertEqual(body['locus'], 'IGK')

    def test_an_unknown_variant_is_404_not_an_empty_payload(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/variant/Human/IGK/chr2_nosuchgene')
        self.assertEqual(status, 404)
        self.assertEqual(body, {'message': 'No such variant: chr2_nosuchgene'})

    def test_lookup_finds_a_variant_across_the_offered_loci(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/variant_lookup/Human/chr2_88872893')
        self.assertEqual(status, 200)
        self.assertEqual(body['locus'], 'IGK')
        # strongest-first within this dataset, as everywhere else associations are
        self.assertEqual([a['asc'] for a in body['associations']], ['V1-13/1D-13', 'J4'])

    def test_lookup_of_a_variant_that_is_nowhere_stated(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/variant_lookup/Human/chr2_nosuchgene')
        self.assertEqual(status, 404)
        self.assertEqual(body, {'message': 'No such variant: chr2_nosuchgene'})

    def test_a_variant_in_an_unmixed_dataset_is_not_resolvable_by_project(self):
        """`?project=` is documented on this route but the sweep never reads it.

        Pinned as current behaviour, not endorsed: a locus holding two studies has no
        resolvable session without a project filter, so its variants are absent from the
        lookup while every other view refuses them outright with 400.
        """
        client = self.serve(two_study_dataset())

        for query in ('/qtl/variant_lookup/Human/chr2_88872893',
                      '/qtl/variant_lookup/Human/chr2_88872893?project=P1',
                      '/qtl/variant_lookup/Human/chr2_88872893?project=P2'):
            status, body = self.get(client, query)
            self.assertEqual(status, 404, query)
            self.assertEqual(body, {'message': 'No such variant: chr2_88872893'})

    def test_variant_usage_pairs_each_subject_with_their_own_asc_usage(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/variant_usage/Human/IGK/chr2_89200111?asc=J6')
        self.assertEqual(status, 200)
        self.assertEqual(body['variant'], 'chr2_89200111')
        self.assertEqual(body['asc'], 'J6')
        self.assertEqual(body['segment'], 'J')

        # one row per genotyped subject. The X subjects are absent because they carry no
        # call here, and the join is an inner join on both keys rather than a left join
        self.assertEqual([s['subject'] for s in body['subjects']],
                         [name for name, _, _ in IGK_J6_USAGE])

        for (name, count, total), row in zip(IGK_J6_USAGE, body['subjects']):
            usage = count / 10.0
            self.assertEqual(row['count'], count)
            self.assertEqual(row['total'], total)
            # usage is the share of this subject's own repertoire for J4's segment:
            # a count over a pseudocount-including total, which cannot be recomputed
            # without `n`
            self.assertAlmostEqual(row['usage'], usage)
            self.assertEqual(row['dosage'], float(row['genotype']))

        # S0's zero call has no logit; the rest are echoed verbatim from storage rather
        # than recomputed by the view
        self.assertIsNone(body['subjects'][0]['logit_usage'])
        for row in body['subjects'][1:]:
            self.assertAlmostEqual(row['logit_usage'], math.log(row['usage']))

    def test_variant_usage_publishes_rather_than_derives(self):
        """This route reports what the run stored, unlike /qtl/variant."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/variant_usage/Human/IGK/chr2_89200111?asc=J6')
        self.assertEqual(status, 200)

        association = body['association']
        # no genotype counts were published for this variant, so the fields that would
        # qualify the p-value are empty here while /qtl/variant derives them from those
        # counts - a difference between the two routes rather than a disagreement
        self.assertIsNone(association['min_genotype_group'])
        self.assertIsNone(association['well_powered'])
        self.assertEqual(association['n'], 9)
        self.assertFalse(association['significant'])

    def test_variant_usage_needs_an_asc_and_a_matching_one(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/variant_usage/Human/IGK/chr2_89200111')
        self.assertEqual(status, 400)
        self.assertEqual(body, {'message': 'An asc is required'})

        status, body = self.get(client, '/qtl/variant_usage/Human/IGK/chr2_89200111?asc=NO-SUCH-ASC')
        self.assertEqual(status, 404)
        self.assertEqual(body, {'message': 'No such ASC: NO-SUCH-ASC'})

    def test_variant_usage_of_a_variant_without_that_asc(self):
        """An ASC exists in the locus but was never tested against this variant."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/variant_usage/Human/IGK/chr2_89200111?asc=J4')
        self.assertEqual(status, 200)
        # no dosage rows exist for J4 and neither does an association, so the join is
        # empty; `association` is None rather than absent from the payload, which the
        # client distinguishes by presence rather than truthiness
        self.assertIsNone(body['association'])


class DbsnpBoundaryTests(QtlCase):
    """What a variant says when the record carries nothing a client might expect."""

    def test_a_locus_relative_contig_has_no_mapped_id_yet(self):
        """IGH is named for its own contig, which no GRCh38 mapping can resolve from here."""
        db = igh_dataset()
        client = self.serve(db)

        status, body = self.get(client, '/qtl/variant/Human/IGH/igh_963055')
        self.assertEqual(status, 200)
        # no map is configured for this test process, so the payload states the absence
        # rather than inventing an rsID - and IGH's contig would have to be converted to
        # GRCh38 coordinates before any mapping could say anything about it at all
        self.assertEqual(body['dbsnp'], None)
        self.assertTrue(body['has_genotypes'])

    def test_a_variant_published_without_n_or_classes_still_resolves(self):
        """A database built with fewer fields than the current model carries."""
        client = self.serve(igh_dataset())

        status, body = self.get(client, '/qtl/variant/Human/IGH/igh_963055')
        self.assertEqual(status, 200)

        # this run recorded no cohort size and no gene name, so both arrive as null. The
        # payload does not substitute a guess for either - `n` is published per variant by
        # the pipeline, not reconstructed from genotypes
        association = body['associations'][0]
        self.assertIsNone(association['n'])
        self.assertEqual(body['genotype_counts'], {'0': 2})
        self.assertEqual(body['min_genotype_group'], 2)
        # two subjects in one class only, so the run's own rule says not well powered;
        # that is a derived value here, unlike on /qtl/variant_usage and Manhattan leads
        self.assertIs(association['well_powered'], False)
        self.assertTrue(association['significant'])


class SearchTests(QtlCase):
    """One typed query answered across every locus: is it a variant, or does a gene drive it?"""

    def test_a_position_needle_finds_every_variant_of_the_locus(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/search/Human?q=chr2')
        self.assertEqual(status, 200)

        # strongest first across the whole species, then each one's own best hit:
        # chr2_88872893 reported 7.0 against V1-13/1D-13 while J4 only saw 4.8 of it
        self.assertEqual(
            [(v['locus'], v['variant'], v['pos'], v['gene'], v['feature'], v['neglog10_p'], v['asc'],
              v['significant']) for v in body['variants']], [
                ('IGK', 'chr2_88872893', 88872893, 'IGKV1-13', 'coding', 7.0, 'V1-13/1D-13', True),
                ('IGK', 'chr2_89000123', 89000123, 'IGKJ4', 'coding', 6.5, 'V1-13/1D-13', True),
                ('IGK', 'chr2_88900456', 88900456, 'IGKV3-20', 'utr', 5.5, 'V3-20', True),
                ('IGK', 'chr2_89120567', 89120567, None, 'leader', 4.5, 'J4', False),
                ('IGK', 'chr2_89200111', 89200111, None, 'utr', 3.0, 'J6', False),
                ('IGK', 'chr2_89250000', 89250000, 'IGKJ6', 'coding', 1.2, 'J4', False),
            ])

        # a positional id names no gene, so the gene side has nothing to offer either
        self.assertEqual(body['genes'], [])

    def test_a_gene_needle_matches_the_cluster_that_contains_it(self):
        """ASC names drop the locus, so `IGKJ4` finds the group stored as `J4`."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/search/Human?q=IGKJ4')
        self.assertEqual(status, 200)

        self.assertEqual(body['genes'], [{
            'locus': 'IGK',
            'asc': 'J4',
            # reported under the name someone would type rather than as stored: `J4` with
            # no locus prefix, since IGL's `V9-49` is the gene IGLV9-49
            'gene': 'IGKJ4',
            'segment': 'J',
            # association rows rather than distinct variants - within one gene the table
            # is unique on the pair, so the two are the same number here
            'n_variants': 3,
            'n_significant': 1,
            'best_neglog10_p': 4.8,
        }])
        # a positional id names no gene, so nothing comes back on that side either
        self.assertEqual(body['variants'], [])

    def test_a_merged_cluster_is_found_by_a_member_it_does_not_store(self):
        """`V1-13/1D-13` is IGKV1-13 and IGKV1D-13 together, stored without its members."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/search/Human?q=IGKV1D')
        self.assertEqual(status, 200)

        # someone typing either member of a merged cluster finds the group that contains
        # it. The stored name carries no slash here - `V3-20` is not merged - so what is
        # asserted is that a second name resolves to the same row, and the group is then
        # reported once rather than twice
        self.assertEqual(body['genes'], [
            {'locus': 'IGK', 'asc': 'V1-13/1D-13', 'gene': 'IGKV1-13/1D-13', 'segment': 'V',
             'n_variants': 3, 'n_significant': 2, 'best_neglog10_p': 7.0}])

    def test_a_search_shorter_than_two_characters_is_empty_before_it_is_valid(self):
        """One character matches every gene in the database, so it is refused first."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/search/Human?q=a')
        self.assertEqual(status, 200)
        self.assertEqual(body, {'query': 'a', 'variants': [], 'genes': []})

    def test_an_empty_query_is_empty_without_checking_the_species(self):
        """The short-circuit happens before the species is validated."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/search/Martian?q=')
        self.assertEqual(status, 200)
        self.assertEqual(body, {'query': '', 'variants': [], 'genes': []})

    def test_surrounding_whitespace_is_stripped_not_matched(self):
        """`chr2 ` would otherwise be a needle no variant contains."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/search/Human?q=%20chr2%20')
        self.assertEqual(status, 200)
        self.assertEqual(body['query'], 'chr2')
        self.assertEqual(len(body['variants']), 6)

    def test_a_species_with_no_results_here_is_404_only_for_a_real_query(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/search/Martian?q=chr2')
        self.assertEqual(status, 404)
        self.assertEqual(body, {'message': 'Species not found'})

    def test_kind_limits_which_scan_runs_and_not_what_the_other_says(self):
        client = self.serve(igk_dataset())

        status, variants_only = self.get(client, '/qtl/search/Human?q=chr2&kind=variant')
        self.assertEqual(status, 200)
        self.assertEqual(len(variants_only['variants']), 6)
        # the gene scan is skipped rather than run and discarded, so nothing appears here
        self.assertEqual(variants_only['genes'], [])

        status, genes_only = self.get(client, '/qtl/search/Human?q=IGKJ&kind=gene')
        self.assertEqual(status, 200)
        # `IGKJ` matches the J4 and J6 ASCs through the qualified name each of them answers
        # to; every other scanned gene is a V or D gene and carries no such name. Both are
        # this one database's, so the locus says itself twice rather than once - and only
        # the variant side has no id containing `IGKJ`
        self.assertEqual([(g['asc'], g['locus']) for g in genes_only['genes']], [('J4', 'IGK'), ('J6', 'IGK')])
        self.assertEqual(genes_only['variants'], [])

    def test_a_needle_matching_nothing_returns_empty_lists_not_an_error(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/search/Human?q=zzzzz')
        self.assertEqual(status, 200)
        self.assertEqual(body['variants'], [])
        self.assertEqual(body['genes'], [])

    def test_the_result_lists_are_capped_and_ordered_by_strength(self):
        """30 variants, more results than either side can show."""
        client = self.serve(cap_dataset(30))

        status, body = self.get(client, '/qtl/search/Human?q=chr2_89')
        self.assertEqual(status, 200)

        # the strongest first, then cut at 25: with every maximum distinct here, a tie
        # would make the boundary ambiguous rather than arbitrary
        expected_names = ['chr2_89%05d' % i for i in reversed(range(30))][:25]
        self.assertEqual([v['variant'] for v in body['variants']], expected_names)

    def test_gene_results_are_capped_too(self):
        client = self.serve(gene_cap_dataset())

        status, body = self.get(client, '/qtl/search/Human?q=IGKJ')
        self.assertEqual(status, 200)

        # all 26 ASC names contain the qualified `IGKJ` name each of them answers to, and
        # each scored one significant variant, so the cut is made among tied rows: which of
        # the 26 drops out is tie-order rather than signal. The cap itself and that every
        # returned row carries a score are both exact; naming the survivor is not, and
        # asserting it here would freeze an accident. `q` has to be two characters or more -
        # below that the route returns empty lists whatever these would have held
        names = [g['asc'] for g in body['genes']]
        self.assertEqual(len(names), 25)
        self.assertTrue(set(names).issubset({'J%02d' % n for n in range(26)}))
        self.assertEqual({g['n_significant'] for g in body['genes']}, {1})


class SummaryTests(QtlCase):
    """Where the significant variants are, counted per site rather than per association."""

    def test_counts_and_segments_are_derived_from_the_significant_rows(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/usage_summary/Human')
        self.assertEqual(status, 200)

        # distinct variants per (segment, feature): VA is significant against a V and a J
        # ASC, so it counts under both and the segments do not sum to the locus total -
        # which the response says rather than letting the figure imply otherwise
        # sorted rather than in sequence: these come from a `group_by`, and nothing in the
        # route promises SQL to arrive in any order, so which one comes first is SQLite's to choose
        self.assertEqual(
            sorted((r['locus'], r['segment'], r['feature'], r['n']) for r in body['rows']), [
                ('IGK', 'J', 'coding', 1),
                ('IGK', 'V', 'coding', 2),
                ('IGK', 'V', 'utr', 1),
            ])

        self.assertEqual(body['segments'], ['V', 'J'])
        # `utr` is not folded into `intergenic` here even though the manuscript figure does
        self.assertEqual(body['features'], ['coding', 'utr'])
        self.assertEqual(body['totals']['IGK'], {'n_variants': 6, 'n_significant': 3})
        self.assertIsNone(body['project'])

    def test_a_project_filter_reaches_the_locus_list(self):
        client = self.serve(igk_dataset(project='P1'), igl_dataset(project='P2'))

        status, body = self.get(client, '/qtl/usage_summary/Human?project=P1')
        self.assertEqual(status, 200)
        self.assertEqual(body['loci'], ['IGK'])
        # `keys()` is a view rather than a sequence, so it is compared as one: this says the
        # other study's locus contributes no figure here, not merely that it has no row
        self.assertEqual(sorted(body['totals']), ['IGK'])

    def test_a_project_holding_nothing_here_is_empty_rather_than_404(self):
        """This route reads the project itself rather than going through the guard."""
        client = self.serve(igk_dataset(project='P1'))

        status, body = self.get(client, '/qtl/usage_summary/Human?project=P3')
        self.assertEqual(status, 200)
        self.assertEqual(body['loci'], [])
        self.assertEqual(body['rows'], [])
        self.assertEqual(body['totals'], {})

    def test_an_unmixed_locus_in_the_list_has_no_counts_of_its_own(self):
        """Two studies at one locus: listed, but silently absent from the figures."""
        client = self.serve(two_study_dataset())

        status, body = self.get(client, '/qtl/usage_summary/Human')
        self.assertEqual(status, 200)
        # pinned as current behaviour rather than endorsed: no view can pick one study, so
        # this locus is listed and then skipped - a figure that says nothing about it
        # instead of the 400 every other route returns
        self.assertIn('IGK', body['loci'])
        self.assertNotIn('IGK', body['totals'])

    def test_a_locus_with_nothing_significant_reports_the_denominator(self):
        """Zero significant variants is a result, not an absent one."""
        db = Database(locus='IGK')
        db.details('IGK')
        run_id = db.run(project='P1')
        db.asc(run_id, 'J4', segment='J', n_member=5)
        db.variant(run_id, 'chr2_88872893', contig='chr2', pos=88872893, gene='IGKV1-13',
                   feature='coding')
        client = self.serve(db)

        status, body = self.get(client, '/qtl/usage_summary/Human')
        self.assertEqual(status, 200)
        # nothing reached significance, so there are no rows - but the counts this view
        # exists to put next to them are still stated, and reading a zero as "no scan was
        # run" is exactly why they are published separately from `rows`
        self.assertEqual(body['rows'], [])
        self.assertEqual(body['totals']['IGK'], {'n_variants': 1, 'n_significant': 0})
        self.assertEqual(body['segments'], [])
        self.assertEqual(body['features'], [])

    def test_a_second_locus_contributes_its_own_rows_alongside_the_first(self):
        client = self.serve(igk_dataset(project='P1'), igl_dataset(project='P2'))

        status, body = self.get(client, '/qtl/usage_summary/Human')
        self.assertEqual(status, 200)
        # `loci_for` sorts, so the two loci arrive in alpha order rather than by dataset id
        self.assertEqual(body['loci'], ['IGK', 'IGL'])
        # a single variant at one locus is that locus's whole result: the totals are per
        # dataset rather than pooled, because no view can pool them
        self.assertEqual(body['totals']['IGL'], {'n_variants': 1, 'n_significant': 1})
        self.assertEqual(body['segments'], ['V', 'J'])

    def test_gene_rows_include_genes_that_were_scanned_and_found_nothing(self):
        """A list of only the hits reads as though the rest were never looked at."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/gene_summary/Human/IGK')
        self.assertEqual(status, 200)

        by_asc = {g['asc']: g for g in body['genes']}
        self.assertEqual(len(by_asc), 5)
        # V1-13/1D-13 reached significance at two sites, both coding; J4's one significant
        # variant is the same site VA was already counted under, so this gene is not
        # scored twice for it - only its own distinct count carries through
        self.assertEqual(by_asc['V1-13/1D-13']['n_significant'], 2)
        self.assertEqual(by_asc['V1-13/1D-13']['by_feature'], {'coding': 2})
        self.assertEqual(by_asc['V3-20']['by_feature'], {'utr': 1})
        self.assertEqual(by_asc['J4']['by_feature'], {'coding': 1})
        # every gene in the run is listed, including D8 with no associations at all: an
        # absent row implies a gene that was never tested
        self.assertEqual(by_asc['D8']['n_significant'], 0)
        self.assertEqual(by_asc['D8']['by_feature'], {})
        self.assertEqual(by_asc['J6']['n_significant'], 0)

    def test_each_gene_carries_the_denominator_and_its_strongest_site(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/gene_summary/Human/IGK')
        self.assertEqual(status, 200)
        by_asc = {g['asc']: g for g in body['genes']}

        # `n_tested` is the number of variants this gene was scanned against, association
        # rows counted per variant - so a rate read off it cannot double-count a variant
        self.assertEqual(by_asc['V1-13/1D-13']['n_tested'], 3)
        self.assertEqual(by_asc['J4']['n_tested'], 3)
        self.assertEqual(by_asc['J6']['n_tested'], 1)
        # D8 was scanned against nothing at all, which is not the same statement as
        # "nothing significant here"
        self.assertEqual(by_asc['D8']['n_tested'], 0)

        self.assertEqual(by_asc['V1-13/1D-13']['lead'], {
            'variant': 'chr2_88872893', 'pos': 88872893, 'contig': 'chr2', 'neglog10_p': 7.0})
        self.assertEqual(by_asc['V3-20']['lead'], {
            'variant': 'chr2_88900456', 'pos': 88900456, 'contig': 'chr2', 'neglog10_p': 5.5})
        # J6 has a row in the table but no significant hit, so there is no lead to place
        self.assertIsNone(by_asc['J6']['lead'])

    def test_gene_rows_arrive_strongest_first(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/gene_summary/Human/IGK')
        self.assertEqual(status, 200)

        counts = [g['n_significant'] for g in body['genes']]
        self.assertEqual(counts, sorted(counts, reverse=True))
        self.assertEqual(body['n_genes_scanned'], 5)
        self.assertEqual(body['n_genes_with_signal'], 3)
        # every scanned gene contributes its segment, not just the ones that hit: D8 is
        # a D gene with no associations at all, so this list says what was tested for
        self.assertEqual(body['segments'], ['V', 'D', 'J'])

    def test_an_unknown_locus_is_404_and_a_second_study_at_it_is_refused(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/gene_summary/Human/IGL')
        self.assertEqual(status, 404)
        self.assertEqual(body, {'message': 'Locus not found'})

        status, body = self.get(client, '/qtl/gene_summary/Martian/IGK')
        self.assertEqual(status, 404)
        self.assertEqual(body, {'message': 'Species not found'})

        status, body = self.get(self.serve(two_study_dataset()), '/qtl/gene_summary/Human/IGK')
        self.assertEqual(status, 400)
        # this route names the locus in its request rather than sweeping loci, so it can
        # refuse what /qtl_summary/usage_summary cannot: that lists IGK and then says
        # nothing about it
        self.assertEqual(body['message'], TWO_PROJECT_REFUSAL)

    def test_the_counting_note_travels_with_the_numbers(self):
        """The one thing a reader must not infer from the rows is said in the response."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/usage_summary/Human')
        self.assertEqual(status, 200)
        # asserted verbatim rather than by keyword: this sentence explains why segment
        # totals need not sum to the locus total, and dropping it would leave the two
        # numbers appearing to disagree with nothing to reconcile them
        self.assertEqual(body['counting'], 'distinct variants; a variant significant for several ASCs of one '
                         'segment counts once, and one significant in two segments counts in '
                         'both, so segment totals need not sum to the locus total')


class PairingTests(QtlCase):
    """What a variant does to which partner a gene recombines with."""

    def test_pairing_variants_lists_what_has_a_scan_and_says_when_none_do(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing_variants/Human/IGK?conditional=P(J|D)')
        self.assertEqual(status, 200)
        self.assertEqual(body['scanned'], True)
        self.assertEqual(body['n_variants_scanned'], 1)
        self.assertEqual(body['n_returned'], 1)
        self.assertEqual(body['limit'], 200)
        self.assertEqual(body['conditionals'], ['P(J|D)', 'P(D|J)'])

        # one row per variant, not one per anchor: `anchor_gene` is the anchor that
        # produced its own best p-value, which is the only one a summary line can claim.
        # This variant's gene name was never recorded, so it arrives as null
        self.assertEqual(body['variants'], [
            {'variant': 'chr2_89200111', 'pos': 89200111, 'contig': 'chr2', 'gene': None,
             'feature': 'utr', 'maf': None, 'anchor_gene': 'J4', 'neglog10_p': 5.2,
             'n_significant_anchors': 1, 'n_anchors': 1, 'significant': True}])

    def test_pairing_variants_needs_a_conditional_and_refuses_any_other_spelling(self):
        """There is no default: the two scans answer different questions over one variant."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing_variants/Human/IGK')
        self.assertEqual(status, 400)
        self.assertEqual(body, {'message': 'conditional must be one of P(J|D), P(D|J)'})

        status, body = self.get(client, '/qtl/pairing_variants/Human/IGK?conditional=P(J/D)')
        self.assertEqual(status, 400)
        self.assertEqual(body, {'message': 'conditional must be one of P(J|D), P(D|J)'})

    def test_a_locus_with_no_pairing_scan_says_that_rather_than_showing_none(self):
        """Zero scanned and zero significant are different answers."""
        client = self.serve(igl_dataset())

        status, body = self.get(client, '/qtl/pairing_variants/Human/IGL?conditional=P(J|D)')
        self.assertEqual(status, 200)
        # an empty list cannot tell these apart, so the counts travel separately and a
        # light chain that was never scanned reads as "never", not as "found nothing"
        self.assertEqual(body['scanned'], False)
        self.assertEqual(body['n_variants_scanned'], 0)
        self.assertEqual(body['variants'], [])

    def test_the_limit_is_echoed_and_never_grows_past_its_cap(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing_variants/Human/IGK'
                                '?conditional=P(J|D)&limit=5000')
        self.assertEqual(status, 200)
        # the cap is applied before aggregation rather than after a row cap, so a request
        # for more rows than exist still reports the honest number that were scanned
        self.assertEqual(body['limit'], 1000)
        self.assertEqual(body['n_variants_scanned'], 1)

    def test_pairing_cells_are_the_partner_distribution_per_genotype_class(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(J|D)')
        self.assertEqual(status, 200)

        # the anchor is whichever side the conditional conditions on, and the partners are
        # the other side. Two D genes were paired with J4 and one pair of them only with
        # J6, so both sides appear - keyed by the stored names, which are the join keys to
        # the ASC table rather than display names
        self.assertEqual(body['anchor_side'], 'J')
        self.assertEqual(body['anchors'], ['J4', 'J6'])
        self.assertEqual(body['partners'], ['IGHD5-12', 'IGHD7-26'])

        # five subjects in class 0 and four in class 2; class 1 has no calls at all, so it
        # is stated as zero rather than omitted - a reader cannot otherwise tell an empty
        # class from one that was never looked for
        self.assertEqual(body['genotypes'], [{'genotype': 0, 'n': 5}, {'genotype': 1, 'n': 0},
                         {'genotype': 2, 'n': 4}])

    def test_a_subject_with_no_call_is_counted_rather_than_hidden(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(J|D)')
        self.assertEqual(status, 200)

        # every row below says what it dropped: an enrichment row for a subject this
        # variant was not called in is not in any box, and without this count those rows
        # would read as a smaller cohort rather than as missing genotypes. Three of the
        # run's fifteen rows belong to subjects with no call here
        self.assertEqual(body['subjects'], {'genotyped': 9, 'enrichment_rows_without_genotype': 3})

    def test_the_boxes_are_five_number_summaries_not_means_only(self):
        """Quartiles by numpy's type-7 interpolation, which is what the manuscript used."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(J|D)')
        self.assertEqual(status, 200)

        # cells are one (anchor, partner, genotype) triple each. Every value here is a
        # dyadic fraction, so means and quartiles land exactly on representable numbers
        # and no tolerance argument is needed - which is what makes these assertions exact
        expected = {
            ('J4', 'IGHD5-12', 0): {'n': 5, 'min': 0.0, 'q1': 0.125, 'median': 0.25,
                                    'q3': 0.375, 'max': 0.5, 'mean': 0.25},
            ('J4', 'IGHD5-12', 2): {'n': 3, 'min': 0.625, 'q1': 0.6875, 'median': 0.75,
                                    'q3': 0.8125, 'max': 0.875, 'mean': 0.75},
            ('J6', 'IGHD7-26', 0): {'n': 3, 'min': 0.25, 'q1': 0.375, 'median': 0.5,
                                    'q3': 0.625, 'max': 0.75, 'mean': 0.5},
        }
        cells = {(c['anchor'], c['partner'], c['genotype']): c['box'] for c in body['cells']}

        self.assertEqual(len(cells), len(expected))
        for key, box in expected.items():
            self.assertIn(key, cells)
            self.assertEqual(cells[key], box)

    def test_p_d_given_j_is_a_different_question_over_the_same_subjects(self):
        """The conditional is a filter over the whole response, not a label on it."""
        client = self.serve(igk_dataset())

        status, other = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(J|D)')
        self.assertEqual(status, 200)

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(D|J)')
        self.assertEqual(status, 200)

        # conditioning the other way round swaps anchor and partner, so the panels below
        # carry each other's numbers under different keys. That equality is what shows the
        # two conditionals are not pooled: pooling would have produced one set of boxes
        self.assertEqual(body['anchor_side'], 'D')
        self.assertEqual(body['anchors'], ['IGHD5-12', 'IGHD7-26'])
        self.assertEqual(body['partners'], ['J4', 'J6'])
        self.assertEqual(body['partner_marginal'], other['anchor_marginal'])

    def test_a_conditional_swaps_cells_not_just_labels(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(D|J)')
        self.assertEqual(status, 200)

        # the same triple of (gene pair, genotype), but now the values are P(D|J) instead
        # of P(J|D), and class 2's box has three entries because one subject's value was
        # never published for this conditional - the cell is dropped rather than zeroed
        cells = {(c['anchor'], c['partner'], c['genotype']): c['box'] for c in body['cells']}
        self.assertEqual(len(cells), 3)
        # five class-0 subjects published a P(D|J): .375, .5, .625, .75, .875 - mean .625,
        # which is the complement of what their P(J|D) boxes said
        self.assertEqual(cells[('IGHD5-12', 'J4', 0)], {
            'n': 5, 'min': 0.375, 'q1': 0.5, 'median': 0.625, 'q3': 0.75, 'max': 0.875,
            'mean': 0.625})
        self.assertEqual(cells[('IGHD5-12', 'J4', 2)], {
            'n': 4, 'min': 0.125, 'q1': 0.21875, 'median': 0.3125, 'q3': 0.40625,
            'max': 0.5, 'mean': 0.3125})
        self.assertEqual(cells[('IGHD7-26', 'J6', 0)], {
            'n': 3, 'min': 0.375, 'q1': 0.4375, 'median': 0.5, 'q3': 0.5625, 'max': 0.625,
            'mean': 0.5})

    def test_a_cell_without_an_anchor_side_value_is_absent_not_zero(self):
        """S8 published no P(J|D) for IGHD5-12/J4, so class 2 holds three values."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(J|D)')
        self.assertEqual(status, 200)

        cells = {(c['anchor'], c['partner'], c['genotype']): c['box'] for c in body['cells']}
        # class 2 has four subjects, but only three of them published a P(J|D) value: the
        # fourth is missing from this cell's n rather than counted as zero or imputed
        self.assertEqual(cells[('J4', 'IGHD5-12', 2)]['n'], 3)

    def test_marks_carry_the_pipelines_own_stars_not_a_rederivation(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(J|D)')
        self.assertEqual(status, 200)

        # a star belongs to the pair rather than to one of its genotype boxes, and both
        # flags travel as published: `marked` and `marked_strict` disagree in this fixture
        # on purpose, so re-deriving either would produce a different answer from the run
        self.assertEqual(body['marks'], [{
            'anchor': 'J4',
            'partner': 'IGHD5-12',
            'marked': True,
            'marked_strict': False,
            'p_value': 0.03,
            'delta_mean': None,
            'beta': 0.4,
            'n_low': 5,
            'n_high': 4,
            'omnibus_significant': True,
        }])

    def test_omnibus_is_keyed_by_the_anchor_side(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(J|D)')
        self.assertEqual(status, 200)

        # under P(J|D) the omnibus line is keyed by the J gene; a cell's star sits under
        # it, so the panel can say which test earned it without recomputing anything
        self.assertEqual(list(body['omnibus']), ['J4'])
        self.assertAlmostEqual(body['omnibus']['J4']['p_value'], 10 ** -5.2)
        # pillai is a statistic on its own scale, not a p-value: the run's row carries it
        # and this view publishes what the scan produced rather than restating it as `p`
        self.assertEqual({key: body['omnibus']['J4'][key] for key in ('n', 'pillai', 'f_stat',
                                                                      'neglog10_p', 'min_genotype_group',
                                                                      'significant')},
                         {'n': 9, 'pillai': -0.4, 'f_stat': 11.3, 'neglog10_p': 5.2,
                          'min_genotype_group': None, 'significant': True})

    def test_the_usage_scan_is_passed_through_beside_the_pairing(self):
        """Whether a variant changes how much a gene is used, against who it pairs with."""
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(J|D)')
        self.assertEqual(status, 200)

        # keyed by the stored ASC name - the same key `anchors` and `partners` use, so no
        # name has to be rebuilt to line the two scans up. D8 is in the segments map too,
        # because the map says what the run contains rather than what this variant hit
        # `beta` is the association's own direction as published; J6 was scanned but not
        # significant, and the run stored it either way - a null here would mean the scan
        # never produced a beta, which is not what happened
        self.assertEqual(body['usage'], {
            'J6': {'beta': 0.3, 'p_value': 1e-3, 'neglog10_p': 3.0, 'significant': False,
                   'n': 9, 'min_genotype_group': None}})
        self.assertEqual(body['segments'], {'V1-13/1D-13': 'V', 'V3-20': 'V', 'J4': 'J', 'J6': 'J',
                                            'D8': 'D'})

    def test_the_pairing_panel_carries_the_runs_thresholds(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(J|D)')
        self.assertEqual(status, 200)

        # the usage flag above is set against the study-wide corrected threshold, not
        # against 0.05; without the run's own line a cell-level star would stand in for it
        entries = body['thresholds']
        self.assertEqual([t['analysis'] for t in entries], ['usage', 'pairing'])
        self.assertEqual(entries[0], {
            'analysis': 'usage',
            'conditional': None,
            'grouped_by': None,
            # the run's published usage threshold; -log10 of it at full precision, which
            # is exact because 0.01 is 1e-2 (not 1e-5, which is another dataset's)
            'threshold': 0.01,
            'neglog10_threshold': 2.0,
            'n_subjects': 9,
            'n_variants': 6,
            'n_independent': 5,
            'n_asc': 4,
            # published upstream and dropped here: the payload says what it holds rather
            # than promising fields the view has never carried
            'n_significant_variants': 3,
        })

    def test_checking_the_conditional_happens_before_looking_up_the_variant(self):
        """A request with two wrong things is diagnosed once, in a stated order."""
        client = self.serve(igk_dataset())

        # no conditional and no genotype for this variant: the request is unanswerable
        # either way, so the response names the malformed parameter rather than inventing
        # an absence of pairing data for a variant it never looked up
        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89120567')
        self.assertEqual(status, 400)
        self.assertEqual(body, {'message': 'conditional must be one of P(J|D), P(D|J)'})

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89120567?conditional=P(J|D)')
        self.assertEqual(status, 404)
        # a subject with no call is not a fourth class; it is absent from every box, and
        # saying so beats drawing an empty one
        self.assertEqual(body, {'message': 'chr2_89120567 has no genotypes, so it has no pairing'})

    def test_a_locus_with_no_pairing_data_is_refused_per_locus(self):
        """Pairing is per database - the enrichment table holds whatever the run produced."""
        client = self.serve(igl_dataset())

        status, body = self.get(client, '/qtl/pairing/Human/IGL/chr22_23010893?conditional=P(J|D)')
        self.assertEqual(status, 404)
        # a variant with genotypes but no pairing rows behind it is the run's own state,
        # not a broken request, and naming the locus says which of the two it was
        self.assertEqual(body, {'message': 'IGL holds no pairing data'})

    def test_unknown_variant_and_species_boundaries(self):
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_nosuchgene?conditional=P(J|D)')
        self.assertEqual(status, 404)
        self.assertEqual(body, {'message': 'No such variant: chr2_nosuchgene'})

        status, body = self.get(client, '/qtl/pairing/Martian/IGK/chr2_89200111?conditional=P(J|D)')
        self.assertEqual(status, 404)
        self.assertEqual(body, {'message': 'Species not found'})

    def test_two_studies_at_one_locus_are_refused_before_anything_else(self):
        client = self.serve(two_study_dataset())

        # named a conditional and a variant that both studies hold: the dataset cannot be
        # chosen for them, so every later question is moot until it is resolved
        status, body = self.get(client, '/qtl/pairing/Human/IGK/chr2_89200111?conditional=P(J|D)')
        self.assertEqual(status, 400)
        self.assertEqual(body['message'], TWO_PROJECT_REFUSAL)


# The neighbourhood a variant sits in, and the rsID the map has for it. This notes RegionTests
# and DbsnpMapTests together rather than being attached to either, because both read files that
# live outside the repository: the BED release beside the databases, and the dbSNP table for
# `igh`. So each test points `QTL_ANNOTATION_PATH` / `QTL_DBSNP_PATH` at a temporary directory it
# writes itself, and every expected number below was derived by hand from those fixture rows
# rather than read back out of a response - which is what lets the tests say something about the
# frame rather than about whichever bytes happened to be on disk.
#
# The BED frame is the one thing worth deriving twice. A release file stores 0-based half-open
# intervals, `qtl_variant.pos` is 1-based inclusive, and the module converts between them by
# taking `[start + 1, end]`. The fixture rows therefore begin at a raw coordinate whose converted
# value is not one of them (`88869999` becomes `88870000`), so a reader that assumed either frame
# untouched would see different coordinates - and the assertions compare against those derived
# values, not against whatever the code emitted.
#
# Two boundaries matter more than the rest and are pinned explicitly rather than left to
# implication: an unconfigured annotation directory is an empty track, never a 500; and a missing
# dbSNP map is `dbsnp: null`, distinct from a configured map that has no entry for this variant.
# The first is what makes the panel loadable on a fresh deployment, the second is what stops "not
# in dbSNP" and "no dbSNP here" being reported the same way.
#
# `region._cache` and `dbsnp._cache` are module caches keyed on file path and mtime, so each test
# gets its own directory and clears them; a stale key would answer one release's question from
# another's file.


class AnnotationFixture(QtlCase):
    """A temporary annotation release, written fresh per test."""

    RELEASE = 'immune_receptor_genomics release 241101'

    # One file per feature class the views draw. The chr22 row and the space-separated row
    # are here to be parsed past, never to appear: see test_a_row_on_another_contig_is_never_drawn
    # and test_a_row_that_is_not_a_feature_is_skipped.
    BEDS = {
        'gene': (
            '# IGK gene boundaries\n',
            'track name=igk_genes description="IGK V/D/J genes"\n',
            # raw start 88869999: converted, this row begins at 88870000, so its first base
            # is one no half-open reading would have included
            'chr2\t88869999\t88880000\tIGKV1-13\n',
            'chr2\t89000000\t89100000\tIGKJ4\n',
            'chr2\t89100000\t89150000\tIGKJ6\n',
            # light chains share the directory; a chr2 variant must never see this row
            'chr22\t88870000\t88880000\tIGLV9-49\n',
            '# below is space-separated instead of tab-separated, so it has one field\n',
            'chr2   88900000   89100000    IGKV3-20\n',
        ),
        'exon_1': (
            '# leader part 1 of each V gene\n',
            'chr2\t88865000\t88870000\tIGKV1-13\n',
        ),
        'region': (
            '# V gene bodies\n',
            'chr2\t88870500\t88874500\tIGKV1-13\n',
        ),
        'utr': (
            '# UTRs\n',
            'chr2\t88872500\t88874000\tIGKV1-13\n',
            'chr2\t89005000\t89015000\tIGKJ4\n',
        ),
        'heptamer': (
            '# recombination signals\n',
            'chr2\t88876000\t88877000\tIGKV1-13\n',
        ),
    }

    def setUp(self):
        super().setUp()
        # keyed on path, so a cleared cache cannot hand one release's rows to another test
        region._cache.clear()

    def annotate(self, files=None, release=None):
        """Writes the fixture BEDs into a new directory and points the config at it.

        `release` is the RELEASE.txt line; without it the directory exists but says nothing
        about which release it is - a different answer to "where did these features come
        from" than the former, and one that must not be conflated with availability.
        """
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)

        for name, lines in (self.BEDS if files is None else files).items():
            path = os.path.join(directory.name, '%s.bed' % name)
            with open(path, 'w') as handle:
                handle.writelines(lines)

        if release is not None:
            with open(os.path.join(directory.name, 'RELEASE.txt'), 'w') as handle:
                handle.write(release + '\n')

        patcher = patch.dict(region.app.config, {'QTL_ANNOTATION_PATH': directory.name})
        patcher.start()
        self.addCleanup(patcher.stop)
        return directory.name


class RegionTests(AnnotationFixture):
    """One view: the genes, elements and tested variants around a variant."""

    def region(self, client, variant, **query):
        """GETs /qtl/region for `variant`, with any query string appended."""
        path = '/qtl/region/Human/IGK/%s' % variant
        if query:
            path += '?' + '&'.join('%s=%s' % (key, value) for key, value in query.items())
        return self.get(client, path)

    def test_the_default_window_is_centred_on_the_variant(self):
        """20 kb either side of the variant, with the release named beside it."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        status, body = self.region(client, 'chr2_88872893')

        # `start` is pos - window // 2, so 88872893 - 10000
        self.assertEqual(status, 200)
        self.assertEqual(body['window'], {
            'start': 88862893, 'end': 88882893, 'size': 20000, 'centre': 88872893})
        self.assertEqual(body['contig'], 'chr2')
        # the release says itself rather than its mount point: the directory is called
        # `annotation` while these files are release 241101
        self.assertEqual(body['annotation'], {'available': True, 'source': self.RELEASE})

    def test_a_bed_row_is_reported_in_the_frame_the_database_already_used(self):
        """`start + 1`, not the raw start - and `end`, which needs no shift."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        # IGKJ4's row is at a raw 89000000-89100000 and the variant's window reaches it, so
        # both converted ends are asserted here. A reader that left BED coordinates as they
        # were would see 89000000 instead, one base off at each end of a 100 kb gene.
        status, body = self.region(client, 'chr2_89000123')

        self.assertEqual(status, 200)
        self.assertEqual(body['window']['start'], 88990123)
        self.assertEqual(body['genes'], [{'name': 'IGKJ4', 'start': 89000001, 'end': 89100000,
                                         'feature': 'gene', 'kind': 'gene'}])

    def test_every_element_in_the_window_is_drawn_once(self):
        """Genes and elements are separate lists, sorted by position rather than by file."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        status, body = self.region(client, 'chr2_88872893')

        # five rows fall inside 88862893-88882893. They are read file by file in an order
        # that is not coordinate order - utr (88872501) comes before exon_1 (88865001), and
        # region (88870501) lands between them - so this sequence can only be a sort.
        self.assertEqual(status, 200)
        self.assertEqual([(feature['kind'], feature['feature'], feature['start'], feature['end'])
                         for feature in body['features']],
                         [('l_part1', 'leader', 88865001, 88870000),
                         ('region', 'coding', 88870501, 88874500),
                         ('utr', 'utr', 88872501, 88874000),
                         ('heptamer', 'rss', 88876001, 88877000)])
        self.assertEqual(body['genes'], [{'name': 'IGKV1-13', 'start': 88870000, 'end': 88880000,
                                         'feature': 'gene', 'kind': 'gene'}])

    def test_a_row_on_another_contig_is_never_drawn(self):
        """The light-chain row is in the same release; a chr2 variant cannot see it."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        for variant in ('chr2_88872893', 'chr2_89000123'):
            status, body = self.region(client, variant)
            names = ([gene['name'] for gene in body['genes']] +
                     [feature['name'] for feature in body['features']])
            self.assertEqual(status, 200, variant)
            self.assertNotIn('IGLV9-49', names)

    def test_a_variant_outside_the_annotation_gets_no_track(self):
        """An empty track is an absence of features here, not a failure to load them."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        # 89200111 sits past IGKJ6 (ends 89150000), so nothing in the release reaches it
        status, body = self.region(client, 'chr2_89200111')

        self.assertEqual(status, 200)
        self.assertEqual(body['genes'], [])
        self.assertEqual(body['features'], [])
        self.assertEqual(body['annotation']['available'], True)

    def test_a_row_that_is_not_a_feature_is_skipped(self):
        """A space-separated row has one field, so the parse sees a comment-like line."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        # 89000123's window reaches IGKJ4 but not IGKJ6, and the mis-separated row covers
        # exactly that stretch. A parse on any whitespace would have found four fields in it
        # and drawn a second gene, IGKV3-20, alongside the one the tab-separated row gives;
        # `split('\t')` is what keeps those two files apart
        status, body = self.region(client, 'chr2_89000123')

        self.assertEqual(status, 200)
        self.assertEqual([g['name'] for g in body['genes']], ['IGKJ4'])
        self.assertEqual([(f['kind'], f['start']) for f in body['features']], [('utr', 89005001)])

    def test_windows_are_clamped_rather_than_refused(self):
        """A stray drag cannot produce a window that holds no context."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        # 1 bp centred, so the floor applies - and heptamer (88876001) then falls outside
        # it, which separates "clamped to a minimum" from "returned as asked"
        status, body = self.region(client, 'chr2_88872893', window='1')

        self.assertEqual(status, 200)
        self.assertEqual(body['window']['size'], region.MIN_WINDOW)
        self.assertEqual(body['window']['start'], 88872793)
        # coding (88870501-88874500) and utr (88872501-88874000) both straddle the window's
        # edges, so both are in it; heptamer starts at 88876001, past this 200 bp of sequence
        self.assertEqual([feature['kind'] for feature in body['features']], ['region', 'utr'])

        # a window larger than the contig is the ceiling, not an error: three genes fit
        status, body = self.region(client, 'chr2_88872893', window='100000000')

        self.assertEqual(status, 200)
        self.assertEqual(body['window']['size'], region.MAX_WINDOW)
        # pos - ceiling // 2 = 88872893 - 1000000
        self.assertEqual(body['window']['start'], 87872893)
        self.assertEqual([g['name'] for g in body['genes']], ['IGKV1-13', 'IGKJ4', 'IGKJ6'])

    def test_an_explicit_range_is_not_recentred_on_the_variant(self):
        """Dragging a range keeps the user's interval even when it misses the variant."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        # 20 kb asked for, and drawn as asked: re-centring on the variant would have put
        # the start at 88862893 rather than here. The centre still says where the variant
        # itself is, which is not where either end of what was requested lands
        status, body = self.region(client, 'chr2_88872893', start='88865000', end='88885000')

        self.assertEqual(status, 200)
        self.assertEqual(body['window'], {'start': 88865000, 'end': 88885000, 'size': 20000,
                                          'centre': 88872893})
        # the stretch is what was asked for and nothing else: IGKV1-13's gene spans it from its
        # first base, while IGKJ4 (from 89000001) does not reach back into it
        self.assertEqual([g['name'] for g in body['genes']], ['IGKV1-13'])
        self.assertEqual([(f['kind'], f['start'], f['end']) for f in body['features']],
                         [('l_part1', 88865001, 88870000), ('region', 88870501, 88874500),
                          ('utr', 88872501, 88874000), ('heptamer', 88876001, 88877000)])
        # the drawn stretch is centred on the variant for once, so it holds exactly that
        # variant - every other tested one in this database starts past 89000000
        self.assertEqual([(v['variant'], v['selected']) for v in body['variants']],
                         [('chr2_88872893', True)])

    def test_an_explicit_range_is_clamped_at_the_top(self):
        """A drag that runs off the contig is an ordinary gesture, and shares the ceiling."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        status, body = self.region(client, 'chr2_88872893', start='1', end='50000000')

        # `end` is capped at start + MAX_WINDOW rather than rejected, so the size is exactly
        # that cap even though the request asked for 50 Mb
        self.assertEqual(status, 200)
        self.assertEqual(body['window']['size'], region.MAX_WINDOW)
        self.assertEqual([g['name'] for g in body['genes']], [])

    def test_a_range_smaller_than_the_floor_is_widened_to_it(self):
        """The floor is a width, not a rejection: one base of sequence still loads."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        status, body = self.region(client, 'chr2_88872893', start='-5', end='10')

        # `start` is floored at 1 and the span, not the requested range, decides the width
        self.assertEqual(status, 200)
        self.assertEqual(body['window'], {'start': 1, 'end': region.MIN_WINDOW + 1,
                         'size': region.MIN_WINDOW, 'centre': 88872893})

    def test_a_reversed_range_is_refused(self):
        """Unlike the ceiling above: this one has no sensible reading."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        status, body = self.region(client, 'chr2_88872893', start='88880000', end='88870000')

        self.assertEqual(status, 400)
        self.assertEqual(body['message'], 'end must be greater than start')

    def test_bounds_that_are_not_whole_numbers_are_refused(self):
        """One message for all three, because they are one parse failure."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        for path in ('/qtl/region/Human/IGK/chr2_88872893?window=wide',
                     '/qtl/region/Human/IGK/chr2_88872893?start=x&end=y'):
            status, body = self.get(client, path)
            self.assertEqual(status, 400, path)
            self.assertEqual(body['message'], 'window, start and end must be whole numbers')

    def test_a_missing_annotation_is_an_empty_track_not_an_error(self):
        """A fresh deployment has no release yet, so the panel has to load anyway."""
        client = self.serve(igk_dataset())

        # nothing configured here, and the default location does not exist either: reading
        # it would raise rather than report an absence
        status, body = self.region(client, 'chr2_88872893')

        self.assertEqual(status, 200)
        self.assertEqual(body['genes'], [])
        self.assertEqual(body['features'], [])
        self.assertEqual(body['annotation'], {'available': False, 'source': None})
        # the variants come from the database, not from the release beside it
        self.assertEqual([v['variant'] for v in body['variants']], ['chr2_88872893'])

    def test_a_partially_written_release_only_draws_what_exists(self):
        """A directory with one BED file is a broken install, not an intergenic call."""
        self.annotate(files={'gene': AnnotationFixture.BEDS['gene']}, release=None)
        client = self.serve(igk_dataset())

        # every other file in the fixture is absent, so only `gene` and its chr2 row can be
        # drawn - and a release with no RELEASE.txt cannot say which one it is
        status, body = self.region(client, 'chr2_88872893')

        self.assertEqual(status, 200)
        self.assertEqual(body['genes'], [{'name': 'IGKV1-13', 'start': 88870000, 'end': 88880000,
                                         'feature': 'gene', 'kind': 'gene'}])
        self.assertEqual(body['features'], [])
        self.assertEqual(body['annotation'], {'available': True, 'source': None})

    def test_the_neighbour_track_lists_every_variant_in_the_window(self):
        """One row per variant in the range, at its strongest signal, sorted by position."""
        client = self.serve(cap_dataset())

        # positions step by 10 bp from 8900000, so a 200 bp range starting there holds every
        # variant from index 0 to index 20 inclusive - 21 marks, the centred one of them. The
        # requested stretch is explicit rather than a `window`, which would have to be centred
        # on a variant and so cannot reach an interval that ends short of it
        status, body = self.region(client, 'chr2_8900010', start='8900000', end='8900200')

        expected = sorted(('chr2_89%05d' % i for i in range(21)),
                          key=lambda name: int(name.split('_')[-1]))
        self.assertEqual(status, 200)
        self.assertEqual([v['variant'] for v in body['variants']], expected)
        # exactly one mark is this variant: the track draws neighbours, not a repeat of it
        self.assertEqual(sum(1 for v in body['variants'] if v['selected']), 1)
        # each carries its own association, so max() over one row is that row's value; the name
        # beside it says which mark a position belongs to, since positions are spaced by ten
        self.assertEqual([(v['variant'], v['pos'], v['neglog10_p'], v['significant'])
                          for v in body['variants']],
                         [('chr2_89%05d' % i, 8900000 + i * 10, round(3.0 + i * 0.01, 2), bool(i < 5))
                          for i in range(21)])

    def test_an_asc_filter_narrows_the_track_to_one_scan(self):
        """With `asc` the marks are that ASC's signal; without it, whichever is strongest."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        status, body = self.region(client, 'chr2_88872893', asc='J4')

        # J4 scores this variant at 4.8 while V1-13/1D-13 scores it at 7.0, so the filter has
        # to have narrowed to the scan it named rather than taken a maximum again
        self.assertEqual(status, 200)
        self.assertEqual(body['asc'], 'J4')
        self.assertEqual([(v['variant'], v['neglog10_p'], v['asc']) for v in body['variants']],
                         [('chr2_88872893', 4.8, 'J4')])

        status, body = self.region(client, 'chr2_88872893', asc='D8')

        # an ASC the scan never tested is an empty track, echoed back as named
        self.assertEqual(status, 200)
        self.assertEqual(body['asc'], 'D8')
        self.assertEqual(body['variants'], [])

    def test_a_variant_with_no_position_has_no_neighbourhood(self):
        """Position comes from the database; without it there is nothing to centre on."""
        client = self.serve(positionless_dataset())

        # this fixture is filed under IGKC, so the guard has to be satisfied first: asking
        # for it at IGK would be refused before the position was ever read
        status, body = self.get(client, '/qtl/region/Human/IGKC/chr2_unknowable')

        self.assertEqual(status, 404)
        self.assertEqual(body['message'],
                         'chr2_unknowable has no position, so it has no neighbourhood')

    def test_unknown_species_locus_or_variant_are_refused(self):
        """The three lookups this route performs, each said in its own words."""
        client = self.serve(igk_dataset())

        for path, message in (('/qtl/region/Mouse/IGK/chr2_88872893', 'Species not found'),
                              ('/qtl/region/Human/NOPE/chr2_88872893', 'Locus not found'),
                              ('/qtl/region/Human/IGK/chr2_not_here', 'No such variant: chr2_not_here')):
            status, body = self.get(client, path)
            self.assertEqual(status, 404, path)
            self.assertEqual(body['message'], message)

    def test_a_database_holding_two_studies_is_refused_with_or_without_project(self):
        """No view can serve one of two runs per-study yet, so `?project=` cannot rescue it."""
        client = self.serve(two_study_dataset())

        status, body = self.region(client, 'chr2_88872893')

        self.assertEqual(status, 400)
        self.assertEqual(body['message'], TWO_PROJECT_REFUSAL)

        # the same gap `QtlCase.not_served` documents: narrowing skips the guard, so the view
        # asks for a session it was refused one. It must not answer from whichever study sorted first
        self.not_served(client, '/qtl/region/Human/IGK/chr2_88872893?project=P3')

    def test_the_thresholds_are_echoed_back_unedited(self):
        """The panel draws a line from the run's threshold; it does not recompute one."""
        self.annotate(release=self.RELEASE)
        client = self.serve(igk_dataset())

        status, body = self.region(client, 'chr2_88872893')

        # -log10(0.01) is exactly 2.0, so this needs no tolerance. Every row the run holds for
        # this session comes back, pairing included: dropping one here would be a decision the
        # endpoint does not make and this test would silently endorse it
        self.assertEqual(status, 200)
        self.assertEqual(body['thresholds'], [{'analysis': 'usage', 'conditional': None,
                                               'grouped_by': None, 'threshold': 0.01,
                                               'neglog10_threshold': 2.0, 'n_subjects': 9,
                                               'n_variants': 6, 'n_independent': 5, 'n_asc': 4,
                                               'n_significant_variants': 3},
                                              {'analysis': 'pairing', 'conditional': 'P(J|D)',
                                               'grouped_by': 'D', 'threshold': 1e-08,
                                               'neglog10_threshold': 8.0, 'n_subjects': 9,
                                               'n_variants': 6, 'n_independent': 5, 'n_asc': 4,
                                               'n_significant_variants': 2}])


class DbsnpMapTests(AnnotationFixture):
    """The dbSNP table a variant's own contig can be converted against."""

    # rows are (grch38_contig, grch38_pos, igh_pos, rsid), stored 0-based on both
    # coordinate columns - which is why the emitted `grch38` position below is one past them
    ROWS = (('13', '153246394', '963055', 'rs123456'),
            ('13', '153246400', '963055', 'rs789012'))

    def map_dir(self, rows=ROWS, release=None):
        """A dbSNP release directory: the gzipped table, and optionally its version."""
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)

        with gzip.open(os.path.join(directory.name, dbsnp.FILENAME), 'wt') as handle:
            handle.write('\t'.join(('GRCh38', 'GRCh38_pos', 'igh_pos', 'db_SNP_id')) + '\n')
            for contig, gpos, ipos, rsid in rows:
                handle.write('\t'.join((contig, gpos, ipos, rsid)) + '\n')

        if release is not None:
            with open(os.path.join(directory.name, 'RELEASE.txt'), 'w') as handle:
                handle.write(release + '\n')

        patcher = patch.dict(dbsnp.app.config, {'QTL_DBSNP_PATH': directory.name})
        patcher.start()
        self.addCleanup(patcher.stop)
        return directory.name

    def test_a_mapped_variant_carries_the_conversion_it_was_given(self):
        """`igh_pos + 1` is the key; the GRCh38 position travels back out converted too."""
        self.map_dir(release='dbSNP build 155')
        client = self.serve(igh_dataset())

        # the variant is stored at 963056 and these rows carry igh_pos 963055: one entry
        # each side of that conversion has to be right, and both ids share it because the
        # table lists two rsIDs against the same locus position
        status, body = self.get(client, '/qtl/variant/Human/IGH/igh_963055')

        self.assertEqual(status, 200)
        self.assertEqual(body['dbsnp'], {
            'mapped': True, 'applies': True, 'rsids': ['rs123456', 'rs789012'],
            'grch38': {'contig': '13', 'pos': 153246395}, 'source': 'dbSNP build 155'})

    def test_a_contig_the_map_cannot_convert_says_so(self):
        """IGK is already on chromosome coordinates, so this file has nothing to add."""
        self.map_dir(release='dbSNP build 155')
        client = self.serve(igk_dataset())

        status, body = self.get(client, '/qtl/variant/Human/IGK/chr2_88872893')

        # `applies` False rather than an empty result: no entry for this variant and no
        # mapping at all are two statements, and only one of them is about identifiers
        self.assertEqual(status, 200)
        self.assertEqual(body['dbsnp'], {'mapped': False, 'applies': False, 'rsids': [],
                                         'grch38': None, 'source': 'dbSNP build 155'})

    def test_an_unconfigured_map_is_null_not_an_empty_one(self):
        """No rsID is shown for a locus this deployment never mapped."""
        client = self.serve(igh_dataset())

        status, body = self.get(client, '/qtl/variant/Human/IGH/igh_963055')

        self.assertEqual(status, 200)
        self.assertIsNone(body['dbsnp'])
        self.assertFalse(dbsnp.available())

    def test_a_map_without_a_release_does_not_invent_one(self):
        """The table can load while its version cannot be read."""
        self.map_dir()
        client = self.serve(igh_dataset())

        status, body = self.get(client, '/qtl/variant/Human/IGH/igh_963055')

        # identifiers arrive even though nothing says which build they came from
        self.assertEqual(status, 200)
        self.assertEqual(body['dbsnp'], {'mapped': True, 'applies': True,
                                         'rsids': ['rs123456', 'rs789012'],
                                         'grch38': {'contig': '13', 'pos': 153246395},
                                         'source': None})

    def test_a_table_missing_its_header_is_refused_rather_than_silently_empty(self):
        """A renamed column would map every variant to nothing and look like data."""
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        path = os.path.join(directory.name, dbsnp.FILENAME)

        with gzip.open(path, 'wt') as handle:
            handle.write('GRCh38\tigh_pos\tdb_SNP_id\n' +
                         '\t'.join(('13', '963055', 'rs123456')) + '\n')

        patcher = patch.dict(dbsnp.app.config, {'QTL_DBSNP_PATH': directory.name})
        patcher.start()
        self.addCleanup(patcher.stop)

        # GRCh38_pos is the column missing here, so the header check fires before any row
        with self.assertRaises(ValueError):
            dbsnp._load()

    def test_a_second_lookup_hands_back_the_same_cached_entry(self):
        """The cache is not copied per request, so a caller must not write to what it gets."""
        self.map_dir()

        first = dbsnp.lookup(dbsnp.CONTIG, 963056)
        second = dbsnp.lookup(dbsnp.CONTIG, 963056)

        self.assertEqual(first['rsids'], ['rs123456', 'rs789012'])
        # read back from the same dict entry rather than a fresh copy: appending to this
        # list would grow the cache for every request that asked, so views treat it as read
        self.assertIs(second['rsids'], first['rsids'])

    def test_a_posless_variant_is_not_asked_about_the_map(self):
        """`pos is None` and a contig this file never converts are the same refusal."""
        self.map_dir(release='dbSNP build 155')

        result = dbsnp.lookup('igh', None)

        self.assertEqual(result, {'mapped': False, 'applies': False, 'rsids': [],
                         'grch38': None, 'source': 'dbSNP build 155'})
