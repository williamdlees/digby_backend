"""Startup, read-back, commit and failure behaviour on throwaway databases (issue #42).

Ticket 15 of the python-314-regression-buildout. [The plan](../../docs/python-3.14-migration.md),
Phase 3 step 1, is "use a temporary SQLAlchemy 1.4 transition on Python 3.9 to expose deprecated
query/execution APIs and validate adapted transaction behavior", and Phase 3 closes it with the
warning that application startup can update older schemas - so keeping an old environment is not
rollback protection if the new runtime changes database contents incompatibly.

Every database below is a SQLite *file* under a per-test temporary directory, driven through the code
paths production uses rather than through in-memory engines:

    db/vdjbase_db.py::ContentProvider -- opens one long-lived connection per database with
        `sqlite:///path?check_same_thread=false`, hands out a session bound to it, and closes the
        connection and engine on shutdown. None of that exists in memory.
    db/vdjbase_db.py::study_data_db_init -- startup walks a tree of those databases, reads each one's
        `details.created_on`, and top-ups older schemas by adding columns to `sample` and `allele`.
        That is schema-changing DDL against files production has already populated, which is exactly
        the case the plan names.
    api/qtl/qtl.py::_describe -- the catalogue asks each database about itself for its locus, projects
        and published links, so every value a listing shows came out of a read on one of these files.

Each test's directory is removed afterwards, so nothing survives a run and no production database is
opened. Files are also what make "a commit from another session is visible" and "a rolled-back insert
is not" meaningful assertions rather than recollections.

Where behaviour depends on the SQLAlchemy version in use, the assertion names a family both versions
raise (`ResourceClosedError` for a connection that has been closed, `OperationalError` for a path that
cannot be opened) instead of an exact class: this suite runs against the frozen 1.3 reference and
against the 1.4 transition stack recorded in [docs/sqlalchemy-1.4-transition.md](../sqlalchemy-1.4-transition.md),
so pinning a class only one of them shares would make the green run meaningless in the other. The same
reasoning picked the read shapes below: startup goes through `Details.__table__.select()`, the one
column read 1.3 takes without a list and 1.4 does not deprecate, while the catalogue's raw SQL goes
through `text()` - a bare string reaches `execute()` on both versions today, which is why
AdaptedReadsAreQuietTests runs those choices against 1.4's own review flag as well.

Four tests look at what reaches the database rather than at what comes back, because that is where a
transition actually breaks things:

    CatalogueTests.test_every_statement_reaching_execute_is_a_text_construct -- plain SQL strings still
        run on 1.3 and 1.4, so no assertion about results could ever have caught their removal in 2.0.
        Recording what `execute()` is handed fails the moment a raw string comes back.
    StartupTopUpTests.test_startup_reports_created_on_when_no_other_model_is_registered -- runs startup
        in a fresh interpreter, which reproduces the import order `app.py` has: the AIRR `Sample` model
        is not yet imported when `study_data_db_init` walks the tree, and on 1.4 that silently costs
        every database its creation date (the read raises `InvalidRequestError` about an unresolvable
        `'Sample'` relationship, caught by the `except`, so nothing is wrong-looking). On 1.3 it works.
    StartupTopUpTests.test_the_top_up_sends_text_statements -- same reason as the catalogue one: the
        `ALTER TABLE`s are still plain strings on both versions today.
    AdaptedReadsAreQuietTests.test_startup_and_catalogue_reads_raise_no_deprecation_warnings -- runs
        both adapted paths under 1.4's own review flag, so 1.4 rather than a guess says whether a read
        still uses something that will be dropped. Silence is what the transition asks for; it proves
        nothing about any other call site.

Expected values throughout were derived from what was inserted, not copied out of a response, and each
test names the rule it came from.
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest
import warnings
from datetime import datetime
from unittest.mock import patch

from sqlalchemy import create_engine, inspect, text
from sqlalchemy.exc import OperationalError, ResourceClosedError
from sqlalchemy.orm import sessionmaker
from sqlalchemy.sql.elements import TextClause

from tests.support import load_app

# `load_app()` patches the test configuration and imports app, so it has to run before the application
# modules below (same reason as tests/unit/test_qtl_results.py). The database modules do not need a
# Flask app themselves; this suite follows the established pattern anyway.
backend = load_app()

from api.qtl import qtl  # noqa: E402
from db.qtl_model import Details as QtlDetails, Run as QtlRun  # noqa: E402
from db.vdjbase_airr_model import Sample  # noqa: E402,F401 - registering it resolves Allele's relationship
from db.vdjbase_db import ContentProvider, study_data_db_init  # noqa: E402
from db.vdjbase_model import Allele, Details as VdjbDetails, Gene  # noqa: E402

REPOSITORY_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))


class DisposableDatabaseCase(unittest.TestCase):
    """A temporary directory holding this test's database files."""

    def setUp(self):
        directory = tempfile.mkdtemp(prefix='digby-disposable-')
        self.addCleanup(shutil.rmtree, directory)
        self.directory = directory

    def path_in(self, *parts, name='db.sqlite3'):
        """A path under a directory this test creates, so `ContentProvider` can open it."""

        target = os.path.join(self.directory, *parts)
        os.makedirs(target, exist_ok=True)
        return os.path.join(target, name)

    def database_path(self, *parts):
        """Where a dataset's file lives inside this test's directory, before that tree exists.

        Unlike `path_in` this creates nothing - the point is to name a location and check it later, so
        the test can compare what is in a database with what was written to it.
        """

        return os.path.join(os.path.join(self.directory, *parts), 'db.sqlite3')

    def startup_tree(self, databases=()):
        """Build `{species/locus: tables}` as files and return the tree root.

        Each engine is disposed once its tables exist, so nothing holds a connection open between
        startup runs - and a test that walks the same tree twice has to find the same file again.
        """

        for relative, tables in databases.items():
            path = self.database_path(relative)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            engine = create_engine('sqlite:///' + path)
            for table in tables:
                table.create(engine)
            engine.dispose()
        return self.directory


class RecordingProxy:
    """Delegates to `inner`, recording every SQL statement handed to it.

    Wrapped around a session for the catalogue read and around a connection for the startup top-up -
    both are places where a raw string reaching `execute()` is invisible in the results, so what has
    to be checked is the statement itself.
    """

    def __init__(self, inner):
        self.inner = inner
        self.statements = []

    def execute(self, statement, *args, **kwargs):
        self.statements.append(statement)
        return self.inner.execute(statement, *args, **kwargs)

    def __getattr__(self, name):
        return getattr(self.inner, name)


class _ProviderWithSession:
    """What `api/qtl/qtl.py::_describe` needs from a database provider: nothing but `.session`.

    It reads a database's own file for its locus, projects and published links, and never looks at the
    directory the file sits in - so the key is a filing label here too, not a source of facts. The real
    providers carry `description`, `created` and friends; this stands in only where those are not what
    is under test.
    """

    species = 'Human'

    def __init__(self, database_session, key='qtl'):
        self.session = database_session
        self.key = key


def make_database(path, tables):
    """Create `tables` in a new file database and return the engine with a session over it.

    The engine is returned as well as the session because startup reads through `inspect`, which needs
    it, and because a caller that writes later wants the same file rather than a new connection.
    """

    engine = create_engine('sqlite:///' + path + '?check_same_thread=false', echo=False)
    for table in tables:
        table.create(engine)
    return engine, sessionmaker(bind=engine)()


def startup_schema():
    """The tables `study_data_db_init` reads and top-ups.

    `sample` comes from the AIRR model because that is where production's repertoire databases keep
    it, and `allele` needs its `gene` foreign key target to exist, so both are created together.
    """

    return [VdjbDetails.__table__, Sample.__table__, Gene.__table__, Allele.__table__]


def seed_details_row(path, created_on=None):
    """A `details` row written with plain SQL, as opposed to through the ORM."""

    engine = create_engine('sqlite:///' + path)
    VdjbDetails.__table__.create(engine, checkfirst=True)  # startup_tree may have built it already
    session = sessionmaker(bind=engine)()
    try:
        if created_on is None:
            session.execute(text("insert into details (id, species, locus) values (101, 'Human', 'IGH')"))
        else:
            session.execute(
                text('insert into details (id, species, locus, created_on) values (:i, :sp, :lo, :c)'),
                {'i': 101, 'sp': 'Human', 'lo': 'IGH', 'c': created_on})
        session.commit()
    finally:
        session.close()
        engine.dispose()


class ContentProviderTests(DisposableDatabaseCase):
    """One database's lifecycle: opened at startup, read, written, committed, closed."""

    def test_startup_opens_a_file_and_reads_back_what_another_session_committed(self):
        path = self.path_in('Human', 'IGH')
        seed_details_row(path)

        provider = ContentProvider(path, 'IGH on the 2024 release')
        try:
            rows = [row[0] for row in provider.session.query(VdjbDetails.id).all()]
            self.assertEqual(rows, [101], 'the committed row is the one a fresh open must find')
        finally:
            provider.close()

    def test_a_committed_write_is_visible_and_a_rolled_back_write_is_not(self):
        path = self.path_in('Human', 'IGK')
        VdjbDetails.__table__.create(create_engine('sqlite:///' + path))

        writer = ContentProvider(path, 'write test')
        reader = ContentProvider(path, 'read test')
        try:
            writer.session.add(VdjbDetails(id=102, species='Human', locus='IGK'))
            writer.session.commit()

            def read(session):
                return [row[0] for row in session.query(VdjbDetails.id).all()]

            self.assertEqual(read(reader.session), [102], 'a commit must survive it and be visible to another session')

            # The other half of the rule: work that never committed belongs only to the session that
            # made it, so a later reader - including this one - must not see it either.
            writer.session.add(VdjbDetails(id=103, species='Human', locus='IGK'))
            writer.session.rollback()

            self.assertEqual(read(reader.session), [102], 'a rolled-back insert must not persist')
        finally:
            writer.close()
            reader.close()

    def test_get_session_hands_out_the_same_session_until_it_is_dropped(self):
        path = self.path_in('Human', 'IGH')
        provider = ContentProvider(path, 'renewal test')
        try:
            original = provider.get_session()
            self.assertIs(provider.get_session(), original, 'an active session is reused rather than replaced')

            provider.close_session()
            renewed = provider.get_session()
            self.assertIsNot(renewed, original, 'a dropped session must not be handed back out')
            self.assertTrue(renewed.is_active)
        finally:
            provider.close()

    def test_close_leaves_a_database_that_cannot_be_reused(self):
        path = self.path_in('Human', 'IGH')
        provider = ContentProvider(path, 'close test')
        provider.get_session()
        provider.close()

        # `ResourceClosedError` is the family both versions raise for "this connection is closed", so
        # naming it here does not depend on which one ran. What matters is that a disposed database
        # stays disposed rather than quietly working again, which an in-memory engine cannot show.
        with self.assertRaises(ResourceClosedError):
            provider.get_session().execute(text('select 1')).fetchall()

    def test_startup_over_a_directory_path_fails_rather_than_serving_an_empty_catalogue(self):
        # `ContentProvider` is pointed at a path, so a directory entry that holds no database file has
        # to be an error at startup. Building one silently would hand out an empty catalogue and make
        # every later read look like "no results" rather than "not configured". Both versions raise
        # `OperationalError` for a path sqlite cannot open, which is why that family is asserted - and
        # the path has to be an existing directory: sqlite treats a missing *file* as a database to
        # create, which is precisely the silent success this test exists to rule out.
        directory = os.path.join(self.directory, 'Human', 'IGH')
        os.makedirs(directory)

        with self.assertRaises(OperationalError):
            ContentProvider(directory, 'a directory is not a database')


class StartupTopUpTests(DisposableDatabaseCase):
    """`study_data_db_init` over a disposable tree, including its schema top-up."""

    def columns_of(self, provider, table):
        return {column['name'] for column in inspect(provider.db).get_columns(table)}

    def snapshot(self, path):
        """The column names each of the top-up's two tables already holds in a file."""

        engine = create_engine('sqlite:///' + path)
        try:
            inspected = inspect(engine)
            return {name: {column['name'] for column in inspected.get_columns(name)}
                    for name in ('sample', 'allele')}
        finally:
            engine.dispose()

    def test_sample_and_allele_columns_are_added_when_they_are_missing(self):
        # `sample` and `allele` are older than the columns production now reads from them. Startup has
        # to ask what is there rather than assume, because the alternative is a database that works
        # everywhere except the one machine that built it before the column existed.
        root = self.startup_tree({'Human/IGH': startup_schema()})
        path = self.database_path('Human', 'IGH')
        # Read the file first, so the assertion compares against what was already in it rather than
        # against a schema written down here: that says "the top-up added exactly its own columns"
        # instead of "someone typed the rest of this table correctly".
        before = self.snapshot(path)

        databases = study_data_db_init(root)

        provider = databases['Human']['IGH']
        try:
            self.assertEqual(self.columns_of(provider, 'sample'),
                             before['sample'] | {'asc_genotype'},
                             'an older `sample` table must gain the genotype column and nothing else')
            self.assertEqual(self.columns_of(provider, 'allele'),
                             before['allele'] | {'asc', 'asc_inferred'},
                             'an older `allele` table must gain its allele columns and nothing else')
        finally:
            provider.close()

    def test_a_second_startup_does_not_add_the_columns_twice(self):
        # Repeating an `ALTER TABLE ADD COLUMN` is an error sqlite refuses, which this code catches -
        # so what matters is that a restart leaves the schema alone rather than failing or leaving a
        # half-added table. A tree walked twice through the same startup is the only way to show that.
        root = self.startup_tree({'Human/IGH': startup_schema()})
        path = self.database_path('Human', 'IGH')
        before = self.snapshot(path)

        first_walk = study_data_db_init(root)  # the first walk performs the top-up

        # Drop that walk's connections before walking again: an engine left open holds its database
        # file, which is what a second `ContentProvider` over the same path has to be able to reach.
        for provider in first_walk.values():
            for dataset in provider.values():
                dataset.close()

        databases = study_data_db_init(root)  # and the second one must not try to repeat it

        provider = databases['Human']['IGH']
        try:
            self.assertEqual(self.columns_of(provider, 'sample'), before['sample'] | {'asc_genotype'},
                             'a restarted database must still hold exactly one added column')
        finally:
            provider.close()

    def test_the_top_up_sends_text_statements(self):
        # The `ALTER TABLE`s are plain SQL strings, which SQLAlchemy 2.0 removes - they still run on
        # 1.3 and 1.4, so nothing about a resulting schema can tell you whether that has been adapted.
        # What can is the statement itself: recording what reaches `execute()` fails when a raw string
        # comes back. Providers are wrapped before `study_data_db_init` builds any, because that is
        # where the statements would be issued from.
        root = self.startup_tree({'Human/IGH': startup_schema()})

        providers = []
        original_init = ContentProvider.__init__

        def record_providers(self, path, description):
            """Build a provider and keep it, so its recorded statements outlive the startup call."""

            original_init(self, path, description)
            # Only `connection.execute()` needs to be watched: the top-up issues its DDL through
            # `provider.connection` directly, while the session created inside `__init__` keeps its
            # bind on the real connection. Binding a Session to anything that is neither an Engine
            # nor a Connection itself leaves SQLAlchemy 2.0's session machinery asking for a
            # `.connect()` it cannot find and printing the error this read path must not emit.
            wrapped = RecordingProxy(self.connection)
            self.connection = wrapped
            providers.append(wrapped.statements)

        with patch.object(ContentProvider, '__init__', record_providers):
            databases = study_data_db_init(root)

        recorded = [statement for statements in providers for statement in statements]
        self.assertTrue(recorded, 'the top-up has to have issued DDL for this assertion to mean anything')
        for statement in recorded:
            self.assertIsInstance(statement, TextClause,
                                  'a plain string would only work until SQLAlchemy 2.0 removes it')
        databases['Human']['IGH'].close()

    def test_a_database_without_a_sample_table_is_left_alone(self):
        # The top-up is gated on the tables actually present, not on the kind of database: a guQTL file
        # has no `sample`, and adding one there would be schema damage rather than repair. It has to
        # come back from startup untouched.
        root = self.startup_tree({'Human/IGH': [VdjbDetails.__table__, QtlRun.__table__]})

        databases = study_data_db_init(root)

        provider = databases['Human']['IGH']
        try:
            names = {name.lower() for name in inspect(provider.db).get_table_names()}
            self.assertNotIn('sample', names, 'no `sample` table may be introduced by the top-up')
        finally:
            provider.close()

    def test_a_species_outside_the_lookup_gets_its_name_and_no_taxid(self):
        root = self.startup_tree({'Human/IGH': [VdjbDetails.__table__],
                                  'Domestic Cat/IGK': [VdjbDetails.__table__]})

        databases = study_data_db_init(root)

        cat = databases['Domestic Cat']['IGK']
        try:
            self.assertEqual(cat.binomial, 'Domestic Cat', 'a species with no binomial entry keeps its name')
            self.assertEqual(cat.taxid, '', 'and gets no taxon id rather than a plausible wrong one')
        finally:
            cat.close()

    def test_hidden_directories_and_text_files_are_not_databases(self):
        root = self.startup_tree({'Human/IGH': [VdjbDetails.__table__]})
        os.makedirs(os.path.join(root, 'Human', '.cache'), exist_ok=True)
        open(os.path.join(root, 'Human', 'notes.txt'), 'w').close()

        databases = study_data_db_init(root)

        self.assertEqual(sorted(databases['Human']), ['IGH'],
                         'a hidden directory or a text file must not be offered as a dataset')
        databases['Human']['IGH'].close()

    def test_a_database_with_no_details_row_still_comes_back_without_raising(self):
        # `created_on` is read for display, and a database built before that column was populated - or
        # with no rows in it at all - must not take the whole tree down with it. Startup fails loudly
        # for a path it cannot open; it tolerates an empty file, which is the failure behaviour the
        # plan asks this to be verified against.
        root = self.startup_tree({'Human/IGH': []})

        databases = study_data_db_init(root)

        provider = databases['Human']['IGH']
        try:
            self.assertIsNone(provider.created, 'no details row means no creation date, not a failed startup')
        finally:
            provider.close()

    def test_a_populated_database_reports_its_creation_date(self):
        path = self.path_in('Human', 'IGH')
        created_on = datetime(2019, 4, 17, 8, 30, 15)
        seed_details_row(path, created_on=created_on)

        databases = study_data_db_init(self.directory)

        provider = databases['Human']['IGH']
        try:
            self.assertEqual(provider.created, created_on, 'the date a build recorded must come back as written')
        finally:
            provider.close()

    def test_startup_reports_created_on_when_no_other_model_is_registered(self):
        # `app.py` runs this before it imports any API module, so at startup the AIRR `Sample` model -
        # which `db.vdjbase_model.Allele`'s relationship names - is not registered yet. On 1.3 that
        # makes no difference to the read; on 1.4 an ORM-level statement then raises
        # `InvalidRequestError: ... expression 'Sample' failed to locate a name`, which this function's
        # `except` turns into a printed error and a missing creation date for every database in the
        # tree. Only a fresh interpreter can reproduce that import order, so this runs startup in one.
        root = self.startup_tree({'Human/IGH': startup_schema()})
        seed_details_row(self.database_path('Human', 'IGH'), created_on=datetime(2019, 4, 17, 8, 30, 15))

        script_dir = tempfile.mkdtemp(prefix='digby-startup-script-')
        self.addCleanup(shutil.rmtree, script_dir)
        script_path = os.path.join(script_dir, 'startup_read.py')
        with open(script_path, 'w') as handle:
            handle.write(textwrap.dedent("""\
                import sys
                from db.vdjbase_db import study_data_db_init

                print(repr(study_data_db_init(sys.argv[1])['Human']['IGH'].created))
            """))

        # `PYTHONPATH` rather than `-I`: isolated mode drops it, and this reads repository code only.
        result = subprocess.run([sys.executable, script_path, root],
                                env=dict(os.environ, PYTHONPATH=REPOSITORY_ROOT),
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, 'startup must not fail outright')
        self.assertTrue(not result.stderr.strip(), 'and it must not print an error while reading created_on')
        self.assertIn("datetime(2019, 4, 17, 8, 30, 15)", result.stdout,
                      'the creation date has to survive in the interpreter startup runs in')


class CatalogueTests(DisposableDatabaseCase):
    """The guQTL catalogue reading these files through `api/qtl/qtl.py`."""

    def setUp(self):
        super().setUp()
        # The catalogue is cached in a module global keyed on file paths, so it has to be cleared per
        # test or one database's answer would describe another's data.
        qtl._catalogue = None

    def make_qtl_database(self, locus='IGK', project='P1'):
        """A guQTL database at a real path, keyed on a name that is *not* its locus."""

        path = self.path_in('Human', 'a-different-name')
        engine, session = make_database(path, [QtlDetails.__table__, QtlRun.__table__])
        session.add(QtlDetails(species='Human', locus=locus))
        if project is not None:
            session.add(QtlRun(project=project, config=json.dumps({'article_url': 'https://example.org/1'})))
        session.commit()

        # A filing label from the directory, not a fact read out of it - see `_ProviderWithSession`.
        return _ProviderWithSession(session, key=os.path.basename(os.path.dirname(path)))

    def test_catalogue_reads_the_database_itself_not_the_directory(self):
        database = self.make_qtl_database(locus='IGK', project='P1')
        registry = {'Human': {database.key: database}}

        with patch.object(qtl, 'qtl_dbs', registry):
            found = qtl.datasets('Human')

        self.assertEqual([d['locus'] for d in found], ['IGK'], 'the locus came from the details table')
        self.assertEqual([d['project'] for d in found], ['P1'])
        self.assertEqual([d['studies'] for d in found], [1])
        # Only web links survive into a page's href, so the published value has to arrive through the
        # same read of `qtl_run.config` that produced the project - which is only provable by reading
        # the file back, not by checking that something came out. `_describe` keys links by project,
        # and a page asks for one, so what comes out is that project's own links.
        self.assertEqual(found[0]['links'], {'article_url': 'https://example.org/1'})

    def test_a_committed_write_is_what_the_next_read_sees(self):
        database = self.make_qtl_database(locus='IGK', project='P1')
        registry = {'Human': {database.key: database}}

        with patch.object(qtl, 'qtl_dbs', registry):
            self.assertEqual([d['project'] for d in qtl.datasets('Human')], ['P1'])

            # a second study added to the same file after startup
            database.session.add(QtlRun(project='P2', config=json.dumps({'help_url': 'https://example.org/2'})))
            database.session.commit()

            # The catalogue is cached for the process's lifetime, so clearing it is what production's
            # own restart does; without that clear this test would assert against a stale listing.
            qtl._catalogue = None
            found = qtl.datasets('Human')

        self.assertEqual([d['project'] for d in found], ['P1', 'P2'],
                         'a committed second study must appear as its own catalogue entry')

    def test_every_statement_reaching_execute_is_a_text_construct(self):
        # Plain SQL strings are removed in SQLAlchemy 2.0 and still run on 1.3 and 1.4, so running the
        # app cannot catch a regression here - only what is handed to `execute()` can. Recording it
        # also means a change that reintroduces raw strings fails this test instead of failing later in
        # production when the stack moves on.
        path = self.path_in('Human', 'recording')
        _, session = make_database(path, [QtlDetails.__table__, QtlRun.__table__])
        session.add(QtlDetails(species='Human', locus='IGK'))
        session.add(QtlRun(project='P1'))
        session.commit()

        recording = RecordingProxy(session)

        registry = {'Human': {'recording': _ProviderWithSession(recording, key='recording')}}
        with patch.object(qtl, 'qtl_dbs', registry):
            found = qtl.datasets('Human')

        self.assertTrue(found, 'the read has to have happened for this assertion to mean anything')
        self.assertTrue(recording.statements, 'and it has to have reached `execute()`')
        for statement in recording.statements:
            self.assertIsInstance(statement, TextClause,
                                  'a plain string would only work until SQLAlchemy 2.0 removes it')


class AdaptedReadsAreQuietTests(DisposableDatabaseCase):
    """The two adapted read paths must not be named by the stack's own review flag."""

    def setUp(self):
        super().setUp()
        # `SQLALCHEMY_WARN_20=1` makes 1.4 name every feature that 2.0 will drop, so a read can only be
        # shown quiet by running it under the flag - and only fails this test if it stops being quiet.
        self.addCleanup(os.environ.pop, 'SQLALCHEMY_WARN_20', None)
        os.environ['SQLALCHEMY_WARN_20'] = '1'

    def test_startup_and_catalogue_reads_raise_no_deprecation_warnings(self):
        root = self.startup_tree({'Human/IGH': startup_schema()})
        seed_details_row(self.database_path('Human', 'IGH'), created_on=datetime(2019, 4, 17, 8, 30, 15))

        path = self.path_in('Human', 'qtl-recording')
        engine, session = make_database(path, [QtlDetails.__table__, QtlRun.__table__])
        session.add(QtlDetails(species='Human', locus='IGK'))
        session.commit()

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            providers = study_data_db_init(root)
            qtl._describe('IGH', _ProviderWithSession(session))
            session.close()
            engine.dispose()

        # Both reads have to have produced something, or "nothing was reported" would be trivial.
        self.assertIsNotNone(providers['Human']['IGH'].created, 'startup has to have read a date')

        reported = ['%s: %s' % (warning.category.__name__, warning.message) for warning in caught
                    if warning.category.__name__.startswith('RemovedIn')]
        self.assertEqual(reported, [],
                         '1.4 must not name a feature these two reads still use')


if __name__ == '__main__':
    unittest.main()
