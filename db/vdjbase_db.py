# Manage a list of available vdjbase-style databases

from os.path import join, isdir, isfile
from os import listdir

from sqlalchemy import create_engine, inspect, text
from sqlalchemy.orm import sessionmaker
from sqlalchemy.exc import OperationalError

from db.vdjbase_model import Details

Session = sessionmaker()


class ContentProvider():
    db = None
    connection = None
    session = None
    description = None
    binomial = None
    taxid = None
    created = None

    def __init__(self, path, description):
        self.db = create_engine('sqlite:///' + path + '?check_same_thread=false', echo=False)
        self.connection = self.db.connect()
        self.session = Session(bind=self.connection)
        self.description = description

    def get_session(self):
        if self.session is None or not self.session.is_active:
            print('renewing session')
            self.session = Session(bind=self.connection)
        return self.session

    def close_session(self):
        if self.session is not None and self.session.is_active:
            self.session.close()
            self.session = None

    def close(self):
        self.connection.close()
        self.db.dispose()


# TODO: when we change to biomial species names, update this lookup and corresponding code
species_lookup = {
    'Human': ('Homo sapiens', 'NCBITAXON:9606'),
    'Rhesus Macaque': ('Macaca mulatta', 'NCBITAXON:9544'),
    'Crab-eating Macaque': ('Macaca fascicularis', 'NCBITAXON:9541'),
}


def study_data_db_init(vdjbase_db_path):
    sqlite_dbs = {}

    for species in listdir(vdjbase_db_path):
        p = join(vdjbase_db_path, species)
        if isdir(p) and species[0] != '.':
            for name in listdir(p):
                if isdir(join(p, name)) and name[0] != '.' and '.txt' not in name:
                    description = ''
                    if isfile(join(p, name, 'db_description.txt')):
                        with open(join(p, name, 'db_description.txt'), 'r') as fi:
                            description = ' '.join(fi.readlines())
                    if species not in sqlite_dbs:
                        sqlite_dbs[species] = {}
                    sqlite_dbs[species][name] = ContentProvider(join(p, name, 'db.sqlite3'), description)

                    # Read the table rather than the mapped class. At startup no API module has been
                    # imported yet, so on SQLAlchemy 1.4 a mapper-bound expression fails to resolve
                    # `Allele`'s `Sample` relationship name before it can reach the row;
                    # `Details.__table__.select()` needs no mapper, and goes through this column's own
                    # type binding, so callers keep getting a datetime from it (`genomic.py` and
                    # `vdjbase.py` call `.strftime()` on what startup set). The alternatives rejected
                    # for that reason are measured in docs/sqlalchemy-1.4-transition.md.
                    provider = sqlite_dbs[species][name]
                    # The read must not leave its implicit transaction open on this connection: the
                    # schema top-up below opens `connection.begin()` per database, and SQLAlchemy 1.3
                    # refuses that over an open implicit transaction while 1.4 nests it as a
                    # deprecated sub-transaction. End it per outcome - commit once the value has been
                    # taken, roll back on error - so each top-up starts from clean.
                    try:
                        row = provider.session.execute(Details.__table__.select()).fetchone()
                        provider.created = row.created_on if row is not None else None
                    except Exception as e:
                        print('Error querying Details table for %s/%s: %s' % (species, name, e))
                        provider.session.rollback()
                    else:
                        provider.session.commit()

                    if species in species_lookup:
                        provider.binomial = species_lookup[species][0]
                        provider.taxid = species_lookup[species][1]
                    else:
                        provider.binomial = species
                        provider.taxid = ''
                        print('Species %s not found in species lookup' % species)

    # temp fix: add asc_genotype column to sample table if not there already
    # each top-up group opens and ends its own transaction with `connection.begin()`; leaving the
    # `with` block ends the transaction without touching the long-lived connection, which is what
    # keeps later reads off a closed one. Don't wrap the whole loop: providers created partway
    # through must not inherit a half-open transaction from earlier databases.
    # TODO: remove when all tables have been rebuilt with these columns

    for species in sqlite_dbs:
        for locus in sqlite_dbs[species]:
            provider = sqlite_dbs[species][locus]
            inspector = inspect(provider.db)

            # Was gated on the path not containing "genomic", which assumed every
            # other kind of database has a Sample table. Ask the database instead,
            # so a flavour without one is simply skipped.
            table_names = {name.lower() for name in inspector.get_table_names()}
            if 'sample' not in table_names:
                continue

            cols = inspector.get_columns('Sample')

            if 'asc_genotype' not in [col['name'] for col in cols]:
                try:
                    # DDL outside an explicit transaction runs on implicit autocommit, which SQLAlchemy
                    # 1.4 names with RemovedIn20Warning(b8d9) and removes outright in 2.0. One explicit
                    # transaction per database keeps today's all-or-nothing behaviour: a failed ALTER
                    # leaves the schema as it was found, because the implicit transaction that
                    # `session.commit()` used to end held every statement together.
                    with provider.connection.begin():
                        provider.connection.execute(
                            text('ALTER TABLE Sample ADD COLUMN asc_genotype text'))
                except OperationalError as e:
                    print(f"Error {e} adding asc_genotype column to {species} {locus} sample table")

            # same for the allele cluster.
            if 'allele' not in table_names:
                continue
            allele_cols = [col['name'] for col in inspector.get_columns('Allele')]
            missing = [(name, decl) for name, decl in (('asc', 'text'), ('asc_inferred', 'boolean'))
                       if name not in allele_cols]
            if allele_cols and missing:
                try:
                    with provider.connection.begin():
                        for col_name, decl in missing:
                            provider.connection.execute(
                                text(f'ALTER TABLE Allele ADD COLUMN {col_name} {decl}'))
                except OperationalError as e:
                    print(f"Error {e} adding {col_name} column to {species} {locus} allele table")

    # sort datasets of each species

    for species in sqlite_dbs:
        sqlite_dbs[species] = dict(sorted(sqlite_dbs[species].items(), key=lambda kv: kv[0]))

    # put Human at the front
    sqlite_dbs = dict(sorted(sqlite_dbs.items(), key=lambda kv: 'aaaaa' if kv[0] == 'Human' else kv[0]))

    return sqlite_dbs
