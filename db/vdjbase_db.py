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
                    try:
                        row = provider.session.execute(Details.__table__.select()).fetchone()
                        provider.created = row.created_on if row is not None else None
                    except Exception as e:
                        print('Error querying Details table for %s/%s: %s' % (species, name, e))
                        # A failed read leaves its implicit transaction open on both stacks just as a
                        # successful one does; end it the same way so the top-up below starts clean.
                        provider.session.rollback()
                    else:
                        # End the read's transaction on this connection now that its value has been
                        # taken. A session read otherwise leaves the implicit transaction open -
                        # `Session.begin()` refuses it on 1.3 and nests a deprecated sub-transaction
                        # under it on 1.4 - and the schema top-up below needs a clean start.
                        provider.session.commit()

                    if species in species_lookup:
                        sqlite_dbs[species][name].binomial = species_lookup[species][0]
                        sqlite_dbs[species][name].taxid = species_lookup[species][1]
                    else:
                        sqlite_dbs[species][name].binomial = species
                        sqlite_dbs[species][name].taxid = ''
                        print('Species %s not found in species lookup' % species)

    # temp fix: add asc_genotype column to sample table if not there already
    # each top-up group opens and ends its own transaction with `connection.begin()`; leaving the
    # `with` block ends the transaction without touching the long-lived connection, which is what
    # keeps later reads off a closed one. Don't wrap the whole loop: providers created partway
    # through must not inherit a half-open transaction from earlier databases.
    # TODO: remove when all tables have been rebuilt with these columns

    for species in sqlite_dbs:
        for locus in sqlite_dbs[species]:
            inspector = inspect(sqlite_dbs[species][locus].db)

            # Was gated on the path not containing "genomic", which assumed every
            # other kind of database has a Sample table. Ask the database instead,
            # so a flavour without one is simply skipped.
            if 'sample' not in {name.lower() for name in inspector.get_table_names()}:
                continue

            cols = inspector.get_columns('Sample')

            if 'asc_genotype' not in [col['name'] for col in cols]:
                try:
                    # DDL outside an explicit transaction runs on implicit autocommit, which SQLAlchemy
                    # 1.4 names with RemovedIn20Warning(b8d9) and removes outright in 2.0. One explicit
                    # transaction per database keeps today's all-or-nothing behaviour: a failed ALTER
                    # leaves the schema as it was found, because the implicit transaction that
                    # `session.commit()` used to end held every statement together.
                    with sqlite_dbs[species][locus].connection.begin():
                        sqlite_dbs[species][locus].connection.execute(
                            text('ALTER TABLE Sample ADD COLUMN asc_genotype text'))
                except OperationalError as e:
                    print(f"Error {e} adding asc_genotype column to {species} {locus} sample table")
                    pass

            # same for the allele cluster.
            allele_cols = [col['name'] for col in inspector.get_columns('Allele')]
            missing = [(name, decl) for name, decl in (('asc', 'text'), ('asc_inferred', 'boolean'))
                       if name not in allele_cols]
            if allele_cols and missing:
                try:
                    with sqlite_dbs[species][locus].connection.begin():
                        for col_name, decl in missing:
                            sqlite_dbs[species][locus].connection.execute(
                                text(f'ALTER TABLE Allele ADD COLUMN {col_name} {decl}'))
                except OperationalError as e:
                    print(f"Error {e} adding {col_name} column to {species} {locus} allele table")
                    pass

    # sort datasets of each species

    for species in sqlite_dbs:
        sqlite_dbs[species] = dict(sorted(sqlite_dbs[species].items(), key=lambda kv: kv[0]))

    # put Human at the front
    sqlite_dbs = dict(sorted(sqlite_dbs.items(), key=lambda kv: 'aaaaa' if kv[0] == 'Human' else kv[0]))

    return sqlite_dbs
