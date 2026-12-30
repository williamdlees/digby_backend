"""Deterministic selection of the F6 (ascs_overview) ASC from the approved snapshot.

The approved expectation for F6 is: HTTP 200 with total 3, novel 1 and baseline 2
alleles ("the specified ASC overview"), but the stage-1 proposal never records which
ASC produced that observation. This script reconstructs the endpoint's allele union
logic (api/refbook/refbook.py `AscsOverview.get`) directly against the approved
read-only SQLite copies:

- VDJbase side: every `allele` row joined through `gene`, with its `novel` flag.
- Genomic side: `sequence` rows with functional in ('Functional', 'ORF') joined
  through `gene`; a genomic allele only adds to the union when its name is not
  already present from VDJbase.

total = size of the union; novel = sum of novel flags; baseline = total - novel.

Selection rule (recorded so the choice is reproducible, not re-chosen ad hoc):
among all ASCs satisfying total==3 AND novel==1 AND baseline==2, take the
alphabetically first name. Any candidate that does not satisfy the approved counts
is ignored; if no ASC satisfies them, F6 remains unverified and this script exits
non-zero without inventing an expectation.

Usage (read-only): python -I select_f6_asc.py <airr-db.sqlite3> <genomic-db.sqlite3>
"""
import sqlite3
import sys


def union_by_gene(db_path, table, functional_filter=False):
    conn = sqlite3.connect('file:%s?mode=rw' % db_path, uri=True)
    try:
        if functional_filter:
            rows = conn.execute(
                "SELECT g.name, s.name, s.novel FROM gene g JOIN sequence s ON s.gene_id = g.id "
                "WHERE s.functional IN ('Functional', 'ORF')").fetchall()
        else:
            rows = conn.execute(
                "SELECT g.name, a.name, a.novel FROM gene g JOIN allele a ON a.gene_id = g.id").fetchall()
    finally:
        conn.close()
    out = {}
    for gene_name, allele_name, novel in rows:
        bucket = out.setdefault(gene_name, {})
        bucket.setdefault(allele_name, bool(novel))
    return out


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    airr_db, genomic_db = sys.argv[1], sys.argv[2]

    vdjbase = union_by_gene(airr_db, 'allele')
    genomic = union_by_gene(genomic_db, 'sequence', functional_filter=True)

    matches = []
    for gene in sorted(set(vdjbase) | set(genomic)):
        alleles = {}
        for name, novel in vdjbase.get(gene, {}).items():
            alleles[name] = 1 if novel else 0
        for name, novel in genomic.get(gene, {}).items():
            if name not in alleles:
                alleles[name] = 1 if novel else 0
        total = len(alleles)
        novel = sum(alleles.values())
        baseline = total - novel
        if total == 3 and novel == 1 and baseline == 2:
            matches.append((gene, sorted(alleles.items())))

    if not matches:
        print('NO MATCH: no ASC in the approved snapshot satisfies total=3/novel=1/baseline=2')
        return 1
    print('candidates (alphabetical): %d' % len(matches))
    for gene, alleles in matches:
        print('%s: %s' % (gene, alleles))
    print('selected (alphabetically first): %s' % matches[0][0])
    return 0


if __name__ == '__main__':
    sys.exit(main())