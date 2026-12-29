"""Follow-up boundary queries (read-only). Usage: python -I q_boundary2.py <airr> <genomic>"""
import sqlite3
import sys


def main():
    con = sqlite3.connect('file:%s?mode=rw' % sys.argv[1], uri=True)
    c = con.cursor()

    def q(sql):
        c.execute(sql)
        return [tuple(r) for r in c.fetchall()]

    print('-- M5 samples (subject, sample_id, genotype path, study):')
    for r in q("SELECT s.sample_id, s.genotype, s.study_id FROM sample s JOIN patient p ON s.patient_id=p.id WHERE p.subject_id='M5'"):
        print(r)
    print('-- novel alleles with SNP-style suffixes (_ after allele number):')
    print(q("SELECT COUNT(*) FROM allele WHERE novel=1 AND name LIKE '%\\_%' ESCAPE '\\'"))
    con.close()

    gen = sqlite3.connect('file:%s?mode=rw' % sys.argv[2], uri=True)
    g = gen.cursor()

    def qg(sql):
        g.execute(sql)
        return [tuple(r) for r in g.fetchall()]

    print('== GENOMIC ==')
    print('-- gapped_sequence leading chars by type:')
    for r in qg("SELECT type, substr(gapped_sequence,1,7), COUNT(*) FROM sequence GROUP BY type, substr(gapped_sequence,1,7)"):
        print(r)
    print('-- V-REGION functional spread (all):')
    for r in qg("SELECT functional, COUNT(*) FROM sequence WHERE type='V-REGION' GROUP BY functional"):
        print(r)
    print('-- missing.html contig_bam_path rows:')
    print(qg("SELECT COUNT(*) FROM sample WHERE contig_bam_path LIKE '%missing.html%'"))
    print('-- study dirs among samples (distinct first path segment):')
    for r in qg("SELECT DISTINCT substr(contig_bam_path,1,instr(contig_bam_path,'/')) AS d FROM sample LIMIT 8"):
        print(r)
    gen.close()


if __name__ == '__main__':
    main()
