"""Boundary-case queries over the approved reference databases (read-only).

Usage: python -I q_boundary.py <airr_db> <genomic_db>
"""
import sqlite3
import sys


def rows(cur, sql):
    cur.execute(sql)
    return [tuple(r) for r in cur.fetchall()]


def main():
    airr = sqlite3.connect('file:%s?mode=rw' % sys.argv[1], uri=True)
    gen = sqlite3.connect('file:%s?mode=rw' % sys.argv[2], uri=True)
    ac, gc_ = airr.cursor(), gen.cursor()

    print('== AIRR ==')
    # 1. Repertoires with multiple samples / multi-sample subjects
    print('-- repertoires by sample count:')
    for r in rows(ac, """
                         SELECT study.study_id, COUNT(DISTINCT s.id) AS n_samples, COUNT(DISTINCT p.subject_id) AS n_subjects
                         FROM Sample s JOIN Patient p ON s.patient_id = p.id JOIN Study study ON s.study_id = study.id
                         GROUP BY study.id ORDER BY n_samples DESC LIMIT 8"""):
        print(r)
    print('-- subjects with >1 genotype-bearing sample:')
    for r in rows(ac, """
                         SELECT p.subject_id, COUNT(*) AS n
                         FROM Sample s JOIN Patient p ON s.patient_id = p.id
                         WHERE s.genotype IS NOT NULL AND s.genotype != ''
                         GROUP BY p.subject_id HAVING COUNT(*) > 1 ORDER BY n DESC LIMIT 5"""):
        print(r)
    # 2. Novel alleles and their samples
    print('-- novel allele count:')
    for r in rows(ac, "SELECT COUNT(*) FROM Allele WHERE novel = 1"):
        print(r)
    print('-- novel allele examples (name, gene_id):')
    for r in rows(ac, "SELECT name, gene_id FROM Allele WHERE novel = 1 LIMIT 5"):
        print(r)
    # 3. Del alleles
    print('-- *Del allele count / zero-kdiff share:')
    for r in rows(ac, "SELECT COUNT(*), SUM(CASE WHEN max_kdiff = 0 THEN 1 ELSE 0 END) FROM Allele WHERE name LIKE '%*Del%'"):
        print(r)
    # 4. Haplotype evidence coverage
    print('-- haplotypes_file count; distinct by_gene gene prefixes:')
    for r in rows(ac, "SELECT COUNT(*), COUNT(DISTINCT RTrim(Substr(by_gene, 1, Instr(by_gene, '-', '_', '_'), -2))) FROM HaplotypesFile"):
        print(r)
    print('-- samples with haplotype evidence:')
    for r in rows(ac, "SELECT COUNT(DISTINCT sample_id) FROM HaplotypeEvidence"):
        print(r)
    # 5. Alias sets + similar merges
    print('-- allele_aliases rows:')
    for r in rows(ac, "SELECT set_name, COUNT(*) FROM AlleleAlias GROUP BY set_name"):
        print(r)
    print('-- alleles with alias_1 populated (alias merges):')
    for r in rows(ac, "SELECT COUNT(*) FROM Allele WHERE alias_1 IS NOT NULL AND alias_1 != ''"):
        print(r)
    # 6. Genotype paths + confidence artifacts
    print('-- genotype path forms:')
    for r in rows(ac, "SELECT SUBSTR(genotype, 1, 8), COUNT(*) FROM Sample GROUP BY SUBSTR(genotype, 1, 8) LIMIT 5"):
        print(r)

    print('== GENOMIC ==')
    # 7. Novel sequences
    print('-- novel sequence count:')
    for r in rows(gc_, "SELECT COUNT(*) FROM Sequence WHERE novel = 1"):
        print(r)
    print('-- novel examples (name, type):')
    for r in rows(gc_, "SELECT name, type FROM Sequence WHERE novel = 1 LIMIT 5"):
        print(r)
    # 8. Gapped V-REGION functionality spread
    print('-- gapped V-REGION functional values:')
    for r in rows(gc_, "SELECT functional, COUNT(*) FROM Sequence WHERE type = 'V-REGION' AND SUBSTR(gapped_sequence,1,1)='.' GROUP BY functional"):
        print(r)
    # 9. Feature-to-refseq linkage (drives build_gff non-empty output on real data)
    print('-- feature refseq linkage:')
    for r in rows(gc_, "SELECT COUNT(*), SUM(CASE WHEN refseq_id IS NOT NULL THEN 1 ELSE 0 END) FROM Feature"):
        print(r)
    # 10. Annotation methods and BAM-missing artifacts
    print('-- annotation_method values:')
    for r in rows(gc_, "SELECT annotation_method, COUNT(*) FROM Sample GROUP BY annotation_method"):
        print(r)
    print('-- contig_bam_path forms:')
    for r in rows(gc_, "SELECT SUBSTR(contig_bam_path,1,20), COUNT(*) FROM Sample GROUP BY SUBSTR(contig_bam_path,1,20) LIMIT 5"):
        print(r)
    airr.close()
    gen.close()


if __name__ == '__main__':
    main()
