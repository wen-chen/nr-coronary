#!/usr/bin/env python3
"""Optional: derive config/common_snvs.csv.gz (supplied) from dbSNP 155 Common.

Common single-nucleotide variants (1000 Genomes minor allele frequency of at least 1%) inside the 107,321 coronary peaks.
Needs pyBigWig and a 2-GB file: https://hgdownload.soe.ucsc.edu/gbdb/hg38/snp/dbSnp155Common.bb

    python3 code/make_common_snvs.py dbSnp155Common.bb config/common_snvs.csv.gz
"""
import gzip, sys
import pyBigWig
from lib import read_peaks, result

bb = pyBigWig.open(sys.argv[1]); n = 0
with gzip.open(sys.argv[2], 'wt') as out:
    out.write('chrom,pos,rs,ref,alt,maf,peak\n')
    for k, (c, a, b) in enumerate(read_peaks(result('coronary_peaks.bed.gz'))[['chrom', 'start', 'end']].itertuples(index=False)):
        for s, e, rest in bb.entries(c, a, b) or []:
            f = rest.split('\t')
            if f[10] != 'snv' or e - s != 1 or s < a or e > b: continue
            maf, ref = f[6].split(',')[0], f[1]                       # first frequency source: 1000 Genomes
            alleles = {f[7].split(',')[0], f[8].split(',')[0]}       # major and minor allele
            if maf in ('', '-inf', 'nan') or float(maf) < .01 or ref not in alleles or len(alleles) != 2: continue
            alt = (alleles - {ref}).pop()
            if alt not in tuple('ACGT') or ref not in tuple('ACGT'): continue
            out.write(f'{c},{e},{f[0]},{ref},{alt},{maf},{k}\n'); n += 1
print(f'{n:,} variants')
