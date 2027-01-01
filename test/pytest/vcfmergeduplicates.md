% VCFMERGEDUPLICATES(1) vcfmergeduplicates | Merge duplicated and overlapping phased biallelic variants

# NAME

**vcfmergeduplicates** merges duplicated records and concatenates overlapping phased biallelic variants at the same genomic position, natively supporting VCF, BGZF VCF, and BCF2.

# SYNOPSIS

**vcfmergeduplicates** [options] [-i in.vcf|in.bcf] [-o out.vcf|out.bcf]

# DESCRIPTION

Drop-in C++ implementation of `merge_duplicates.py` (`Han-Cao/collapse-bubble`) with 64-bit bitvector haplotype math, native VCF/BCF2 streaming I/O, optional `--drop-ac0`, and optional `--join-same-ref` multiallelic joining (matching Cactus `join_same_ref_records`).

## Options

```python
>>> from rtest import run_stdout, head, cat, sh
>>> head("vcfmergeduplicates -h", 5)
usage: vcfmergeduplicates [options] [file]
>
Merge duplicated and overlapping variants in a sorted, phased biallelic VCF or BCF2.
>
options:

```

## Concatenate overlapping variants by position

```python
>>> sh("printf '##fileformat=VCFv4.2\\n##INFO=<ID=AT,Number=R,Type=String,Description=\"AT\">\\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\tS1\\tS2\\tS3\\nchr1\\t4\\tsnp1\\tG\\tA\\t.\\t.\\tAT=9,10\\tGT\\t1\\t1|0\\t1|1|0\\nchr1\\t4\\tsnp2\\tG\\tA\\t.\\t.\\tAT=11,12\\tGT\\t0\\t0|1\\t0|0|.\\nchr1\\t5\\tvar1\\tGGCT\\tAAA\\t.\\t.\\tAT=1,2\\tGT\\t1\\t1|0\\t1|0|0\\nchr1\\t5\\tvar2\\tG\\tGATGGGGTA\\t.\\t.\\tAT=3,4\\tGT\\t0\\t0|1\\t0|1|0\\nchr1\\t5\\tdel1\\tGGCTA\\tG\\t.\\t.\\tAT=5,6\\tGT\\t1\\t0|.\\t0|1|1\\nchr1\\t5\\tins1\\tG\\tGGCTA\\t.\\t.\\tAT=7,8\\tGT\\t.\\t1|0\\t.|0|.\\n' | vcfmergeduplicates -q -c position -t AT | grep -v '^#' | tr '\\t' ' '")
chr1 4 snp1 G A . . AT=9,10;DUP=11,12;AC=5;AN=5;AF=1 GT 1 1|1 1|1|.
chr1 5 chr1_5_1 G AAAA . . CONCAT=1:7,2:8;AC=1;AN=5;AF=0.2 GT 0 1|0 .|0|0
chr1 5 var2 G GATGGGGTA . . AT=3,4;AC=1;AN=6;AF=0.166667 GT 0 0|1 0|0|0
chr1 5 ins1 G GGCTA . . AT=7,8;AC=0;AN=3;AF=0 GT . 0|0 .|0|.
chr1 5 chr1_5_2 GGC GATGGGG . . CONCAT=3:5,4:6;AC=1;AN=5;AF=0.2 GT 0 0|. 0|1|0
chr1 5 var1 GGCT AAA . . AT=1,2;AC=1;AN=6;AF=0.166667 GT 0 0|0 1|0|0
chr1 5 del1 GGCTA G . . AT=5,6;AC=1;AN=5;AF=0.2 GT 0 0|. 0|0|1
chr1 5 chr1_5_0 GGCTAGCT AAA . . CONCAT=1:5,2:6;AC=1;AN=6;AF=0.166667 GT 1 0|0 0|0|0

```

## Merge missing as reference

```python
>>> sh("printf '##fileformat=VCFv4.2\\n##INFO=<ID=AT,Number=R,Type=String,Description=\"AT\">\\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\tS1\\tS2\\tS3\\nchr1\\t4\\tsnp1\\tG\\tA\\t.\\t.\\tAT=9,10\\tGT\\t1\\t1|0\\t1|1|0\\nchr1\\t4\\tsnp2\\tG\\tA\\t.\\t.\\tAT=11,12\\tGT\\t0\\t0|1\\t0|0|.\\n' | vcfmergeduplicates -q -c position -t AT --merge-mis-as-ref | grep -v '^#' | tr '\\t' ' '")
chr1 4 snp1 G A . . AT=9,10;DUP=11,12;AC=5;AN=6;AF=0.833333 GT 1 1|1 1|1|0

```

## Skip concatenation (`-c none`)

```python
>>> sh("printf '##fileformat=VCFv4.2\\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\tS1\\tS2\\nchr1\\t4\\tsnp1\\tG\\tA\\t.\\t.\\t.\\tGT\\t1\\t1|0\\nchr1\\t4\\tsnp2\\tG\\tA\\t.\\t.\\t.\\tGT\\t0\\t1|1\\n' | vcfmergeduplicates -q -c none --keep-order | grep -v '^#' | tr '\\t' ' '")
chr1 4 snp1 G A . . AC=3;AN=3;AF=1 GT 1 1|1

```

# LICENSE

MIT licensed.
