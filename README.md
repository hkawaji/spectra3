# spectra3

spectra3 is a utility to handle long read RNA-seq data. The following operations are implemented:

1. Collapse mapped reads into isoforms
2. Merge isoforms
3. Group isoforms into intronic isogroups and locus group.
4. Annotate isoforms by reference gene models
5. Assign reads to isoforms

It is desinged primarily for __complete length__ RNA-seq data, and picks up representative
structures within the input reads, rather than performing isoform assembly. 
Entire structure of the collapsed results are supported by some of the input reads.
Isoform aggregation selects representative structures among the input.

The condition of the reads or isoforms that are collapsed, aggregated, annotated,
and assigned (1,2,4,5) is the concordance of the exon/intron structures allowing only
a specified differences in junctionn boundaries (-z option), 5'-ends (-5) and 3'-ends (-3).

Intronic isogroup (3) refers to a set of isoforms where the introns are subset (likely
intron retention) or superset (likely template switching in RT) of its representative's. 
Locus group (3) is also a set of isoforms at anoter level, where the exons overlap with
each other. Highly expressed, adjacent, non-overlapping isoforms kept separate even if 
a limited number of read throughs are found. These groupings are based on progressive
isoform clustering in order of the isoform abundance (expression).

Requirements
-------------
* [bedtools](https://github.com/arq5x/bedtools2) tested in 2.30
* ruby (tested in 3.1)
* awk (tested in GNU Awk 4.0.2)

Author
-------
KAWAJI, Hideya