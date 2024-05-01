# spectra3

spectra3.sh is a utility to handle long read RNA-seq data. The following operations are supported:

1. Collapse mapped reads into isoforms
2. Merge isoforms
3. Annotate isoforms by reference gene models
4. Assign reads to isoforms
5. Group isoforms (into the level of genes, TSS, TTS, SBS, ESS, ISS).


spectra3.sh is desinged primarily for __complete length__ RNA-seq data. With the 'collapse' subcommand,
a representative read among the ones sharing the same structures are selected from the input.
As no structural prediction or assembly are performed, the entire structure of the collapsed
results are fully supported from the start to the end by the input reads.

The condition that the reads or isoforms are collapsed, aggregated, annotated,
and assigned (1,2,4,5) is the concordance of the exon/intron structures allowing only
a specified differences in junctionn boundaries (-j option), 5'-ends (-5) and 3'-ends (-3).

The collapsed isoforms can be further grouped with the 'multigroup' subcommand.
The grouping is based on structural relationships, where the representatives are selected
with the priority of the score value. Weighting with both the read counts and the exon numbers
log2( reads per billion ) + log2( exon number ) is recommended. This can be achieved with
"-r yes" option if the score is set as read counts. The level of groups are

* gene: genes or locus
* TSS: sharing transription starting sites
* TTS: sharing transcription termination sites
* SBS: having side-by-side exons (every exons overlap)
* ESS: Exon subset or superset (exon skip or inclusion)
* ISS: Intron subset or superset (intron retention or additional intron)


Common options
---
* [-5 max_5p_diff] 
* [-3 max_3p_diff] 
* [-j max_fuzzy_junc] 
* [-p parallel]


Requirements
-------------
* [bedtools](https://github.com/arq5x/bedtools2) tested in 2.30
* ruby (tested in 3.1)
* awk (tested in GNU Awk 4.0.2)


Technical note - data format
---
The primary data format is BED12. External tools, including paftools.js (bundled with minimap2)
and gtfToGenePred/genePredToBed (kent Utils) are available to convert GTF into BED12. 


Technical note - issue in bedtools
---
This tool relys on bedtools. Its version 2.30 has has an issue in
[handling of entries with more than 1024 bytes](https://github.com/arq5x/bedtools2/issues/1049).
Use of [its workaround](https://github.com/hkawaji/bedtools2/archive/refs/tags/v2.30.0-8cae39ef.tar.gz)
is recommended. An alternative solution (skipping entries with more than 1024 bytes) is
implemented for some subcommands (see below, by option "-x").


Run with subcommands
----

Collapse trasncripts into isoforms. Print the collapsed isoforms with their members
in bed12Detail format (bed12 + isoformId + members; score indicates the counts):

  spectra3.sh collapse -i READS.bed12.gz 
  spectra3.sh collapseTranscript -i READS.bed12.gz 


Merge isoforms. Print the merged isoforms with its members in bed12Detail format (bed12 
+ isoformId + members; score indicates the sum of original scores):

  spectra3.sh merge -i ISOFORM.bed12.gz
  spectra3.sh mergeIsoforms -i ISOFORM.bed12.gz


Assign transcripts to the reference isoforms. Print the reference isoform with assigned counts
and trasncripts in bed12+2 format (bed12 + counts + assigned transcript).

  spectra3.sh assign -i READS.bed12.gz -r REFERENCE.bed12.gz
  spectra3.sh assignTranscript -i READS.bed12.gz -r REFERENCE.bed12.gz

  ("-x yes" to skip entries with more than 1024 bytes, as a workaround for the bedtools' issue)


Print transcripts unassigned to the reference isoforms (the same format to input, bed12)

  spectra3.sh unassigned -i READS.bed12.gz -r REFERENCE.bed12.gz
  spectra3.sh unassignedTranscript -i READS.bed12.gz -r REFERENCE.bed12.gz

  ("-x yes" to skip entries with more than 1024 bytes, as a workaround for the bedtools' issue)


Group isoforms. Print the group in bed12Detail format (bed12 + isoformId + grouping info).
Option '-r yes' indicates recalcuration of the score as log2( reads per billion ) + log2( exon_count ),
with assuming the original score is the read counts.

  spectra3.sh multigroup [-r yes] -i ISOFORMS.bed12.gz
  spectra3.sh multigrouping [-r yes] -i ISOFORMS.bed12.gz

The grouping info included in the 14th column is commma separated strings, each of
the strings formated in (R|M):(gene|tssG|ttsG|sbsG|essG|issG):(GROUP_REP)[:EXTRA_INFO].
For exmample,

  R:gene:i101.1,R:tssG:i101.1,R:ttsG:i101.1,R:sbsG:i101.1,R:essG:i101.1:exon_consistent,R:issG:i101.1:intron_consistent

The prefix R|M indicates the isoform itself is the representative (R) or a member (M)
of the group. The group representative serves as the group ID too.



Author
-------
KAWAJI, Hideya


