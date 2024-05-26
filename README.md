# spectra3

spectra3.sh


Description
---

"spectra3.sh" is a utility to handle long read RNA-seq data. The scope of "spectra3.sh"
is primarily for __complete length__ RNA-seq data, where the entire length of RNAs are
captured in individual reads. The following operations are supported:

1. Collapse mapped reads into isoforms ("collapse")
2. Merge the isoforms ("merge")
3. Assign reads/isoforms/gene models to the reference gene models ("assign")
4. Group isoforms (into the level of genes, TSS, TTS, etc ("multigroup"))

The subcommand "collapse" groups the input reads into isoforms and "merge" integrates
multiple sets of isoforms, with allowing ambiguity specified in the options (-5, -3, -j).
The representative isoforms are selected based on the read counts. All output of both 
"collapse" and "merge" are the structures fully supported by a single read at least from
5'- to 3'-ends. No structural predictions were performed in any levels. 

The subcommand "assign" makes it possible to count the isoform matching reads in a separate
dataset. It also can be used to annotate obtained isoforms based on existing gene models.
The "multigroup" support the following levels of grouping:
 
* gene: genes or locus
* ifam: isoform family (isoforms with side-by-side exons; all exons are averlapping)
* altt: isoforms, which share the same exons but with alternative termini (TSS or TTS)
* tss: isoforms, which share the same transription starting site
* tts: isoforms, which share the same transcription termination sites
* ess: isoforms, which exons are subset or superset to the representative's (exon skip or inclusion)
* iss: isoforms, which introns are subset or superset to the representative's (intron retention or additional intron)
* essaltt: ess, allowing alternative termini
* issaltt: iss, allowing alternative termini

The targets of grouping can be specified by the option "-g" (the default value
"-g gene,ifam,altt,tss,tts,essaltt,issaltt"). A represenatitive isoform is assigned to
each group, which is used as group ID as well. The representative is selected according
to the score described in the BED file. The score can be recalcurated as 
"log2( reads per billion ) + log2( exon_count )" with option "-r yes", with assuming
the score column represent read counts. This score, weighted with both he expression
level and the exon complexity, is recommended. 



Run with a subcommand
----

Collapse transcripts into isoforms. Print the collapsed isoforms with their members
in bed12Detail format (bed12 + isoformId + members; score indicates the counts):

  ./spectra3.sh collapse -i READS.bed12.gz 
  ./spectra3.sh collapseTranscript -i READS.bed12.gz 



Merge isoforms. Print the merged isoforms with its members in bed12Detail format 
(bed12 + isoformId + members; score indicates the sum of original scores):

  ./spectra3.sh merge -i ISOFORM.bed12.gz
  ./spectra3.sh mergeIsoforms -i ISOFORM.bed12.gz



Assign transcripts to the reference isoforms. Print the reference isoform with assigned counts
and transcripts in bed12+2 format (bed12 + counts + assigned transcript).

  ./spectra3.sh assign -i READS.bed12.gz -r REFERENCE.bed12.gz
  ./spectra3.sh assignTranscript -i READS.bed12.gz -r REFERENCE.bed12.gz

  ("-x yes" to skip entries with more than 1024 bytes, as a workaround for the issue of 
  bedtools. See technical note (ii) below.)



Print transcripts unassigned to the reference isoforms (the same format to input, bed12)

  ./spectra3.sh unassigned -i READS.bed12.gz -r REFERENCE.bed12.gz
  ./spectra3.sh unassignedTranscript -i READS.bed12.gz -r REFERENCE.bed12.gz



Group isoforms. Print the groups in bed12Detail format (bed12 + isoformId + grouping info).

  ./spectra3.sh multigroup [-r yes] [-g gene,ifam,tss,tts,ess,iss] -i ISOFORMS.bed12.gz
  ./spectra3.sh multigrouping [-r yes]  [-g gene,ifam,tss,tts,ess,iss] -i ISOFORMS.bed12.gz


The option '-r yes' indicates re-calculation of the score as log2( reads per billion ) + 
log2( exon_count ) with assuming the score (5th) column indicates the read counts. 

The grouping results are included in the 14th column is comma separated strings,
each of the strings formated in (R|M):(gene|ifam|tss|tts|ess|iss|essaltt|issaltt):(GROUP_REP)[:EXTRA_INFO].
For example,

  R:gene:i101.1,R:ifam:i101.1,R:tss:i101.1,R:tts:i101.1,R:essaltt:i101.1:exon_consistent,R:issaltt:i101.1:intron_consistent

The prefix R|M indicates the isoform itself is the representative (R) or a member (M)
of the group. The group representative serves as the group ID too.


Options
---

Common: 

* [-5 max_5p_diff] 
  - Maximum difference of 5'-ends to be considered. Default is 100.
* [-3 max_3p_diff]
  - Maximum difference of 3'-ends to be considered. Default is 100.
* [-j max_fuzzy_junc] 
  - Maximum difference of junctions to be considered. Default is 5.
* [-p parallel]
  - Number of maximum parallel jobs. Default is 10.
* [-h]
  - Print help message.


Additional options for "assigned" , "unassigned"

* [-x yes|no] 
  - skip entries with more than 1024 bytes. Default is no.
* [-f 0.8] 
  - fraction of overlapping to be considered as assigned. Default is 0.8.


Additional options for "multigroup"

* [-r yes|no] 
  - recalculate the score as log2( reads per billion ) + log2( exon_count ). Default is no.
* [-g gene,ifam,tss,tts,ess,iss]
  - grouping targets. Default is gene,ifam,tss,tts,ess,iss.



Requirements
-------------
* [bedtools](https://github.com/arq5x/bedtools2) tested in 2.30
* ruby (tested in 3.1)
* awk (tested in GNU Awk 4.0.2)


Technical note (i) - data format
---
The primary data format is BED12. External tools, including paftools.js (bundled with minimap2;
"splice2bed" subcommand) and gtfToGenePred/genePredToBed (kent Utils) are available to convert
GTF into BED12. bedToGenePred/genePredToGtf are available for the reverse conversion.


Technical note (ii) - issue in bedtools
---
This tool relys on bedtools. Its version 2.30 has has an issue in
[handling of entries with more than 1024 bytes](https://github.com/arq5x/bedtools2/issues/1049).
Use of [its workaround](https://github.com/hkawaji/bedtools2/archive/refs/tags/v2.30.0-8cae39ef.tar.gz)
is recommended. An alternative solution (skipping entries with more than 1024 bytes) is
implemented for some subcommands (see below, by option "-x").


Author
-------
KAWAJI, Hideya
