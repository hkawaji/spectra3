#!/usr/bin/env bash


export PATH=~/opt/bedtools2-v2.30.0-8cae39ef/bin:$PATH


usage()
{
  cat <<EOF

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

EOF
  exit 1
}

### setup tmpdir
tmpdir=$(mktemp -d -p ${TMPDIR:-/tmp})
trap "[[ $tmpdir ]] && rm -rf $tmpdir" 0 1 2 3 15
export LC_ALL=C



commonCodeRuby=$(cat << 'EOF'
    def objBed12(cols)

      bed12 = {
        :chrom => cols[0] , :start => cols[1].to_i, :end => cols[2].to_i ,
        :name => cols[3] , :score => cols[4], :strand => cols[5] ,
        :thickStart => cols[6].to_i, :thickEnd => cols[7].to_i ,
        :itemRgb => cols[8] , :blockCount => cols[9].to_i ,
        :blockSizes => cols[10].split(',').collect{|x| x.to_i } ,
        :blockStarts => cols[11].split(',').collect{|x| x.to_i } ,
        :line => cols[0..11].join("\t")
      }
      bed12[:blockChromStarts] = (1 .. bed12[:blockCount]).
        collect{|i| bed12[:start] + bed12[:blockStarts][i-1].to_i }
      bed12[:blockChromEnds] = (1 .. bed12[:blockCount]).
        collect{|i| bed12[:start] + bed12[:blockStarts][i-1].to_i + bed12[:blockSizes][i-1].to_i }
      bed12[:exons] = (1 .. bed12[:blockCount]).
        collect{|i| {:start => bed12[:blockChromStarts][i-1] , :end => bed12[:blockChromEnds][i-1] } }
      bed12[:introns] = (1 .. bed12[:blockCount] - 1).
        collect{|i| { :start => bed12[:blockChromEnds][i-1] , :end => bed12[:blockChromStarts][i] } }
    
      return bed12
    end

    def rangeOverlapSize(rA,rB)
      size = [ rA[:end] , rB[:end] ].min - [ rA[:start], rB[:start] ].max
      return 0 if size < 0
      return size
    end

    def bed12OverlapSize(bed12A, bed12B)
      return 0 if bed12A[:chrom] != bed12B[:chrom]
      return 0 if bed12A[:strand] != bed12B[:strand]
      (1 .. bed12A[:blockCount]).collect{|i|
        (1 .. bed12B[:blockCount]).collect{|j|
          rangeOverlapSize( 
            { :start => bed12A[:blockChromStarts][i-1] , :end => bed12A[:blockChromEnds][i-1] },
            { :start => bed12B[:blockChromStarts][j-1] , :end => bed12B[:blockChromEnds][j-1] }
          )
        }.sum
      }.sum
    end

    def bed12OverlapFractionHarmonicMean(bed12A, bed12B)
      overlap = bed12OverlapSize(bed12A, bed12B)
      ratioA = overlap.to_f / bed12A[:blockSizes].sum
      ratioB = overlap.to_f / bed12B[:blockSizes].sum
      ratio = 0 
      ratio = 2 / (1/ratioA + 1/ratioB) if (overlap > 0)
      return ratio
    end


    def isMatchingBed12(bed12A, bed12B, max_5p_diff, max_3p_diff, max_fuzzy_junc)
      return 'mismatch: chrom' if bed12A[:chrom] != bed12B[:chrom]
      return 'mismatch: strand' if bed12A[:strand] != bed12B[:strand]
      if ( bed12A[:strand] == '+' ) then
        return 'mismatch: 5p' if ( (bed12A[:start] - bed12B[:start]).abs > max_5p_diff )
        return 'mismatch: 3p' if ( (bed12A[:end] - bed12B[:end]).abs > max_3p_diff )
      else
        return 'mismatch: 3p' if ( (bed12A[:start] - bed12B[:start]).abs > max_3p_diff )
        return 'mismatch: 5p' if ( (bed12A[:end] - bed12B[:end]).abs > max_5p_diff )
      end
      return 'mismatch: blockCount' if bed12A[:blockCount] != bed12B[:blockCount] 
      return 'mismatch: blockChromStarts' if (2 .. bed12A[:blockCount]).any?{|i|
        (bed12A[:blockChromStarts][i-1] - bed12B[:blockChromStarts][i-1]).abs > max_fuzzy_junc
      }
      return 'mismatch: blockChromEnds' if (1 .. (bed12A[:blockCount] - 1)).any?{|i|
        (bed12A[:blockChromEnds][i-1] - bed12B[:blockChromEnds][i-1]).abs > max_fuzzy_junc
      }
      # added in case max_fuzzy_junc is very large, and non overalpping exons are considered (v0.4)
      return 'mismatch: blockOverlaps' if (0 .. (bed12A[:blockCount] - 1)).any?{|i|
        rA = { :start => bed12A[:blockChromStarts][i] , :end => bed12A[:blockChromEnds][i] }
        rB = { :start => bed12B[:blockChromStarts][i] , :end => bed12B[:blockChromEnds][i] }
        rangeOverlapSize(rA, rB) == 0
      }
      return 'match'
    end

    def checkRegionsAreSubset(regionsA, regionsB, max_fuzzy_junc)
      regionsA.all?{|a| 
        regionsB.any?{|b|
          ( rangeOverlapSize(a,b) > 0 ) &&
          ( ( a[:start] - b[:start] ).abs <= max_fuzzy_junc ) &&
          ( ( a[:end] - b[:end] ).abs <= max_fuzzy_junc     ) 
        }
      }
    end
    
    # return values: identical , subset , superset, or norel: ___
    def isIntronSetRelationshipBed12(bed12A, bed12B, max_5p_diff, max_3p_diff, max_fuzzy_junc)

      # ensure the same chrom, strand, and acceptable 5p and 3p differences
      return 'norel: chrom mismatch' if bed12A[:chrom] != bed12B[:chrom]
      return 'norel: strand mismatch' if bed12A[:strand] != bed12B[:strand]
      if ( bed12A[:strand] == '+' ) then
        return 'norel: 5p mismatch' if ( (bed12A[:start] - bed12B[:start]).abs > max_5p_diff )
        return 'norel: 3p mismatch' if ( (bed12A[:end] - bed12B[:end]).abs > max_3p_diff )
      else
        return 'norel: 3p mismatch' if ( (bed12A[:start] - bed12B[:start]).abs > max_3p_diff )
        return 'norel: 5p mismatch' if ( (bed12A[:end] - bed12B[:end]).abs > max_5p_diff )
      end

      # ok if no introns
      if (bed12A[:introns].length == 0) & (bed12B[:introns].length == 0) then
        if(rangeOverlapSize(bed12A, bed12B) > 0) then
          return 'identical'
        else
          return 'norel: no overlapping single exons'
        end
      end

      # ensure the leftmost exons overlap
      if rangeOverlapSize( bed12A[:exons][0], bed12B[:exons][0] ) == 0 then 
        return 'norel: no overlap of the leftmost exon' 
      end

      # ensure the rightmost exons overlap
      if rangeOverlapSize( 
        bed12A[:exons][ bed12A[:exons].length - 1 ], 
        bed12B[:exons][ bed12B[:exons].length - 1 ]
        ) == 0 then 
        return 'norel: no overlap of the rightmost exon' 
      end
      
      # check if a set if introns is a subset of the other, or a superset
      aInB = checkRegionsAreSubset( bed12A[:introns], bed12B[:introns], max_fuzzy_junc) 
      bInA = checkRegionsAreSubset( bed12B[:introns], bed12A[:introns], max_fuzzy_junc) 
      return 'identical' if aInB & bInA & (bed12A[:introns].length == bed12B[:introns].length)
      return 'subset' if aInB
      return 'superset' if bInA

      return 'norel: norel'
    end


    # return values: identical , subset , superset, or norel: ___
    def isExonSetRelationshipBed12(bed12A, bed12B, max_5p_diff, max_3p_diff, max_fuzzy_junc)

      # ensure the same chrom, strand, and acceptable 5p and 3p differences
      return 'norel: chrom mismatch' if bed12A[:chrom] != bed12B[:chrom]
      return 'norel: strand mismatch' if bed12A[:strand] != bed12B[:strand]
      if ( bed12A[:strand] == '+' ) then
        return 'norel: 5p mismatch' if ( (bed12A[:start] - bed12B[:start]).abs > max_5p_diff )
        return 'norel: 3p mismatch' if ( (bed12A[:end] - bed12B[:end]).abs > max_3p_diff )
      else
        return 'norel: 3p mismatch' if ( (bed12A[:start] - bed12B[:start]).abs > max_3p_diff )
        return 'norel: 5p mismatch' if ( (bed12A[:end] - bed12B[:end]).abs > max_5p_diff )
      end

      # ok if no introns but exon overlap
      if (bed12A[:introns].length == 0) & (bed12B[:introns].length == 0) then
        if(rangeOverlapSize(bed12A, bed12B) > 0) then
          return 'identical'
        else
          return 'norel: no overlapping single exons'
        end
      end

      # ensure the leftmost exons overlap
      if rangeOverlapSize( bed12A[:exons][0], bed12B[:exons][0] ) == 0 then 
        return 'norel: no overlap of the leftmost exon' 
      end

      # ensure the rightmost exons overlap
      if rangeOverlapSize( 
        bed12A[:exons][ bed12A[:exons].length - 1 ], 
        bed12B[:exons][ bed12B[:exons].length - 1 ]
        ) == 0 then 
        return 'norel: no overlap of the rightmost exon'
      end
      
      # check if a set if exons is a subset of the other, or a superset
      indexRangeA = 1..(bed12A[:exons].length - 2)
      indexRangeB = 1..(bed12B[:exons].length - 2)
      aInB = checkRegionsAreSubset( bed12A[:exons][indexRangeA], bed12B[:exons][indexRangeB], max_fuzzy_junc) 
      bInA = checkRegionsAreSubset( bed12B[:exons][indexRangeB], bed12A[:exons][indexRangeA], max_fuzzy_junc) 
      return 'identical' if aInB & bInA & (bed12A[:exons].length == bed12B[:exons].length)
      return 'subset' if aInB & (bed12A[:exons].length >= 2)
      return 'superset' if bInA & (bed12B[:exons].length >= 2)

      return 'norel: norel'
    end

    # depth first search, non recursive
    def dfs_inside(start, child, visited = {}, clusterId = 1)
      stack = [start]
      while stack.length > 0
        node = stack.pop
        next if visited.has_key?(node)
        visited[ node ] = clusterId
        next unless child.has_key?(node)
        child[ node ].each do |n|
          stack.push(n) unless visited.has_key?(n)
        end
      end
      return visited
    end

    def dfs(child)
      visited = {}; clusterId = 1
      child.keys.each do |n|
        if !visited.has_key?(n)
          dfs_inside(n, child, visited, clusterId)
          clusterId += 1
        end
      end
      return visited
    end

EOF
)

isoformClusters ()
{
  local max_5p_diff=$1
  local max_3p_diff=$2
  local max_fuzzy_junc=$3

  ruby -ne "
    BEGIN{ $commonCodeRuby
      # print function
      def printEntries
        bed12Set = \$entries.collect{|cols| objBed12(cols[0..11])}

        child = {};
        (0 .. bed12Set.length - 1).each do |i|
          (0 .. bed12Set.length - 1).each do |j|
            if isMatchingBed12( bed12Set[i], bed12Set[j], $max_5p_diff, $max_3p_diff, $max_fuzzy_junc ) == 'match'
              child[i] = [] unless child.has_key?( i )
              child[i].push(j)
            end
          end
        end
        visited = dfs(child)

        # print
        visited.keys.each do |n|
          clusterName = 'i' + [ \$clusterId , visited[n] ].join('.')
          puts [bed12Set[ n ][:line], clusterName ].join(\"\t\")
        end
      end

      # initialize
      \$clusterId = -1
    }
    END { printEntries }

    cols = \$_.chomp.split(\"\t\")

    if \$clusterId != cols[12]
      printEntries if \$clusterId != -1
      \$entries = []
      \$clusterId = cols[12]
    end
    \$entries.push(cols) 
  "
}


isoformClusterRep_sub ()
{
  local infile=$1
  local parallel=$2
  local max_5p_diff=$3
  local max_3p_diff=$4
  local max_fuzzy_junc=$5
  #groupBy_ops: count or sum
  local groupBy_ops=$6

  local SORT_OPT="--parallel=${parallel}"

  cat $infile \
  | isoformClusters $max_5p_diff $max_3p_diff $max_fuzzy_junc \
  > ${infile}.isoformClusters.1

  sort ${SORT_OPT} -k13,13 -k1,1 -k2,2n -k3,3n -k6,6 -k10,12 ${infile}.isoformClusters.1 \
  | groupBy -g 1,2,3,6,10,11,12,13 -c 5,4 -o ${groupBy_ops},collapse \
  > ${infile}.isoformClusters.2

  sort ${SORT_OPT} -k8,8 -k9,9nr ${infile}.isoformClusters.2 \
  | groupBy -g 8 \
      -c 1,2,3,4,5,6,7,9,10 \
      -o first,first,first,first,first,first,first,sum,collapse \
  | awk 'BEGIN{OFS="\t"}{
      clusterId=$1; chrom=$2; chromStart=$3; chromEnd=$4; strand=$5; 
      blockCount=$6; blockSizes=$7; blockStarts=$8; 
      counts=$9; clusterMembers=$10;
      print chrom, chromStart, chromEnd, clusterId, counts, strand, 
        chromStart, chromStart, "0,0,0", blockCount, blockSizes, blockStarts,
        clusterId, clusterMembers
    }'
}

isoformClusterRep ()
{
  local infile=$1
  local parallel=$2
  local max_5p_diff=$3
  local max_3p_diff=$4
  local max_fuzzy_junc=$5

  isoformClusterRep_sub $infile $parallel $max_5p_diff $max_3p_diff $max_fuzzy_junc count
}

isoformClusterRepScoreSum ()
{
  local infile=$1
  local parallel=$2
  local max_5p_diff=$3
  local max_3p_diff=$4
  local max_fuzzy_junc=$5

  isoformClusterRep_sub $infile $parallel $max_5p_diff $max_3p_diff $max_fuzzy_junc sum
}

multiGrouping ()
{
  local max_5p_diff=$1
  local max_3p_diff=$2
  local max_fuzzy_junc=$3
  local groupKeys=$4


  ruby -ne "
    BEGIN{ $commonCodeRuby

      def groupGene(bed12Set)
        rep2member = {}
        (0 .. bed12Set.length-1).each do |i|
          k = rep2member.keys.find{|j| 
            bed12OverlapSize( bed12Set[i], bed12Set[j] ) > 0
          }
          if k == nil
            rep2member[i] = [i]
          else
            rep2member[k].push(i)
          end
        end
        return rep2member
      end

      # isoforms with alternative termini (TSS or TTS)
      def groupAltT(bed12Set, max_fuzzy_junc)
        rep2member = {}
        (0 .. bed12Set.length-1).each do |i|
          k = rep2member.keys.find{|j| 
            isMatchingBed12(bed12Set[i], bed12Set[j], 1e9, 1e9, max_fuzzy_junc) == 'match'
          }
          if k == nil
            rep2member[i] = [i]
          else
            rep2member[k].push(i)
          end
        end
        return rep2member
      end

      # isoform family (side-by-side exons group)
      def groupIfam(bed12Set)
        rep2member = {}
        (0 .. bed12Set.length-1).each do |i|
          k = rep2member.keys.find{|j| 
            isMatchingBed12(bed12Set[i], bed12Set[j], 1e9, 1e9, 1e9) == 'match'
          }
          if k == nil
            rep2member[i] = [i]
          else
            rep2member[k].push(i)
          end
        end
        return rep2member
      end

      def groupStartOrEnd(bed12Set, posKey, max_diff)
        rep2member = {}
        (0 .. bed12Set.length-1).each do |i|
          k = rep2member.keys.find{|j| 
            (bed12Set[i][posKey] - bed12Set[j][posKey]).abs <= max_diff 
          }
          if k == nil
            rep2member[i] = [i]
          else
            rep2member[k].push(i)
          end
        end
        return rep2member
      end

      # exonSubsetOrSuperset (ess)
      def groupExonSubsetOrSuperset(bed12Set, max_5p_diff, max_3p_diff, max_fuzzy_junc)
        rep2member = {}
        (0 .. bed12Set.length-1).each do |i|
          k = rep2member.keys.find{|j| 
            tmp = isExonSetRelationshipBed12(bed12Set[i],bed12Set[j], max_5p_diff, max_3p_diff, max_fuzzy_junc)
            ! tmp.match('^norel')
          }
          if k == nil
            rep2member[i] = [i]
          else
            rep2member[k].push(i)
          end
        end
        return rep2member
      end

      # intronSubsetOrSuperset (iss)
      def groupIntronSubsetOrSuperset(bed12Set, max_5p_diff, max_3p_diff, max_fuzzy_junc)
        rep2member = {}
        (0 .. bed12Set.length-1).each do |i|
          k = rep2member.keys.find{|j| 
            tmp = isIntronSetRelationshipBed12(bed12Set[i],bed12Set[j], max_5p_diff, max_3p_diff, max_fuzzy_junc)
            ! tmp.match('^norel')
          }
          if k == nil
            rep2member[i] = [i]
          else
            rep2member[k].push(i)
          end
        end
        return rep2member
      end

      # exonSubsetOrSupersetAltT (essaltt)
      def groupExonSubsetOrSupersetAltT(bed12Set, max_fuzzy_junc)
        rep2member = {}
        (0 .. bed12Set.length-1).each do |i|
          k = rep2member.keys.find{|j| 
            tmp = isExonSetRelationshipBed12(bed12Set[i],bed12Set[j], 1e9, 1e9, max_fuzzy_junc)
            ! tmp.match('^norel')
          }
          if k == nil
            rep2member[i] = [i]
          else
            rep2member[k].push(i)
          end
        end
        return rep2member
      end

      # intronSubsetOrSuperset (issaltt)
      def groupIntronSubsetOrSupersetAltT(bed12Set, max_fuzzy_junc)
        rep2member = {}
        (0 .. bed12Set.length-1).each do |i|
          k = rep2member.keys.find{|j| 
            tmp = isIntronSetRelationshipBed12(bed12Set[i],bed12Set[j], 1e9, 1e9, max_fuzzy_junc)
            ! tmp.match('^norel')
          }
          if k == nil
            rep2member[i] = [i]
          else
            rep2member[k].push(i)
          end
        end
        return rep2member
      end

      # print function
      def printEntries
        bed12Set = \$entries.collect{|cols| objBed12(cols[0..11])}
        bed12Set.
          sort!{|a,b| b[:blockCount].to_i <=> a[:blockCount].to_i}.
          sort!{|a,b| b[:score].to_f <=> a[:score].to_f}

        tssKey = :start
        tssKey = :end if bed12Set[0][:strand] == '-'
        ttsKey = :end
        ttsKey = :start if bed12Set[0][:strand] == '-'

        rep2memberGene = groupGene(bed12Set)

        groups = {}
        groupKeys = '$groupKeys'
        groupKeys.split(','). each do |k|
          case k
          when 'gene'
            groups[k] = rep2memberGene
          when 'ifam'
            # isoform family
            groups[k] = groupIfam(bed12Set)
          when 'altt'
            # isoforms allowing alternative termini (TSS or TTS)
            groups[k] = groupAltT(bed12Set, $max_fuzzy_junc)
          when 'tss'
            # isoforms with sharing the same TSS
            groups[k] = groupStartOrEnd(bed12Set,tssKey,$max_5p_diff)
          when 'tts'
            # isoforms with sharing the same TTS
            groups[k] = groupStartOrEnd(bed12Set,ttsKey,$max_3p_diff)
          when 'ess'
            # isoforms with exon subset or superset to the representative
            groups[k] = groupExonSubsetOrSuperset(bed12Set, $max_5p_diff, $max_3p_diff, $max_fuzzy_junc)
          when 'iss'
            # isoforms with intron subset or superset to the representative
            groups[k] = groupIntronSubsetOrSuperset(bed12Set, $max_5p_diff, $max_3p_diff, $max_fuzzy_junc)
          when 'essaltt'
            # ESS, allowing alternative termini
            groups[k] = groupExonSubsetOrSupersetAltT(bed12Set, $max_fuzzy_junc)
          when 'issaltt'
            # ISS, allowing alternative termini
            groups[k] = groupIntronSubsetOrSupersetAltT(bed12Set, $max_fuzzy_junc)
          end
        end
        
        groups_rev = {}
        groups.keys.each do |k|
          groups_rev[k] = groups[k].keys.collect{|a| groups[k][a].collect{|b| [b,a]} }.flatten(1).to_h
        end

        # print per gene group
        rep2memberGene.keys.each do |i|

          rep2memberGene[i].each do |j|
            strArray = groups.keys.collect do |k|
              # prefix - M: member, R: representative
              str = 'M:'
              str = 'R:' if groups_rev[k][j] == j
              str += k.to_s + ':' + bed12Set[ groups_rev[k] [j] ][:name]

              if k == 'ess' or k == 'essaltt'
                v = isExonSetRelationshipBed12( bed12Set[j], bed12Set[ groups_rev[k] [j] ], 1e9, 1e9, $max_fuzzy_junc)
                v = 'exon_skip' if v == 'subset'
                v = 'exon_inclusion' if v == 'superset'
                v = 'exon_consistent' if v == 'identical'
                str += ':' + v
              end

              if k == 'iss' or k == 'issaltt'
                v = isIntronSetRelationshipBed12( bed12Set[j], bed12Set[ groups_rev[k] [j] ], 1e9, 1e9, $max_fuzzy_junc)
                v = 'intron_retention' if v == 'subset'
                v = 'intron_additional' if v == 'superset'
                v = 'intron_consistent' if v == 'identical'
                str += ':' + v
              end

              str
            end
            puts bed12Set[j][:line] + \"\t\" + strArray.join(',')
          end
        end

      end

      # initialize
      \$clusterId = -1
    }
    END { printEntries }

    cols = \$_.chomp.split(\"\t\")

    if \$clusterId != cols[12]
      printEntries if \$clusterId != -1
      \$entries = []
      \$clusterId = cols[12]
    end
    \$entries.push(cols) 
  "
}

splitBed12PlsClusterIdByClusterId () 
{
  local prefix=$1
  local n=$2

  awk --assign prefix=$prefix --assign n=$n 'BEGIN{OFS="\t"}{
    print > prefix ($13 % n) ".bed12"
  }'
}


# input: bed12
# output: bed12Detail (bed12 + clusterId + members; score indicates the counts)
cmd_collapseTranscripts()
{
  max_5p_diff=100
  max_3p_diff=100
  max_fuzzy_junc=5
  parallel=10

  ### handle options
  while getopts i:5:3:j:p:h opt
  do
    case ${opt} in
    i) infile=${OPTARG};;
    5) max_5p_diff=${OPTARG};;
    3) max_3p_diff=${OPTARG};;
    j) max_fuzzy_junc=${OPTARG};;
    p) parallel=${OPTARG};;
    *) usage;;
    esac
  done
  SORT_OPT="--parallel=${parallel}"
  if [ ! -n "${infile-}" ]; then usage; fi

  gunzip -c ${infile} \
  | bedtools cluster -s -i stdin \
  | splitBed12PlsClusterIdByClusterId ${tmpdir}/split. $parallel

  for X in ${tmpdir}/split.*.bed12
  do
    isoformClusterRep $X $parallel $max_5p_diff $max_3p_diff $max_fuzzy_junc \
    > ${X}.isoformClusterRep.out &
  done
  
  wait

  cat ${tmpdir}/split.*.isoformClusterRep.out \
  > ${tmpdir}/merge.isoformClusterRep.out

  sort ${SORT_OPT} -k1,1 -k2,2n ${tmpdir}/merge.isoformClusterRep.out
}

# input: bed12
# output: bed12Detail (bed12 + clusterId + members; score indicates the sum of original scores)
cmd_mergeIsoforms()
{
  max_5p_diff=100
  max_3p_diff=100
  max_fuzzy_junc=5
  parallel=10

  ### handle options
  while getopts i:5:3:j:p:h opt
  do
    case ${opt} in
    i) infile=${OPTARG};;
    5) max_5p_diff=${OPTARG};;
    3) max_3p_diff=${OPTARG};;
    j) max_fuzzy_junc=${OPTARG};;
    p) parallel=${OPTARG};;
    *) usage;;
    esac
  done
  SORT_OPT="--parallel=${parallel}"
  if [ ! -n "${infile-}" ]; then usage; fi

  gunzip -c ${infile} \
  | bedtools cluster -s -i stdin \
  | splitBed12PlsClusterIdByClusterId ${tmpdir}/split. $parallel

  for X in ${tmpdir}/split.*.bed12
  do
    isoformClusterRepScoreSum $X $parallel $max_5p_diff $max_3p_diff $max_fuzzy_junc \
    > ${X}.isoformClusterRep.out &
  done
  
  wait

  cat ${tmpdir}/split.*.isoformClusterRep.out \
  > ${tmpdir}/merge.isoformClusterRep.out

  sort ${SORT_OPT} -k1,1 -k2,2n ${tmpdir}/merge.isoformClusterRep.out
}


# output: bed12Pls2 (bed12 + counts + assigned transcript)
cmd_assignTranscriptsToRef()
{
  max_5p_diff=100
  max_3p_diff=100
  max_fuzzy_junc=5
  parallel=10
  fraction=0.8
  skip1024=no

  ### handle options
  while getopts i:r:j:5:3:p:f:x:h opt
  do
    case ${opt} in
    i) infile=${OPTARG};;
    r) reffile=${OPTARG};;
    5) max_5p_diff=${OPTARG};;
    3) max_3p_diff=${OPTARG};;
    j) max_fuzzy_junc=${OPTARG};;
    p) parallel=${OPTARG};;
    f) fraction=${OPTARG};;
    x) skip1024=${OPTARG};;
    *) usage;;
    esac
  done
  SORT_OPT="--parallel=${parallel}"
  if [ ! -n "${infile-}" ]; then usage; fi

  # length (1024 bytes) filter is included as a workaround for a bug in intersectBed 
  if [ "${skip1024}" == "no" ]; then
    gunzip -c ${infile}  | cut -f 1-12 | sort -k1,1 -k2,2n \
    > ${tmpdir}/infile.bed12

    gunzip -c ${reffile} | sort -k1,1 -k2,2n \
    > ${tmpdir}/reffile.bed12
  else
    gunzip -c ${infile}  | cut -f 1-12 | sort -k1,1 -k2,2n \
    | awk '{if(length($0)<1024){print} }' \
    > ${tmpdir}/infile.bed12

    gunzip -c ${reffile} | sort -k1,1 -k2,2n \
    | awk '{if(length($0)<1024){print} }' \
    > ${tmpdir}/reffile.bed12
  fi

  sort ${SORT_OPT} -k4,4 ${tmpdir}/reffile.bed12 > ${tmpdir}/reffile.bed12.sortedByName

  intersectBed -r -f ${fraction} -s -sorted -wa -wb -a ${tmpdir}/infile.bed12 -b ${tmpdir}/reffile.bed12  \
  | gzip -c > ${tmpdir}/intersect.bed12_bed12.gz

  lines=$( gunzip -c ${tmpdir}/intersect.bed12_bed12.gz | wc -l)
  if [ $lines -eq 0 ]; then
    cat ${tmpdir}/reffile.bed12.sortedByName \
    | awk 'BEGIN{OFS="\t"}{ print $0, 0, "NA"}'
    exit 0
  fi

  gunzip -c ${tmpdir}/intersect.bed12_bed12.gz \
  | split --number r/${parallel} --additional-suffix=.bed12_bed12 --filter='gzip > $FILE.gz' \
    - ${tmpdir}/intersect.split.

  rm -f ${tmpdir}/intersect.bed12_bed12.gz

  for X in ${tmpdir}/intersect.split.*.bed12_bed12.gz
  do
    gunzip -c $X | ruby -ne "
      BEGIN{ $commonCodeRuby }
      cols = \$_.chomp.split(\"\t\")
      bed12A = objBed12(cols[0..11])
      bed12B = objBed12(cols[12..23])
      next if isMatchingBed12(bed12A, bed12B, $max_5p_diff, $max_3p_diff, $max_fuzzy_junc) != 'match'
      puts [ 
          bed12A[:name] , 
          bed12B[:name] , 
          bed12OverlapFractionHarmonicMean(bed12A, bed12B)
        ].join(\"\t\")
    " | gzip -c > ${X}.txt.gz &
  done

  wait 

  gunzip -c ${tmpdir}/intersect.split.*.bed12_bed12.gz.txt.gz \
  | sort ${SORT_OPT} -k1,1 -k3,3nr \
  | groupBy -g 1 -c 2,3 -o first \
  | sort ${SORT_OPT} -k2,2 \
  | groupBy -g 2 -c 1,1 -o count,collapse \
  | join -t $'\t' -e 0 -a 1 -1 4 -2 1 -o 1.4,2.2,2.3 ${tmpdir}/reffile.bed12.sortedByName - \
  | awk 'BEGIN{OFS="\t"}{if ($2 == 0){$3 = "NA"}; print}' \
  | join -t $'\t' -a 1 -1 4 -2 1 ${tmpdir}/reffile.bed12.sortedByName - \
  | awk 'BEGIN{OFS="\t"}{name=$1;$1=$2;$2=$3;$3=$4;$4=name;print}'
}


cmd_unAssignedTranscripts()
{
  max_5p_diff=100
  max_3p_diff=100
  max_fuzzy_junc=5
  parallel=10
  fraction=0.8
  skip1024=no

  ### handle options
  while getopts i:r:j:5:3:p:f:x:h opt
  do
    case ${opt} in
    i) infile=${OPTARG};;
    r) reffile=${OPTARG};;
    5) max_5p_diff=${OPTARG};;
    3) max_3p_diff=${OPTARG};;
    j) max_fuzzy_junc=${OPTARG};;
    p) parallel=${OPTARG};;
    f) fraction=${OPTARG};;
    x) skip1024=${OPTARG};;
    *) usage;;
    esac
  done
  SORT_OPT="--parallel=${parallel}"
  if [ ! -n "${infile-}" ]; then usage; fi

  # length (1024 bytes) filter is included as a workaround for a bug in intersectBed 
  if [ "${skip1024}" == "no" ]; then
    gunzip -c ${infile}  | cut -f 1-12 | sort -k1,1 -k2,2n \
    > ${tmpdir}/infile.bed12

    gunzip -c ${reffile} | sort -k1,1 -k2,2n \
    > ${tmpdir}/reffile.bed12
  else
    gunzip -c ${infile}  | cut -f 1-12 | sort -k1,1 -k2,2n \
    | awk '{if(length($0)<1024){print} }' \
    > ${tmpdir}/infile.bed12

    gunzip -c ${reffile} | sort -k1,1 -k2,2n \
    | awk '{if(length($0)<1024){print} }' \
    > ${tmpdir}/reffile.bed12
  fi

  sort ${SORT_OPT} -k4,4 ${tmpdir}/infile.bed12 > ${tmpdir}/infile.bed12.sortedByName
  sort ${SORT_OPT} -k4,4 ${tmpdir}/reffile.bed12 > ${tmpdir}/reffile.bed12.sortedByName

  intersectBed -r -f ${fraction} -s -sorted -wa -wb -a ${tmpdir}/infile.bed12 -b ${tmpdir}/reffile.bed12 \
  | ruby -ne "
    BEGIN{ $commonCodeRuby }
    cols = \$_.chomp.split(\"\t\")
    bed12A = objBed12(cols[0..11])
    bed12B = objBed12(cols[12..23])
    next if isMatchingBed12(bed12A, bed12B, $max_5p_diff, $max_3p_diff, $max_fuzzy_junc) != 'match'
    puts bed12A[:name]
  " \
  | sort ${SORT_OPT} \
  | uniq \
  | join -t $'\t' -v 1 -1 4 -2 1 ${tmpdir}/infile.bed12.sortedByName - \
  | awk 'BEGIN{OFS="\t"}{name=$1;$1=$2;$2=$3;$3=$4;$4=name;print}'
}

# output: bed12Detail (bed12 + id + grouping info.)
cmd_multigroup()
{
  max_5p_diff=100
  max_3p_diff=100
  max_fuzzy_junc=5
  parallel=10
  scoreRecalc=no
  groupKeys='gene,ifam,altt,tss,tts,essaltt,issaltt'


  ### handle options
  while getopts i:5:3:j:p:r:g:h opt
  do
    case ${opt} in
    i) infile=${OPTARG};;
    5) max_5p_diff=${OPTARG};;
    3) max_3p_diff=${OPTARG};;
    j) max_fuzzy_junc=${OPTARG};;
    p) parallel=${OPTARG};;
    r) scoreRecalc=${OPTARG};;
    g) groupKeys=${OPTARG};;
    *) usage;;
    esac
  done
  SORT_OPT="--parallel=${parallel}"
  if [ ! -n "${infile-}" ]; then usage; fi

  gunzip -c ${infile} \
  | cut -f 1-12 \
  > ${tmpdir}/infile.bed12

  # score recalculation as log2( reads per billion ) + log2( exon_count )
  if [ "${scoreRecalc}" == "yes" ]; then
    total=$( cat ${tmpdir}/infile.bed12 | awk '{total += $5} END{print total}'  )
    cat ${tmpdir}/infile.bed12 \
    | awk --assign total=$total 'BEGIN{OFS="\t"}{
      rpb = $5 / total * 1e9
      $5 = log(rpb)/log(2) + log($10)/log(2)
      print
    }' \
    > ${tmpdir}/infile.bed12.tmp
    mv -f ${tmpdir}/infile.bed12.tmp ${tmpdir}/infile.bed12
  fi

  cat ${tmpdir}/infile.bed12 \
  | bedtools cluster -s -i stdin \
  | multiGrouping $max_5p_diff $max_3p_diff $max_fuzzy_junc $groupKeys \
  | awk 'BEGIN{OFS="\t"}{$14 = $13; $13 = $4; print}' 


  #| awk 'BEGIN{OFS="\t"}{$4 = $4 "," $13; print}' | cut -f 1-12
  #| awk 'BEGIN{OFS="\t"}{
  #    name = $4 "," $13 ",score:" $5
  #    color = "191,191,191"; score = 1;
  #    if (match($13,"isoG:rep")>0) {color = "194,214,236"; score = 2}
  #    if (match($13,"locG:rep")>0) {color = "66,115,177" ; score = 3}
  #    $4 = name; $5 = score; $9 = color;
  #    print
  #  }' \
  #| cut -f 1-12 
}


cmd_reportDetailsAndRelationship ()
{

  ruby -ne "
    BEGIN{ $commonCodeRuby
      # print function
      def printEntries
        bed12Set = \$entries.collect{|cols| objBed12(cols[0..11])}
        pp bed12Set
      end
      # initialize
      \$entries = []
    }
    END { printEntries }

    cols = \$_.chomp.split(\"\t\")
    \$entries.push(cols) 
  "
}



case "${1:-}" in
  collapse*)
    shift;
    cmd_collapseTranscripts "$@"
    ;;
  assign*)
    shift;
    cmd_assignTranscriptsToRef "$@"
    ;;
  unassigned*)
    shift;
    cmd_unAssignedTranscripts "$@"
    ;;
  merge*)
    shift;
    cmd_mergeIsoforms "$@"
    ;;
  multigroup*)
    shift;
    cmd_multigroup "$@"
    ;;
  *)
    usage
    ;;
esac
