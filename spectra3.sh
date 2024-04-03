#!/usr/bin/env bash


export PATH=~/opt/bedtools2-v2.30.0-8cae39ef/bin:$PATH


usage()
{
  cat <<EOF

Description
---
$0 is a utility to handle long read RNA-seq data. The following operations are implemented:

1. Collapse mapped reads into isoforms
2. Merge isoforms
3. Group isoforms into isogroup and locus group.
4. Annotate isoforms by reference gene models
5. Assign reads to isoforms

It is desinged primarily for __complete length__ RNA-seq data, and picks up representative
structures within the input reads, rather than performing isoform assembly. 
Entire structure of the collapsed results are supported by some of the input reads.
Isoform aggregation selects representative structures among the input.

The condition of the reads or isoforms that are collapsed, aggregated, annotated,
and assigned (1,2,4,5) is the concordance of the exon/intron structures allowing only
a specified differences in junctionn boundaries (-j option), 5'-ends (-5) and 3'-ends (-3).

Exonic isoform group refers to a set of isoforms where the exons are subset (exon skipping)
or superset (exon inclusion) of its representative's. Intronic isoform group refers to a set
of isoforms where the introns are subset (likely intron retention) or superset (likely
template switching in RT) of its representative's. Isogroup (or isoform group) (3) refers
a set of isoforms belonging to either exonic or intronic isoform group.

Locus group (3) is also a set of isoforms at anoter level, where the exons overlap with
each other. Highly expressed, adjacent, non-overlapping isoforms kept separate even if 
a limited number of read throughs are found. These groupings are based on progressive
isoform clustering in order of the isoform abundance (expression).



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

collapse trasncripts into isoforms

  $0 collapse -i READS.bed12.gz 
  $0 collapseTranscript -i READS.bed12.gz 


merge isoforms

  $0 merge -i ISOFORM.bed12.gz
  $0 mergeIsoforms -i ISOFORM.bed12.gz


group isoforms into intronic isogroup and locus group

  $0 isogroup -i ISOFORMS.bed12.gz


assign transcripts to the reference isoforms.
printing the reference isoform with assigned counts and trasncripts

  $0 assign -i READS.bed12.gz -r REFERENCE.bed12.gz
  $0 assignTranscript -i READS.bed12.gz -r REFERENCE.bed12.gz

  ("-x yes" to skip entries with more than 1024 bytes, as a workaround for the bedtools' issue)


print transcripts unassigned to the reference isoforms

  $0 unassigned -i READS.bed12.gz -r REFERENCE.bed12.gz
  $0 unassignedTranscript -i READS.bed12.gz -r REFERENCE.bed12.gz

  ("-x yes" to skip entries with more than 1024 bytes, as a workaround for the bedtools' issue)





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
    

    def isIntronicIsogroupBed12(bed12A, bed12B, max_5p_diff, max_3p_diff, max_fuzzy_junc)

      # ensure the same chrom, strand, and acceptable 5p and 3p differences
      return 'mismatch: chrom' if bed12A[:chrom] != bed12B[:chrom]
      return 'mismatch: strand' if bed12A[:strand] != bed12B[:strand]
      if ( bed12A[:strand] == '+' ) then
        return 'mismatch: 5p' if ( (bed12A[:start] - bed12B[:start]).abs > max_5p_diff )
        return 'mismatch: 3p' if ( (bed12A[:end] - bed12B[:end]).abs > max_3p_diff )
      else
        return 'mismatch: 3p' if ( (bed12A[:start] - bed12B[:start]).abs > max_3p_diff )
        return 'mismatch: 5p' if ( (bed12A[:end] - bed12B[:end]).abs > max_5p_diff )
      end

      # ok if no introns
      if (bed12A[:introns].length == 0) & (bed12B[:introns].length == 0) then
        if(rangeOverlapSize(bed12A, bed12B) > 0) then
          return 'isogroup'
        else
          return 'mismatch: no overlapping single exons'
        end
      end


      # ensure the leftmost exons overlap
      if rangeOverlapSize( bed12A[:exons][0], bed12B[:exons][0] ) == 0 then 
        return 'mismatch: no overlap of the leftmost exon' 
      end

      # ensure the rightmost exons overlap
      if rangeOverlapSize( 
        bed12A[:exons][ bed12A[:exons].length - 1 ], 
        bed12B[:exons][ bed12B[:exons].length - 1 ]
        ) == 0 then 
        return 'mismatch: no overlap of the rightmost exon' 
      end
      
      # check if a set if introns is a subset of the other, or a superset
      return 'isogroup' if checkRegionsAreSubset( bed12A[:introns], bed12B[:introns], max_fuzzy_junc) 
      return 'isogroup' if checkRegionsAreSubset( bed12B[:introns], bed12A[:introns], max_fuzzy_junc) 

      return 'mismatch: no_isogroup'
    end


    def isExonicIsogroupBed12(bed12A, bed12B, max_5p_diff, max_3p_diff, max_fuzzy_junc)

      # ensure the same chrom, strand, and acceptable 5p and 3p differences
      return 'mismatch: chrom' if bed12A[:chrom] != bed12B[:chrom]
      return 'mismatch: strand' if bed12A[:strand] != bed12B[:strand]
      if ( bed12A[:strand] == '+' ) then
        return 'mismatch: 5p' if ( (bed12A[:start] - bed12B[:start]).abs > max_5p_diff )
        return 'mismatch: 3p' if ( (bed12A[:end] - bed12B[:end]).abs > max_3p_diff )
      else
        return 'mismatch: 3p' if ( (bed12A[:start] - bed12B[:start]).abs > max_3p_diff )
        return 'mismatch: 5p' if ( (bed12A[:end] - bed12B[:end]).abs > max_5p_diff )
      end

      # ok if no introns
      if (bed12A[:introns].length == 0) & (bed12B[:introns].length == 0) then
        if(rangeOverlapSize(bed12A, bed12B) > 0) then
          return 'isogroup'
        else
          return 'mismatch: no overlapping single exons'
        end
      end

      # ensure the leftmost exons overlap
      if rangeOverlapSize( bed12A[:exons][0], bed12B[:exons][0] ) == 0 then 
        return 'mismatch: no overlap of the leftmost exon' 
      end

      # ensure the rightmost exons overlap
      if rangeOverlapSize( 
        bed12A[:exons][ bed12A[:exons].length - 1 ], 
        bed12B[:exons][ bed12B[:exons].length - 1 ]
        ) == 0 then 
        return 'mismatch: no overlap of the rightmost exon'
      end
      
      # check if a set if exons is a subset of the other, or a superset
      return 'isogroup' if checkRegionsAreSubset( bed12A[:exons], bed12B[:exons], max_fuzzy_junc) 
      return 'isogroup' if checkRegionsAreSubset( bed12B[:exons], bed12A[:exons], max_fuzzy_junc) 

      return 'mismatch: no_isogroup'
    end

    def isIsogroupBed12(bed12A, bed12B, max_5p_diff, max_3p_diff, max_fuzzy_junc)
      return "isogroup" if isIntronicIsogroupBed12(bed12A, bed12B, max_5p_diff, max_3p_diff, max_fuzzy_junc) == 'isogroup'
      return "isogroup" if isExonicIsogroupBed12(bed12A, bed12B, max_5p_diff, max_3p_diff, max_fuzzy_junc) == 'isogroup'
      return "no_qisogroup"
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

isoGrouping ()
{
  local max_5p_diff=$1
  local max_3p_diff=$2
  local max_fuzzy_junc=$3


  ruby -ne "
    BEGIN{ $commonCodeRuby
      # print function
      def printEntries
        bed12Set = \$entries.collect{|cols| objBed12(cols[0..11])}
        bed12Set.
          sort!{|a,b| b[:blockCount].to_i <=> a[:blockCount].to_i}.
          sort!{|a,b| b[:score].to_f <=> a[:score].to_f}

        # find representative for each entry 'i'
        rep2member = {}
        (0 .. bed12Set.length-1).each do |i|

          ## find representative as 'k', which 'i' belongs to 

	        # belong to existing isogroup, in comparison with higher scoring isoforms
          #k = (0 .. (i-1)).find{|j| 
          #  isIsogroupBed12(bed12Set[i],bed12Set[j],$max_5p_diff, $max_3p_diff, $max_fuzzy_junc) == 'isogroup' 
          #}

	        # belong to existing isogroup, in comparison with existing isoforms (from v0.3)
          # Note: the key order of Hash is guranteed in ruby 
          k = rep2member.keys.find{|j| 
            isIsogroupBed12(bed12Set[i],bed12Set[j],$max_5p_diff, $max_3p_diff, $max_fuzzy_junc) == 'isogroup' 
          }

          if k == nil
            # if no representtive found, 'i' become a representative by itself.
            rep2member[i] = []
          else
            if rep2member.key?(k)
              # if 'i' belongs to 'k', register 'i' as its member.
              rep2member[k].push(i)
            else
              # if 'i' belongs to 'k', but 'k' is not a representative,
              # find k's representative and register 'i' as its member.
              rep2member[ rep2member.keys.find{|p| rep2member[p].include?(k) } ].push(i)
            end
          end
        end

        # find representative for each entry 'i' <<< for gene/locus >>>
        rep2memberG = {}; rep2memberGrev = {};
        (0 .. bed12Set.length-1).each do |i|
          # find representative as 'k', which 'i' belongs to 

	        # belong to existing locus, when overlapping higher scoring isoforms
          #k = (0 .. (i-1)).find{|j| 
          #  bed12OverlapSize( bed12Set[i], bed12Set[j] ) > 0
          #}

	        # belong to existing locus, when overlapping exisiting representatives (from v0.2)
          # Note: the key order of Hash is guranteed in ruby 
          k = rep2memberG.keys.find{|j| 
            bed12OverlapSize( bed12Set[i], bed12Set[j] ) > 0
          }

          if k == nil
            # if no representtive found, 'i' become a representative by itself.
            rep2memberG[i] = []
          else
            if rep2memberG.key?(k)
              # if 'i' belongs to 'k', register 'i' as its member.
              rep2memberG[k].push(i)
            else
              # if 'i' belongs to 'k', but 'k' is not a representative,
              # find k's representative and register 'i' as its member.
              rep2memberG[ rep2memberG.keys.find{|p| rep2memberG[p].include?(k) } ].push(i)
            end
          end
        end
        rep2memberG.keys.each do |i|
          rep2memberGrev[i] = i
          rep2memberG[i].each do |j|
            rep2memberGrev[j] = i
          end
        end

        # print per isoGrep
        rep2member.keys.each do |i|
          # print members first
          rep2member[i].each do |j|
            iso = 'isoG:belongTo:' + bed12Set[i][:name]
            loctype = 'locG:belongTo:loc'
            loctype = 'locG:rep:loc' if rep2memberGrev[j] == j
            loc = loctype + \$clusterId.to_s + '.' + rep2memberGrev[j].to_s
            puts bed12Set[j][:line] + \"\t\" + iso + ',' + loc
          end
	        # print isoG rep
	        aggScore = bed12Set[i][:score].to_f
          aggScore += rep2member[i].collect{|j| bed12Set[j][:score].to_f}.sum
          iso = 'isoG:rep:' + bed12Set[i][:name]
          loctype = 'locG:belongTo:loc'
          loctype = 'locG:rep:loc' if rep2memberGrev[i] == i
          loc = loctype + \$clusterId.to_s + '.' + rep2memberGrev[i].to_s
          puts bed12Set[i][:line] + \"\t\" + iso + ',' + loc + ',aggScore=' + aggScore.to_s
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
  > ${tmpdir}/intersect.bed12_bed12

  split --number l/${parallel} --additional-suffix=.bed12_bed12 \
    ${tmpdir}/intersect.bed12_bed12 ${tmpdir}/intersect.split.
  for X in ${tmpdir}/intersect.split.*.bed12_bed12
  do
    cat $X | ruby -ne "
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
  rm -f ${tmpdir}/intersect.bed12_bed12 

  gunzip -c ${tmpdir}/intersect.split.*.bed12_bed12.txt.gz \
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
  skip1024=no

  ### handle options
  while getopts i:r:j:5:3:p:x:h opt
  do
    case ${opt} in
    i) infile=${OPTARG};;
    r) reffile=${OPTARG};;
    5) max_5p_diff=${OPTARG};;
    3) max_3p_diff=${OPTARG};;
    j) max_fuzzy_junc=${OPTARG};;
    p) parallel=${OPTARG};;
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

  intersectBed -s -sorted -wa -wb -a ${tmpdir}/infile.bed12 -b ${tmpdir}/reffile.bed12 \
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


cmd_isogroup()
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
  | cut -f 1-12 \
  | bedtools cluster -s -i stdin \
  | isoGrouping $max_5p_diff $max_3p_diff $max_fuzzy_junc \
  | awk 'BEGIN{OFS="\t"}{
      name = $4 "," $13 ",score:" $5
      color = "191,191,191"; score = 1;
      if (match($13,"isoG:rep")>0) {color = "194,214,236"; score = 2}
      if (match($13,"locG:rep")>0) {color = "66,115,177" ; score = 3}
      $4 = name; $5 = score; $9 = color;
      print
    }' \
  | cut -f 1-12 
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
  isogroup)
    shift;
    cmd_isogroup "$@"
    ;;
  *)
    usage
    ;;
esac
