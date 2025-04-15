#!/bin/sh

usage()
{
  cat <<EOF

Filter cDNA algnments.

  cat INFILE.bam \
  | $0 [-c min_aln_coverage(0.99)] [-i min_aln_identity(0.95)] [-q mapping quality(20)] [-I max_insert_len(20)]

The input alignments require mapping by minimap2
with the option "--eqx" and "-x splice".

"--eqx" is for using "=" and "X" as CIGAR operator instead of "M", and
"-x splice" is to distinguish intron and deletion ("N" and "D" in CIGAR).

EOF
  exit 1
}

mapQ=20
min_aln_coverage=0.99
min_aln_identity=0.95
max_insert_len=20

# min aln covearge, non terminal Ns
min_aln_coverage_ntN=0.99

### handle options
while getopts c:C:i:I:q:h opt
do
  case ${opt} in
  c) min_aln_coverage=${OPTARG};;
  C) min_aln_coverage_ntN=${OPTARG};;
  i) min_aln_identity=${OPTARG};;
  I) max_insert_len=${OPTARG};;
  q) mapQ=${OPTARG};;
  *) usage;;
  esac
done


samtools view -q ${mapQ} -h - \
| awk \
    --assign min_aln_coverage=$min_aln_coverage \
    --assign min_aln_coverage_ntN=$min_aln_coverage_ntN \
    --assign min_aln_identity=$min_aln_identity \
    --assign max_insert_len=$max_insert_len \
  'BEGIN{OFS="\t"}{
    if (match($_,"^@")) {print; next}

    # init
    cigar = $6
    matchOrSubNum = 0;
    identicalNum = 0;
    insNum = 0;
    delNum = 0;
    insertMax = 0;

    # parse
    str = cigar;
    while ( match(str,"([0-9]+)([A-Z=]+)",a) )
    {
      str = substr(str, RSTART + RLENGTH)
      if (match(a[2],"^[M|=|X]$")) { matchOrSubNum += a[1]  }
      if (match(a[2],"^=$")) { identicalNum += a[1] }
      if (match(a[2],"^D$")) { delNum += a[1] } # as N means intron by minimap2 -x splice
      if (match(a[2],"^I$")) { insNum += a[1] }
      if (match(a[2],"^I$")) { if (insertMax < a[1] ) {insertMax = a[1]}  }
    }

    # length of the sequence
    len = length($10)

    # length of the sequence, non terminal Ns
    len_ntN = len
    if ( match($10, "^N+") > 0 ) { len_ntN = len_ntN - RLENGTH};
    if ( match($10, "N+$") > 0 ) { len_ntN = len_ntN - RLENGTH};

    # calc
    alnCoverage = (matchOrSubNum + insNum) / len
    alnCoverage_ntN = (matchOrSubNum + insNum) / len_ntN
    alnIdentity = identicalNum / ( matchOrSubNum + insNum + delNum)

    # print for debug
    #print alnCoverage, alnIdentity, matchOrSubNum, identicalNum, insNum, delNum, insertMax, cigar

    # judge
    if ( alnCoverage < min_aln_coverage ) {next}
    if ( alnCoverage_ntN < min_aln_coverage_ntN ) {next}
    if ( alnIdentity < min_aln_identity ) {next}
    if ( insertMax   > max_insert_len   ) {next}
    print
  }' \
| samtools view -b -
