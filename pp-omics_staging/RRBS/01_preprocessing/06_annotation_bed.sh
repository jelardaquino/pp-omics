#!/bin/bash
# BED12 transcript model (Ensembl mRatBN7.2 release 109) for genomation::readTranscriptFeatures,
# used for the promoter/exon/intron/intergenic annotation.
set -euo pipefail
wget http://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64/gtfToGenePred
wget http://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64/genePredToBed
chmod +x gtfToGenePred genePredToBed
./gtfToGenePred Rattus_norvegicus.mRatBN7.2.109v2.gtf Rattus_norvegicus.mRatBN7.2.109v2.genePred
./genePredToBed Rattus_norvegicus.mRatBN7.2.109v2.genePred Rattus_norvegicus.mRatBN7.2.109v2.bed12
sort -k1,1 -k2,2n Rattus_norvegicus.mRatBN7.2.109v2.bed12 > Rattus_norvegicus.mRatBN7.2.109v2.sorted.bed
