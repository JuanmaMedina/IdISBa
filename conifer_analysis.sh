#!/bin/bash

echo "Activating Conifer environment with 2.7 interpreter"
source activate conifer

# 0. Generate sorted .bam and .bai from the samples and place them in the same folder as the original .bams

echo ""

echo "PARALLEL ANALYSIS OF HS AND PGP CLUSTER SEPARATELY"

echo ""

echo "Step 1: RPKM calculations..."

# 1. Calculate RPKM values for each exon/targeted region in the samples (.bam)
# RPKM = 10**9 * (number of reads aligning to exon) / (total number of reads in library * exon length in bases)
# The probes.txt file contains 194,080 chr/st/end/gene coordinates (exons in the exome capture)
# Each .rpkm.txt output file has the coverage measured in RPKM units for each of these 194,080 exons
# .rpkm.txt format (3 columns): probeID | readcount | rpkm

echo ""

echo "RPKM for HS cluster..."

for FILE in ~/Almacen/seq/familias_cardio_SEQ/WES/familia_{1,2,3,4,5}/*_sorted.bam

do echo "Calculating RPKM for targeted regions in exome $FILE..."

	python ~/Almacen/software/conifer_v0.2.2/conifer.py rpkm --probes ~/Almacen/software/conifer_v0.2.2/probes.txt \
	--input $FILE --output "$(basename "$FILE" _sorted.bam)_HS_rpkm.txt"
done

echo ""

#echo "RPKM for PGP cluster..."

#for FILE in ~/Almacen/seq/familias_cardio_SEQ/WES/familia_{12,13}/*_sorted.bam

#do echo "Calculating RPKM for targeted regions in exome $FILE..."

#	python ~/Almacen/software/conifer_v0.2.2/conifer.py rpkm --probes ~/Almacen/software/conifer_v0.2.2/probes.txt \
#	--input $FILE --output "$(basename "$FILE" _sorted.bam)_PGP_rpkm.txt"
#done

echo ""

# NB!
# Possible harmless error:
# "RuntimeWarning: invalid value encountered in divide"
# This means that there are 0-length exons in the file. These will be removed later on, so no problem.

# Move all RPKM files to analyze in a CoNIFER experiment alone into a single directory.
# Samples with median RPKM < 1 will be excluded (tagged as improperly or failed targeted)

#mkdir rpkm_HS_dir rpkm_PGP_dir
#mv *HS_rpkm.txt rpkm_HS_dir
#mv *PGP_rpkm.txt rpkm_PGP_dir

echo "Step 2: Normalize RPKM and store SVD-ZRPKM in .hdf5..."

# 2. Convert RPKM values for all samples in SVD-ZRPKM values which are stored in a single unified conifer data file (.hdf5)
# RPKM values are transformed into standardized z-scores (ZRPKM values) based on the mean and SD of each exon across all
# samples, and are then organized into an exon-by-sample matrix X

# Perform SVD on X to extract the singular values (SVs) that contain the relative amount of contributed
# variance from each component. Identify experimental noise from a scree plot of these SVs. I.e, given
# that we expect biological variation (in the form of rare CNVs as well as common CNPs) to be a minor
# contributor to the overall variance of X, the basis of the algorithm is built on eliminating the strongest
# components (based on the inflection point of the scree plot). X is recalculated without these components
# to define the SVD-ZRPKM values.

#python ~/Almacen/software/conifer_v0.2.2/conifer.py analyze --probes ~/Almacen/software/conifer_v0.2.2/probes.txt \
#--rpkm_dir rpkm_HS_dir --output ./rpkm_HS.hdf5 --svd 3 --min_rpkm 1.00

#python ~/Almacen/software/conifer_v0.2.2/conifer.py analyze --probes ~/Almacen/software/conifer_v0.2.2/probes.txt \
#--rpkm_dir rpkm_PGP_dir --output ./rpkm_PGP.hdf5 --svd 3 --min_rpkm 1.00

echo ""

# At this point, all probes that have a median RPKM < 1 across all samples are removed, as these probes are
# likely failed or improperly targeted (in the original paper, authors removed ~4000 probes from the 194.080
# targets) -> --min_rpkm

# Remove SVD components based on the inflection point of the scree plot to eliminate bad samples -> -- svd

# BUG in source code:
# Change in line 142 to adjust Numpy numeration
# https://github.com/alexandrebouchard/conifer/issues/26

echo "Step 3: CNV calling based on SVD-ZRPKM thresholds..."

# CNV calling based on SVD-ZRPKM thresholds
#python ~/Almacen/software/conifer_v0.2.2/conifer.py call --input rpkm_HS.hdf5 --output calls_HS.txt --threshold 1.25

#python ~/Almacen/software/conifer_v0.2.2/conifer.py call --input rpkm_PGP.hdf5 --output calls_PGP.txt --threshold 1.25

echo ""

# To reduce the FDR for rare CNVs, Conifer uses a 15-exon centrally-weighted moving average across exons, setting a discovery
# threshold at -1.5 or +1.5 for rare deletions and duplications. However, as I am going to overlap the CNVs with the SDs from
# UCSC, I will be more lenient on this threshold, using e.g. 1.25

echo "Step 4: SVD-ZRPKM plots"

#mkdir call_imgs_HS call_imgs_PGP

#python ~/Almacen/software/conifer_v0.2.2/conifer.py plotcalls --input rpkm_HS.hdf5 --calls calls_HS.txt --outputdir call_imgs_HS/
#python ~/Almacen/software/conifer_v0.2.2/conifer.py plotcalls --input rpkm_PGP.hdf5 --calls calls_PGP.txt --outputdir call_imgs_PGP/

# LEGEND
# X-axis: Exons/probes from the probes.txt file
# Y-axis: SVD-ZRPKM values for each exon from the sample with the CNV call with a gaussian-smoothed representation
# Purple bars: Genes from the probes.txt file
# Black bar: Extent of call above threshold (--threshold) value.

echo ""

echo "CONIFER DONE!. Back to 3.6"
conda deactivate

