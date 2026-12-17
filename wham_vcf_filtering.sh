#!/bin/bash

echo "Activating WHAM environment"
source activate wham

echo ""

# Filter VCFs

echo "STEP 2: Filtering output VCFs..."

for VCF in *wham.vcf

do echo "Filtering VCF for sample VCF..."

	# Remove info lines and calls in chrM:
		# Number of matching bases > 100
		# MAPQ > 20

	grep -v "#" $VCF | grep -v 'chrM' |

	# Include % reads supporting the call from INFO
	awk -F'[\t;]' '{print $1 "\t" $2 "\t" $12 "\t" $15 "\t" $21}' > "$(basename "$VCF" .vcf)_parsed.vcf"

done

echo "Filtering completed!"

echo ""

# Convert to .bed

# 100% reads support the SV (INFO CW subcolumn)
# 100 bp < CALL < 5.000.000

echo "STEP 3: Calling R script to convert .vcf to final .bed..."
Rscript ~/Juanma/CNV_analysis/WGS/methods/parse_wham.R

echo "Global .bed files ready!"

echo ""

# SVs overlapping exome and < 100.000 bps

echo "STEP 4: Calling exomic SVs < 100.000 bps..."

for BED in *[0-9].bed

do
echo "Processing $BED for length and exon overlap..."
echo "Reporting one entry for each SV each time it hits one exon. Gene name associated"

        OUTPUT=$(awk '$5 <= 100000' $BED |

	# Record an entry for each time the same SV overlaps an annotated exon, as some of them are overlapped by more than 1 gene
	bedtools intersect -wa -wb -a stdin -b ~/Juanma/UCSC_tracks_SVs/ucsc_genes/exons_canonical_clean_hg19.bed |
	awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $9}' | uniq | grep -v "\.")

	echo "${OUTPUT}" > "$(basename "$BED" .bed)_exomic_less100kb.bed"

	# Remove calls overlapping >= 50% with a DGV-predicted SV
### BUG	# DGV_VAL=$(bedtools intersect -wa -f 0.5 -v -a $OUTPUT -b ~/Juanma/UCSC_tracks_SVs/dgv_svs_parsed.bed) ### BUG

	# echo "${DGV_VAL}"

done

echo ""

echo "SUBOPTIMAL STEP: How many short SVs do not appear in DGV?"

for BED in *[0-9].bed

do
echo "Number of $BED short SVs that are not annotated in DGV (50% minimum overlap to be rejected)..."

	awk '$5 <= 100000' $BED |

        # Record and entry for each time the same SV overlaps an annotated exon, as some of them are overlapped by more than 1 gene
        bedtools intersect -wa -wb -a stdin -b ~/Juanma/UCSC_tracks_SVs/ucsc_genes/exons_canonical_clean_hg19.bed |
        awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $9}' | uniq | grep -v "\." |

        # Remove calls overlapping >= 50% with a DGV-predicted SV
	bedtools intersect -wa -f 0.5 -v -a stdin -b ~/Juanma/UCSC_tracks_SVs/dgv_svs_parsed.bed | wc -l

done

echo ""

# SVs overlapping exome, with a high degree of overlap with segmental duplication regions (SDs) and/or self-alignments (SAs)
# and > 100.000 bps

echo "STEP 5: Calling exomic SVs > 100.000 bps with no overlap in UCSC-predicted SD/SAs regions..."

for BED in *[0-9].bed

do
echo "Processing $BED for length, SDs/SAs and exon overlap..."
echo "Reporting one entry for each SV overlapping at least one exon. No gene name associated"

	awk '$5 > 100000' $BED |
	bedtools intersect -u -a stdin -b ~/Juanma/UCSC_tracks_SVs/ucsc_genes/exons_canonical_clean_hg19.bed |
	uniq | grep -v "\." |

	# Remove all the CNVs that overlap >= 40% with a SD and/or a SA

	# Intersect CNVs with the SDs,
	# writing CNV coordinates (-wa),
	# that DO NOT (-v),
	# overlap with a minimum fraction of at least 0.4 (-f),
	# as these CNVs will have probably been wrongly called instead of a SD/SA

	bedtools intersect -wa -f 0.4 -v -a stdin -b ~/Juanma/UCSC_tracks_SVs/segmental_duplications_hg19.bed |
	bedtools intersect -wa -f 0.4 -v -a stdin -b ~/Juanma/UCSC_tracks_SVs/self_alignments_hg19.bed \
	> "$(basename "$BED" .bed)_exomic_noSDSA_more100kb.bed"

done

echo ""

echo "SUBOPTIMAL STEP: How many long SVs do not appear in DGV?"

for BED in *[0-9].bed

do
echo "Number of $BED long SVs that are not annotated in DGV (5% minimum overlap to be rejected)..."

        awk '$5 > 100000' $BED |

        bedtools intersect -u -a stdin -b ~/Juanma/UCSC_tracks_SVs/ucsc_genes/exons_canonical_clean_hg19.bed |
	uniq | grep -v "\." |

	# Remove all the CNVs that overlap >= 40% with a SD and/or a SA
	bedtools intersect -wa -f 0.4 -v -a stdin -b ~/Juanma/UCSC_tracks_SVs/segmental_duplications_hg19.bed |
        bedtools intersect -wa -f 0.4 -v -a stdin -b ~/Juanma/UCSC_tracks_SVs/self_alignments_hg19.bed |

        # Remove calls overlapping >= 5% with a DGV-predicted SV
        bedtools intersect -wa -f 0.05 -v -a stdin -b ~/Juanma/UCSC_tracks_SVs/dgv_svs_parsed.bed | wc -l

done

echo ""

# SVs 50% overlapping MA-validated calls

echo "STEP 6: Calling SVs 25% overlapping with MA-validated calls"

bedtools intersect -u -a ~/Juanma/CNV_analysis/cnvs_arrays_hg18_conversion_hg19/690_hg19.bed -b sv_06690.bed \
> wham_06690_validated_MA.bed

echo "Number of 06690 MA-validated SVs that are not annotated in DGV..."
bedtools intersect -wa -f 0.5 -v -a wham_06690_validated_MA.bed -b ~/Juanma/UCSC_tracks_SVs/dgv_svs_parsed.bed | wc -l


bedtools intersect -u -a ~/Juanma/CNV_analysis/cnvs_arrays_hg18_conversion_hg19/692_hg19.bed -b sv_06692.bed \
> wham_06692_validated_MA.bed

echo "Number of 06692 MA-validated SVs that are not annotated in DGV..."
bedtools intersect -wa -f 0.5 -v -a wham_06692_validated_MA.bed -b ~/Juanma/UCSC_tracks_SVs/dgv_svs_parsed.bed | wc -l


bedtools intersect -u -a ~/Juanma/CNV_analysis/cnvs_arrays_hg18_conversion_hg19/693_hg19.bed -b sv_06693.bed \
> wham_06693_validated_MA.bed

echo "Number of 06693 MA-validated SVs that are not annotated in DGV..."
bedtools intersect -wa -f 0.5 -v -a wham_06693_validated_MA.bed -b ~/Juanma/UCSC_tracks_SVs/dgv_svs_parsed.bed | wc -l




echo ""

echo "Removing residual files..."

rm *parsed.vcf
#rm *[0-9].bed

echo ""

echo "All results from WHAM have been processed and generated. Done!"
echo "Now deactivating WHAM environment. Back to base 3.6!"
conda deactivate



