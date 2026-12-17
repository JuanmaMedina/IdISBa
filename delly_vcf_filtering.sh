#!/bin/bash

echo "Activating Delly environment"
source activate delly

echo ""

# Filter VCFs

echo "STEP 1: Filtering output VCFs..."

for SAMPLE in *delly.vcf;

do echo "Filtering VCF for sample $SAMPLE..."

	# Remove low quality calls with not enough PEs and/or SRs
        grep -v "#" $SAMPLE | awk '$7 == "PASS"' |

	# Remove BNDs and keep homozygous/heterozygous SV calls
	grep "<DEL>\|<DUP>\|<INV>" | grep "0\/1\|1\/1" |

	# Include heterozigosity
	awk -F'[\t]' '{print $1 "\t" $2 "\t" $5 "\t" $8 "\t" $10}' > "$(basename "$SAMPLE" .vcf)_parsed.vcf"

done

echo "Filtering completed!"

echo ""

# Convert to .bed

# Remove calls with not enough PEs and/or SRs, low MAPQ and less than 5 supporting PE
# Remove wt-homozygous alleles

echo "STEP 2: Calling R script to convert .vcf to final .bed..."
Rscript ~/Juanma/CNV_analysis/WGS/methods/parse_delly.R

echo "Global .bed files ready!"

echo ""

# SVs overlapping genes and < 100.000 bps

echo "STEP 3: Calling exomic SVs < 100.000 bps..."

for BED in *[0-9].bed

do
echo "Processing $BED for length and exonic overlap..."
echo "Reporting one entry for each SV each time it hit one exon. Gene name associated."

	awk '$5 <= 100000' $BED |

        # Record an entry for each time the same SV overlaps an annotated exon, as some of them are overlapped by more than 1 gene
	bedtools intersect -wa -wb -a stdin -b ~/Juanma/UCSC_tracks_SVs/ucsc_genes/exons_canonical_clean_hg19.bed |
	awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $10}'| uniq |


	grep -v "\." > "$(basename "$BED" .bed)_exomic_less100kb.bed"

done

echo ""

echo "SUBOPTIMAL STEP: How many short SVs do not appear in DGV?"

for BED in *[0-9].bed

do
echo "Number of $BED short SVs that are not annotated in DGV (50% minimum overlap to be rejected)..."

        awk '$5 <= 100000' $BED |

        # Record and entry for each time the same SV overlaps an annotated exon, as some of them are overlapped by more than 1 gene
        bedtools intersect -wa -wb -a stdin -b ~/Juanma/UCSC_tracks_SVs/ucsc_genes/exons_canonical_clean_hg19.bed |
        awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $10}' | uniq | grep -v "\." |

        # Remove calls overlapping >= 50% with a DGV-predicted SV
        bedtools intersect -wa -f 0.5 -v -a stdin -b ~/Juanma/UCSC_tracks_SVs/dgv_svs_parsed.bed | wc -l

done

echo ""

# SVs overlapping exome, with a high degree of overlap with segmental duplication regions (SDs) and/or self-alignments (SAs)
# and > 100.000 bps

echo "STEP 4: Calling exomic SVs > 100.000 bps with no overlap in UCSC-predicted SD/SAs regions..."

for BED in *[0-9].bed

do
echo "Processing $BED for length, SDs/SAs and exon overlap..."
echo "Reporting one entry for each SV overlapping at least one exon. No gene names associated."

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

# SVs 25% overlapping MA-validated calls

echo "STEP 5: MA-validated calls overlapping with predicted SVs"

bedtools intersect -u -a ~/Juanma/CNV_analysis/cnvs_arrays_hg18_conversion_hg19/690_hg19.bed -b sv_06690.bed \
> delly_06690_validated_MA.bed

echo "Number of 06690 MA-validated SVs that are not annotated in DGV..."
bedtools intersect -wa -f 0.5 -v -a delly_06690_validated_MA.bed -b ~/Juanma/UCSC_tracks_SVs/dgv_svs_parsed.bed | wc -l

bedtools intersect -u -a ~/Juanma/CNV_analysis/cnvs_arrays_hg18_conversion_hg19/692_hg19.bed -b sv_06692.bed \
> delly_06692_validated_MA.bed

echo "Number of 06692 MA-validated SVs that are not annotated in DGV..."
bedtools intersect -wa -f 0.5 -v -a delly_06692_validated_MA.bed -b ~/Juanma/UCSC_tracks_SVs/dgv_svs_parsed.bed | wc -l

bedtools intersect -u -a ~/Juanma/CNV_analysis/cnvs_arrays_hg18_conversion_hg19/693_hg19.bed -b sv_06693.bed \
> delly_06693_validated_MA.bed

echo "Number of 06693 MA-validated SVs that are not annotated in DGV..."
bedtools intersect -wa -f 0.5 -v -a delly_06693_validated_MA.bed -b ~/Juanma/UCSC_tracks_SVs/dgv_svs_parsed.bed | wc -l

echo ""

echo "Removing residual files..."

rm *[0-9].bed

echo ""

echo "All results from DELLY have been processed and generated. Done!"
echo "Now deactivating DELLY environment. Back to base 3.6!"
conda deactivate
