echo "This script reads a .bed file with CNV calls from an exome caller and performs the following operations:"
echo "1. Adding gene name in column 7"
echo "2. Overlapping with SDs/SAs and remove these calls as potential FPs"
echo "3. Account number of CNVs not annotated in DGV"

# Add CNV size to .bed files
# awk 'NR>0{printf("%s\t%5.0f\n", $0, $3-$2)}' a.bed > b.bed

echo ""

for BED in ~/Juanma/CNV_analysis/WES/ExomeDepth/*parsed.bed
do
echo "Adding gene name to $BED by overlapping to exome and removing SDs/SAs..."

	bedtools intersect -wa -wb -a $BED -b ~/Juanma/UCSC_tracks_SVs/complete_exome_hg19.bed |
	awk '{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $10}' | uniq |

	# Remove all the CNVs that overlap >= 40% with a SD and/or a SA
	bedtools intersect -wa -f 0.4 -v -a stdin -b ~/Juanma/UCSC_tracks_SVs/SD_hg19_merged.bed |
	bedtools intersect -wa -f 0.4 -v -a stdin -b ~/Juanma/UCSC_tracks_SVs/SA_hg19_merged.bed > "$(basename "$BED" .bed)_parsed.bed"
done

echo ""

echo "Filtering of .bed files with CNVs from WES done"

echo ""

echo "How many CNVs do not appear in DGV?"

for BED in ~/Juanma/CNV_analysis/WES/ExomeDepth/*parsed.bed

do
echo "Number of $BED CNVs that are not annotated in DGV (50% minimum overlap to be rejected)..."

        # Remove calls overlapping >= 5% with a DGV-predicted SV
        bedtools intersect -wa -f 0.5 -v -a $BED -b ~/Juanma/UCSC_tracks_SVs/dgv_svs_parsed.bed | wc -l

done
