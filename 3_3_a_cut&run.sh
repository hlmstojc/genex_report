#Gene coordinates from genes.gff3 were extracted and converted to BED.
awk '$3=="gene" {print $1, $4-1, $5, $9}' OFS="\t" genes.gff3 > ../genes.bed

#Gene X CUT&RUN peaks overlapping with the annotated genes were explored.
bedtools intersect \
-a gene_x_binding_sites.bed \
-b ../genes.bed \
-wa -wb \
> ../peaks_overlapping_genes.tsv

#Gene X CUT&RUN peaks nearest to annotated genes were also explored.
bedtools closest \
-a gene_x_binding_sites.bed \
-b ../genes.bed \
-d \
> ../peaks_nearest_genes.tsv

#https://www.reddit.com/r/bioinformatics/comments/qtjfjh/help_to_extract_information_from_gff_files/
#https://unix.stackexchange.com/questions/529493/simplest-way-to-extract-a-portion-of-a-string
awk 'BEGIN{OFS="\t" {split($8,a,";"); gsub("ID=","",a[1]); print $1,$2,$3,$4,$5,$6,$7,a[1],$9}' \
../peaks_nearest_genes.tsv > ../peaks_nearest_genes_cleaned.tsv

#CUT&RUN associated genes were then extracted and the DESeq2 significant list uploaded.
#https://igb.mit.edu/bioinformatics-topics/tools-a-basic-bioinformatics-toolkit/bioinformatics-applications-of-unix/manipulate-alignment-files-using-unix-commands
#https://www.futurelearn.com/info/courses/linux-for-bioinformatics/0/steps/201955
#https://hapi-dna.org/shell-tricks-for-one-liner-bioinformatics-part-2/
cut -f8 ../peaks_nearest_genes_cleaned.tsv | sort | uniq > ../cutrun_nearest_genes.txt

cut -f7 ../deseq2_significant_genes_padj001.tsv | tail -n +2 | sort | uniq > ../DE_genes_padj001.txt

#CUT&RUN genes and differentially expressed genes from DESeq2 earlier were 'mixed'/intersected.
#https://hapi-dna.org/shell-tricks-for-one-liner-bioinformatics-part-2/
comm -12 ../DE_genes_padj001.txt ../cutrun_nearest_genes.txt > ../candidate_direct_targets.txt

#Expression/peak-distance information was ultimately extracted for the candidate hits.
grep -Ff ../candidate_direct_targets.txt ../deseq2_significant_genes_padj001.tsv > ../candidate_targets_expression.tsv
grep -Ff ../candidate_direct_targets.txt ../peaks_nearest_genes_cleaned.tsv > ../candidate_targets_peaks.tsv

wc -l ../peaks_overlapping_genes.tsv
wc -l ../peaks_nearest_genes.tsv
wc -l ../candidate_direct_targets.txt
