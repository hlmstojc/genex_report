#The reference genome was first indexed.
bwa index reference/GeneX_reference.fa

#This was followed by aligning 'normal' (wild-type) Gene X reads.
bwa mem -t 4 reference/GeneX_reference.fa \
normal_GeneX_R1.fastq normal_GeneX_R2.fastq > normal.sam

#The resulting normal alignment was then converted, sorted, and indexed.
samtools view -bS normal.sam > normal.bam
samtools sort normal.bam -o normal_sorted.bam
samtools index normal_sorted.bam

#The mutant Gene X reads were aligned in the same manner as their wild-type counterparts.
bwa mem -t 4 reference/GeneX_reference.fa \
mutant_GeneX_R1.fastq mutant_GeneX_R2.fastq > mutant.sam

#The resulting mutant alignment was then converted, sorted, and indexed, in the same manner as its wild-type counterpart.
samtools view -bS mutant.sam > mutant.bam
samtools sort mutant.bam -o mutant_sorted.bam
samtools index mutant_sorted.bam

#Alignment quality was checked for both wild-type and mutant Gene X.
samtools flagstat normal_sorted.bam
samtools flagstat mutant_sorted.bam

#Variant calling was next, using FreeBayes, with the ploidy set to -p 1.
freebayes \
-f reference/GeneX_reference.fa \
-p 1 \
normal_sorted.bam > normal.vcf

freebayes \
-f reference/GeneX_reference.fa \
-p 1 \
mutant_sorted.bam > mutant.vcf

#The mutant variants were then annotated functionally.
bcftools csq \
-f reference/GeneX_reference.fa \
-g reference/GeneX.gff3 \
mutant.vcf \
-o mutant_annotated.vcf
