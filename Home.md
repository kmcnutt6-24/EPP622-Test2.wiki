# Welcome to Kalyssa's EPP622-Test2 wiki!

# Set Up  

Make new directories for test 2, raw data, and analyses  
```
cd /lustre/isaac24/proj/UTK0505/kmcnutt6
mkdir mytest2
cd mytest2
mkdir analyses
mkdir raw 
```
Copy raw data to new directory 
```
cd raw 
cp -r /lustre/isaac24/proj/UTK0505/test2/reads /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/raw
```
# Step 1: Quality Control (FastQC + MultiQC)
Fastqc commands
```
cd /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses
mkdir 01_fastqc
cd 01_fastqc 

# Copy over raw data 
for file in /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/raw/reads/*fastq.gz
do
	echo $file
	cp $file .
done

# Make a for loop
nano fastqc.sh 
for file in *fastq.gz
do
    fastqc "$file"
done
```
Multiqc commands 
```
multiqc .
```
## Results 
Path to Fastqc and Multiqc data
```
/lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses/01_fastqc
```
One sample has adapter and polyG issues, one sample has low quality, one sample has low coverage, and one is problem free. Label each sample below with its quality issues.
For each sample, report R1 + R2.

| Sample | Total reads | Total bases | Quality issues? |
| --- | --- | --- | --- |
| A | \- | \- | \- |
| B | \- | \- | \- |
| C | \- | \- | \- |
| D | \- | \- | \- |

# Step 2: Read Trimming and Filtering (Fastp)
Fastp commands 
```
cd /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses
mkdir 02_fastp 
cd 02_fastp

# Copy over raw data 
for file in /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/raw/reads/*fastq.gz
do
	echo $file
	cp $file .
done

# Run Fastp as a for loop 
nano run_fastp.sh 
for R1 in Sample_*_R1.fastq.gz
do
    basename=$(echo "$R1" | sed 's/_R1.fastq.gz//')

    echo "$R1"
    echo "$basename"

    fastp \
        --in1 "${basename}_R1.fastq.gz" \
        --out1 "${basename}_R1.trimmed.fastq.gz" \
        --in2 "${basename}_R2.fastq.gz" \
        --out2 "${basename}_R2.trimmed.fastq.gz" \
        --detect_adapter_for_pe \
        --thread 2 \
        --json "${basename}.fastp.json" \
        --html "${basename}.fastp.html"

done
bash run_fastp.sh
```
Total reads and bases commands
```
nano total_reads.sh
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
bash total_reads.sh
```
Total reads and bases output 
```
Sample_A_R1.fastq.gz          804650  120697500  150.0
Sample_A_R1.trimmed.fastq.gz  804650  120686029  150.0
Sample_A_R2.fastq.gz          804650  120697500  150.0
Sample_A_R2.trimmed.fastq.gz  804650  120686029  150.0
Sample_B_R1.fastq.gz          160930  24139500   150.0
Sample_B_R1.trimmed.fastq.gz  160930  24138120   150.0
Sample_B_R2.fastq.gz          160930  24139500   150.0
Sample_B_R2.trimmed.fastq.gz  160930  24138120   150.0
Sample_C_R1.fastq.gz          804650  120697500  150.0
Sample_C_R1.trimmed.fastq.gz  788629  103647184  131.4
Sample_C_R2.fastq.gz          804650  120697500  150.0
Sample_C_R2.trimmed.fastq.gz  788629  103580171  131.3
Sample_D_R1.fastq.gz          804650  120697500  150.0
Sample_D_R1.trimmed.fastq.gz  804650  120667159  150.0
Sample_D_R2.fastq.gz          804650  120697500  150.0
Sample_D_R2.trimmed.fastq.gz  804650  120667159  150.0
(snps) 
```
## Results 
Path to Fastp 
```
/lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses/02_fastp
```
For each sample, report R1 + R2. Use the reference genome size above to calculate coverage.

| Sample | Reads before | Reads after | Mean length before | Mean length after |
| --- | --- | --- | --- | --- |
| A | \- | \- | \- | \- |
| B | \- | \- | \- | \- |
| C | \- | \- | \- | \- |
| D | \- | \- | \- | \- |

# Step 3: Alignment (bwa-mem2 + samtools)
Bwa-mem2 commands 
```
cd /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses
mkdir 03_bwamem2
cd 03_bwamem2

# Copy over raw data and trimmed data 
for file in /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/raw/reads/*fastq.gz
do
	echo $file
	cp $file .
done

for file in /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses/02_fastp/*trimmed.fastq.gz
do
	echo $file
	cp $file .
done

# Copy over reference genome 
for file in /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa*
do
	echo $file
	cp $file .
done

# Run bwa-mem2 as a for loop 
nano run_bwamem2.sh 
for R1 in Sample_*_R1.trimmed.fastq.gz
do
    basename=$(echo "$R1" | sed 's/_R1.trimmed.fastq.gz//')

    echo "$R1"
    echo "$basename"

    bwa-mem2 mem \
        -t 2 \
	sacCer3.fa \
        "${basename}_R1.trimmed.fastq.gz" \
        "${basename}_R2.trimmed.fastq.gz" \
    | samtools sort \
        -@ 2 \
        -o "${basename}.sorted.bam" \
        -

done
bash run_bwamem2.sh

# Index 
for bam in Sample_*.sorted.bam
do
    samtools index "$bam"
done
```
Map with samtools 
```
for bamfile in *bam
do
    # Remove .sorted.bam from the end of the filename
    SAMPLE=${bamfile%.sorted.bam}
    echo "$SAMPLE"

    samtools stats -@ 2 "$bamfile" > "$SAMPLE.stats.txt"
    samtools flagstat -@ 2 "$bamfile" > "$SAMPLE.flagstat.txt"
    samtools coverage "$bamfile" > "$SAMPLE.coverage.txt"

done

for file in Sample_*.coverage.txt
do
    echo "===== $file ====="
    cat "$file"
done
```
## Results 
Path to bwamem2 + samtools 
```
/lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses/03_bwamem2
```
| Sample | % mapped | % properly paired | Mean depth |
| --- | --- | --- | --- |
| A | 100 | 100 | 20 |
| B | 100 | 100 | 4 |
| C | 100 | 100 | 16.5 |
| D | 100 | 100 | 19.1 |

# Step 4: Variant Calling (bcftools mpileup + call)

## Results 
bcftools commands 
```
cd /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses
mkdir 04_bcftools
cd 04_bcftools

# Copy over .bam and .bai files  
for file in /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses/03_bwamem2/*.bam*
do
	echo $file
	cp $file .
done

conda install bioconda::bcftools

# Run bcftools as for loop 
nano run_bcftools.sh 

REF="../03_bwamem2/sacCer3.fa"

for bamfile in Sample_*.sorted.bam
do
    SAMPLE=${bamfile%.sorted.bam}
    echo "Processing $SAMPLE"

    bcftools mpileup \
        -f "$REF" \
        -a AD,ADF,ADR,DP,SP \
        -q 5 \
        -d 250 \
        -Ou \
        -o "$SAMPLE.pileup.bcf" \
        "$bamfile"

    if [ $? -ne 0 ]; then
        echo "ERROR: mpileup failed for $SAMPLE"
        exit 1
    fi
done
echo "All samples processed."

bash run_bcftools.sh 
```
# Step 5: Filtering (bcftools filter)
```
# Index samples 
bcftools index Sample_A.pileup.bcf
bcftools index Sample_B.pileup.bcf
bcftools index Sample_C.pileup.bcf
bcftools index Sample_D.pileup.bcf

# Turn into genotypes 
for pileup in Sample_*.pileup.bcf
do
    SAMPLE=${pileup%.pileup.bcf}
    echo "Calling variants for $SAMPLE"

    bcftools call \
        -m \
        -v \
        -Ob \
        -o "$SAMPLE.raw.bcf" \
        "$pileup"
done
```
