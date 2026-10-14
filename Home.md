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
