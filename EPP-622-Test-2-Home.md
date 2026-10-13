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
## Results 
Path to Fastp 
```
/lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses/02_fastp
```