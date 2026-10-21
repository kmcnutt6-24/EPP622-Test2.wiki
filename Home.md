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
| A | 804650 | 120.6 | No |
| B | 160930 | 24.1 | Some |
| C | 804650 | 120.6 | Some |
| D | 804650 | 120.6 | Yes |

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
| A | 804,650 | 804,650 | 150 | 150 |
| B | 160,930 | 160,930 | 150 | 150 |
| C | 804,650 | 788,629 | 150 | 131.4 (R1), 131.3 (R2) |
| D | 804,650 | 804,650 | 150 | 150 |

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

# Call all four samples together 
bcftools mpileup \
>   -f /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses/03_bwamem2/sacCer3.fa \
>   -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP,FORMAT/SP \
>   -Ob \
>   -o all_samples.pileup.bcf \
>   Sample_A.sorted.bam \
>   Sample_B.sorted.bam \
>   Sample_C.sorted.bam \
>   Sample_D.sorted.bam

# Call variants across all samples 
bcftools call \
  -m \
  -v \
  -Ob \
  -o all_samples.raw.bcf \
  all_samples.pileup.bcf

# Index all samples 
bcftools index -f all_samples.raw.bcf

# Apply gentle filter 
bcftools filter \
  -e 'QUAL<20 || INFO/DP<5' \
  -Ob \
  -o all_samples.gentle.bcf \
  all_samples.raw.bcf

bcftools index -f all_samples.gentle.bcf

# Apply stringent filter 
bcftools filter \
  -e 'QUAL<30 || INFO/DP<10 || INFO/MQ<40' \
  -Ob \
  -o all_samples.stringent.bcf \
  all_samples.raw.bcf

bcftools index -f all_samples.stringent.bcf

# Generate stats 
bcftools stats all_samples.gentle.bcf > all_samples.gentle.stats.txt

bcftools stats all_samples.stringent.bcf > all_samples.stringent.stats.txt

# Show stats 
grep '^SN' all_samples.gentle.stats.txt
grep '^SN' all_samples.stringent.stats.txt

# Check variants retained 
bcftools view -H all_samples.gentle.bcf | wc -l
bcftools view -H all_samples.stringent.bcf | wc -l
bcftools view -H all_samples.raw.bcf | wc -l
```
## Results 
Path to gentle 
```
/lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses/04_bcftools
```
Path to stringent 
```
/lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses/04_bcftools
```
Raw results 
```
kmcnutt6@login1 $ grep '^SN' all_samples.gentle.stats.txt
SN	0	number of samples:	4
SN	0	number of records:	4862
SN	0	number of no-ALTs:	0
SN	0	number of SNPs:	4862
SN	0	number of MNPs:	0
SN	0	number of indels:	0
SN	0	number of others:	0
SN	0	number of multiallelic sites:	0
SN	0	number of multiallelic SNP sites:	0

kmcnutt6@login1 $ grep '^SN' all_samples.stringent.stats.txt
SN	0	number of samples:	4
SN	0	number of records:	4749
SN	0	number of no-ALTs:	0
SN	0	number of SNPs:	4749
SN	0	number of MNPs:	0
SN	0	number of indels:	0
SN	0	number of others:	0
SN	0	number of multiallelic sites:	0
SN	0	number of multiallelic SNP sites:	0
```

| VCF | number of SNPs |
| --- | --- |
| raw | 4898 |
| gentle | 4862 |
| stringent | 4749 |

# Step 6: Evaluation Against the Truth Set

Commands Eval 
```
# Convert bcf to vcf 
bcftools view -Ov -o all_samples.raw.vcf all_samples.raw.bcf
bcftools view -Ov -o all_samples.gentle.vcf all_samples.gentle.bcf
bcftools view -Ov -o all_samples.stringent.vcf all_samples.stringent.bcf

# Run evaluation on all 
python3 /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py \
  --truth /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf \
  --calls all_samples.raw.vcf \
  --all-samples \
  --tag raw \
  --outdir eval_raw

python3 /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py \
  --truth /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf \
  --calls all_samples.gentle.vcf \
  --all-samples \
  --tag gentle \
  --outdir eval_gentle

python3 /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py \
  --truth /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf \
  --calls all_samples.stringent.vcf \
  --all-samples \
  --tag strict \
  --outdir eval_strict
```

## Results 

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | raw | 4,858 | 0 | 142 | 1.0 | 0.9716 | 0.9856 |
| A | gentle | 4,855 | 0 | 145 | 1.0 | 0.9710 | 0.9853 |
| A | strict | 4,747 | 0 | 253 | 1.0 | 0.9494 | 0.9740 |
| B | raw | 4,426 | 22 | 574 | 0.9951 | 0.8852 | 0.9369 |
| B | gentle | 4,422 | 0 | 578 | 1.0 | 0.8844 | 0.9387 |
| B | strict | 4,327 | 0 | 673 | 1.0 | 0.8654 | 0.9278 |
| C | raw | 4,863 | 0 | 137 | 1.0 | 0.9726 | 0.9861 |
| C | gentle | 4,858 | 0 | 142 | 1.0 | 0.9716 | 0.9856 |
| C | strict | 4,747 | 0 | 253 | 1.0 | 0.9494 | 0.9740 |
| D | raw | 4,843 | 11 | 157 | 0.9977 | 0.9686 | 0.9830 |
| D | gentle | 4,840 | 1 | 160 | 0.9998 | 0.9680 | 0.9836 |
| D | strict | 4,735 | 0 | 265 | 1.0 | 0.9470 | 0.9728 |

# Assignment Analysis: Questions to answer

Minimum one paragraph each.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

The samples differed in both sequencing depth and the read quality. Samples A, C, and D all started with approx 804,650 reads per fastq file, while Sample B had only 160,930 reads per fastq file. Sample B had significantly less sample coverage, confirming this with depth being approx 4x while Samples , C, and D were between 16x and 20x. Sample C underwent more trimming then the other samples with its average read length being about 20bp lower than Sample A, B or D. While Samples A, B, and C has no quality issues or only some quality issues, Sample D had the worst quality. Read count and read quality affect snp calling in different ways. Greater read depth increases the chance of observing both alleles, making it easier to detect variants. Low coverage can cause a misrepresentation of the allele. Poor quality can increase the chance of sequencing errors, which can make mistakes and produce false positives. Sample B having low depth, and Sample D having bad quality can both contribute to errors in snp calling. 

> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives.

The use of filtering is to remove variant calling that fails quality thresholds which can reduce false positives caused by sequencing errors, low coverage, or unreliable mapping. However filtering can also remove some things it believes to be errors that are actually true snps, increasing the potential for false negatives. We see this in the chart following gentle and stringent filtering compared to the raw data. For example, in Sample A we see ample more false negatives following stringent filtering. Filtering can be useful when we want to reduce file size or isolate reliable variants. Filtering can be harmful when there are strict thresholds, especially for variants with weak evidence. Each case you should assess how much false positives or false negatives will effect your final data, and then decide which filtering tools to use. 

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

Unfortunately, I finished this question too late to ask for help. However I was able to input the reference genome and all samples into IGV. This is what I believe to be either false negatives or false positives, I color coded by read strand and then selected non-colored parts.   

<img width="438" height="481" alt="Screenshot 2026-10-20 at 9 18 36 PM" src="https://github.com/user-attachments/assets/495c4e71-c0cb-4f16-b051-6748b8bc45b6" />
<img width="429" height="478" alt="Screenshot 2026-10-20 at 9 19 14 PM" src="https://github.com/user-attachments/assets/9c399a9c-7952-490a-bae9-c0a82f96f01e" />
<img width="428" height="476" alt="Screenshot 2026-10-20 at 9 20 31 PM" src="https://github.com/user-attachments/assets/1e170d7e-5e28-43a1-a7cf-7bf8c0adcb73" />
<img width="423" height="483" alt="Screenshot 2026-10-20 at 9 20 47 PM" src="https://github.com/user-attachments/assets/8df23fe9-f734-40d6-9204-e4c1d9fec08d" />



# AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used: Chatgpt

Date generated: 9/13/26

Exact prompt: Write me a code in command line linux of a complete short-read SNP calling pipeline for a haploid fungal genome, starting from paired FASTQ and ending at a filtered VCF.

Minimum one paragraph each.

> Three things it got right.

AI was able to get majority of the tools correct, it knew to use fastqc, fastp, bwamem2, samtools, and bcftools. It also got the organization correct, it made separate directories for each tool it planned to use keeping everything easily accessible. AI also knew to use a reference genome, while it did not have one that I gave it, it noted that I either needed to use one or make my own. 

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

AI added an extra step in the code output, this was to use Picard. My understanding is that this is another quality check, but chatgpt lacked an explanation on why it is needed. I also still don't fully understanding everything about bcftools- my computer was having issues at this point doing the labs so I feel like I more so mindlessly copied the lab code. Lastly I still don't understand all the different .bam or .bai files along with using IGV. 

> How specifically would you assess the results of this pipeline for accuracy?

To asses accuracy of the pipeline, I would compare the calls from the raw, gently, and stringently filtered. This will provide more precision for true positives, false positives, and false negatives. I would also examine other stats like sequencing depth and read quality to identify potential sources of error. 

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?

Pretty much everything haha. My AI code was a lot more brief than the labs and also required more information as it mostly narrated instead of telling me exactly what to input. 

> What is the value of learning about a computational genomics task before using AI for it — or is there none?

AI can always be wrong as there are many different ways of doing things across the internet. If you only rely on AI, data can be analyzed in a way that you don't want making it inaccurate. While it may seem faster, it can also be slower, if your code isn't working then you have to argue back and forth with AI to get it to work properly when you could have saved time just doing snp calling from memory. 
