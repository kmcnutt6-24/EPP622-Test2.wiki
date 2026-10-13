# Fastqc and Multiqc Code 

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
Fastqc 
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

Multiqc 

```
multiqc .
```
Path to Fastqc and Multiqc data
```
/lustre/isaac24/proj/UTK0505/kmcnutt6/mytest2/analyses/01_fastqc
```
# Fastqc and Multiqc Analysis 