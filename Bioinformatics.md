# Demultiplex individuals:
Raw files are located in folder 'raw', and will be placed at a folder in 'data/demult_samples', which has to be created before running process_radtags. "adaptors_lib1.txt" is a file containing two columns: adaptorSequence TAB name_individual, e.g. ACGGGT  NorthSea_14. To demultiplex samples, we run the following script:
```
module load stacks/2.60
mkdir ../data/demult_samples
process_radtags -i gzfastq -1 ../raw/F21FTSEUHT2132_ATLtgsbR/result/Macrel_Lib01/FCHHF3NCCX2_L8_CHKPE85221120398_phixRemoved.fq.1.gz -2 ../raw/F21FTSEUHT2132_ATLtgsbR/result/Macrel_Lib01/FCHHF3NCCX2_L8_CHKPE85221120398_phixRemoved.fq.2.gz -o ../data/demult_samples/ -b ../data/adaptors/adaptors_lib1.txt -y gzfastq --renz_1 pstI --renz_2 mspI -r -c -q
```

To run the code, we send a job that calls to demultiplex in each library folder:
```
# Load all required modules for the job
module load tools

for m in 1 2 3 4 # I have four libraries
    do
        qsub -v m=$m demultiplexing_lib.sh
    done
```

and then demultiplexing as follows:
```
# Load all required modules for the job
module load tools
module load stacks/2.60


# access the folder from the scripts folder and get the fasta names
cd ../raw/Mackerel_LIB0$m/
fasta_name1=$(ls *fq.1.gz)
fasta_name2=$(ls *fq.2.gz)

# go back to the folder from scripts
cd ../../scripts/

# demultiplex line
process_radtags -i gzfastq -1 ../raw/Mackerel_LIB0$m/$fasta_name1 -2 ../raw/Mackerel_LIB0$m/$fasta_name2 -o ../data/demult_samples_v4/ -b ../data/adaptors/adaptors_lib$m.txt -y gzfastq --renz_1 pstI --renz_2 mspI -r -c -q --adapter_1 AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT --adapter_2 CGAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG --adapter_mm 4

# rename log and err
mv demultiplexing_lib.log demultiplexing_lib'$m'.log
mv demultiplexing_lib.log demultiplexing_lib'$m'.err
```

# Processing the demultiplexed files:
Before mapping, I want to (1) count the reads for statistic purposes, (2) merge the reads when overlapping, and if they do not overlap (3) reverse the reads and (4) trim them. The python script code (MergingPairedFasta_OnTheGo.py) is located below the next code:
 
```
# Load all required modules for the job
module load tools
module load flash/1.2.11
module load jre/1.8.0-openjdk
module load trimmomatic/0.36
module load anaconda2/4.0.0
module load libgtextutils/0.7
module load fastx_toolkit/0.0.14
module load perl/5.30.2
module load fastqc/0.11.9

#PATH=$(/home/projects/dp_00007/people/bmen/Mackerel/)

# commands
# open the file I will be storing info
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "ind_ID" "Total_reads_1" "Total_reads_2" "Total_merged" "Tot_merged_kept" "Tot_reversed" "Tot_nonMerged_kept" "Tot_processed" >> /home/projects/dp_00007/people/bmen/Mackerel/steps/process_reads/output_processingReads.txt

cd /home/projects/dp_00007/people/bmen/Mackerel/data/demult_samples_v4/
# Merging:
#for i in $(ls *[0-9].1.fq.gz | grep  ".1" | cut -f 1 -d ".")
for i in $(cat /home/projects/dp_00007/people/bmen/Mackerel/data/sample_info/sample_list)
        do
        fastqc ${i}.1.fq.gz
        fastqc ${i}.2.fq.gz

        tot_reads_1=$(zcat ${i}.1.fq.gz | awk '{s++}END{print s/4}')
        tot_reads_2=$(zcat ${i}.2.fq.gz | awk '{s++}END{print s/4}')

        # merge the reads when overlapping (FLASH)
        flash ${i}.1.fq.gz ${i}.2.fq.gz -M 120 -o ${i} -d /home/projects/dp_00007/people/bmen/Mackerel/steps/process_reads/processed_${i} 2>&1 | tee /home/projects/dp_00007/people/bmen/Mackerel/steps/process_reads/processing_readsFlashPart.log

        cd /home/projects/dp_00007/people/bmen/Mackerel/steps/process_reads/processed_${i}

        fastqc ${i}.extendedFrags.fastq

        tot_merged=$(cat ${i}.extendedFrags.fastq | awk '{s++}END{print s/4}')


        # trim the merged file (Trimmomatic)
        java -jar /services/tools/trimmomatic/0.36/trimmomatic-0.36.jar SE -threads 40 ${i}.extendedFrags.fastq ${i}.FilteredAndTrimmed.fastq CROP:174 MINLEN:174

        tot_merged_kept=$(cat ${i}.FilteredAndTrimmed.fastq | awk '{s++}END{print s/4}')

        # reverse the reversed read (fastx_toolkit)
        fastx_reverse_complement -v -i ${i}.notCombined_2.fastq -o ${i}.notCombined_2_revCompl.fastq

        tot_reversed=$(cat ${i}.notCombined_2_revCompl.fastq | awk '{s++}END{print s/4}')

        # trim the non-merged.2-reads and merge the non-merged.1 and .2 pair reads (AU script)
        python /home/projects/dp_00007/people/bmen/Mackerel/scripts/MergingPairedFasta_OnTheGo.py ${i}.notCombined_1.fastq ${i}.notCombined_2_revCompl.fastq ${i}_notCombined_merged.fastq

        tot_nonMerged_kept=$(cat ${i}_notCombined_merged.fastq | awk '{s++}END{print s/4}')

        # merging all reads together (bash)
        cat ${i}.FilteredAndTrimmed.fastq ${i}_notCombined_merged.fastq > ${i}.AllReads.fastq

        tot_processed=$(cat ${i}.AllReads.fastq | awk '{s++}END{print s/4}')

        gzip *.fastq

cd /home/projects/dp_00007/people/bmen/Mackerel/data/demult_samples_v4/

printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "ind_ID" "Total_reads_1" "Total_reads_2" "Total_merged" "Tot_merged_kept" "Tot_reversed" "Tot_nonMerged_kept" "Tot_processed"  >> /home/projects/dp_00007/people/bmen/Mackerel/steps/process_reads/output_processingReads.txt

done
```

Python code MergingPairedFasta_OnTheGo.py is below. This code was written by Mads Fristrup Schou (Aarhus University) and customized to fit our purposes:
```
# Author: Belen Jimenez-Mena customizing a script from
# Mads Fristrup Schou, abumadsen@gmail.com, Aarhus University
# Date: 04/10/2017

# Description:
# Combining two paired fastq files such that the pairs of sequences and the corresponing
# quality scores with the same ID are combined in one line in a new fastq file.
# The ouput is written into standard output.

# Changes:
# i) import gzip package to open gz files,
# ii) open the gz files,
# iii) trimming the reversed complement of the read -> 13 and 6 bp on each end
# iv) corrected bugs in print file (+\n -> should be \n+\n) and
# in IDR2 = R2.readline()[:-3] (otherwise, if(IDR1 == IDR2) does not
# work as it should)
# v) use FastqGeneralIterator to avoid problem when @ character appears in quality
# line
################################################################

# Input R1:
# @FCC1MKBACXX:7:1101:4259:10717#AATATATG/1
# GTTAAAATCCCATAAACAGAAGCTCACGGGAACATACCCGAAACTTGCCATGGATGTTCAAGTCTCATATTGGCTTTTCGGAGTGCTGG
# +
# aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaZ__aaaS\a_aa`^`aaaaaaaaaV_aaaaa]a]aaaaaaaW\^a_a`a

# Input R2:
# @FCC1MKBACXX:7:1101:4259:10717#AATATATG/2
# CGGTAGGCGCCGAACCCAGAACGTCGCGGCCCTCCAGCGCGGGCGGGATCGCCTCGGCCTGAATGGCGGTAGGGCGCGTGAAGCCTTTATCCTGCAGAGA
# +
# aaaaaaaaaaa^^aaa]aaaaaaH^aaaa][aaaaaR]]]__aaaaLV[[O[_T[VWWVTWJJGYGJTZEHT^a`[EOOTGOGY^`aa_aBBBBBBBBBB

# Output:
# @FCC1MKBACXX:7:1101:4259:10717#AATATATG
# GTTAAAATCCCATAAACAGAAGCTCACGGGAACATACCCGAAACTTGCCATGGATGTTCAAGTCTCATATTGGCTTTTCGGAGTGCTGGCGGTAGGCGCCGAACCCAGAACGTCGCGGCCCTCCAGCGCGGGCGGGATCGCCTCGGCCTGAATGGCGGTAGGGCGCGTGAAGCCTTTATCCTGCAGAGA
# +
# aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaZ__aaaS\a_aa`^`aaaaaaaaaV_aaaaa]a]aaaaaaaW\^a_a`aaaaaaaaaaaa^^aaa]aaaaaaH^aaaa][aaaaaR]]]__aaaaLV[[O[_T[VWWVTWJJGYGJTZEHT^a`[EOOTGOGY^`aa_aBBBBBBBBBB

################################################################


# Typical command to run the script in bash:

# python MergingPairedFasta.py un1.fastq un2.fastq outputfile.fastq

from collections import defaultdict
import sys
from Bio.SeqIO.QualityIO import FastqGeneralIterator
import time
import operator
import subprocess
import os
import gzip

print "Opening files"

# If files are not in fastq.gz, then use: open(sys.argv[], 'r' or 'w') instead
R1 = open(sys.argv[1], 'r')  # Opening R1 file, in read only mode
R2 = open(sys.argv[2], 'r')  # Opening R2 file
Out = open(sys.argv[3], 'w')  # Opening output file

start_time = time.time()    # START TIME

Rstrip = str.rstrip

Count = 1000000                       #Number of reads to run before report. As the loop skip all lines that dont have @, will i only be counted for every @ so each sequence.

print "Start parsing and writing"

for i, line in enumerate(R1): # Looping through the lines of the file

    if (line[0] == "@"): # checking if Line is ID line

        IDR1 = line[:-3] # Removing /n from the ID line as well as the last two characters (/1)
        SeqR1 = Rstrip(next(R1)) # Obtaining the corresponding sequence (the next line), which I strip the /n from.

        next(R1) # Jumping the line with the plus
        QualR1 = Rstrip(next(R1)) # Obtaining quality scores (stripped)

        IDR2 = R2.readline()[:-3]

        SeqR2 = R2.readline()
        R2.readline()
        QualR2 = R2.readline()

        if(IDR1 == IDR2):
            Out.write("%s%s%s%s%s%s%s\n" % (IDR1, "\n", SeqR1, SeqR2[13:-6], "\n+\n", QualR1, QualR2[13:-6]))  #Printing the merged file to standard ouput. FASTER

        else:
            print("Error, ID of adjacent reads differ")
            print("%s%s%s%s" % ("IDR1: ", IDR1, " IDR2: ", IDR2))

        if (i == Count):
            mil = i/1000000
            print("Parsed and printed %s million reads of the second file"%mil)
            Count = Count + 1000000

print "Parsing and writing complete. Closing files"

R1.close()
R2.close()
Out.close()

print "done"
print "run time:\t\t" + str(time.time() - start_time)                           #Printing Time

########### Time efficiancy improvements
#I have removed all . functions as it they are loaded a new at every use. Instead i implemented them in my own functions.
#I am using %s (or join) instead of "+" when performing string concatenation
#I have used a dictionary list which links both seq and quality to the same key - this should seriously decrease the memory needed.
#I am now obtaining both seq and qual from only one lookup in the dictionary
#I have removed unessecary rstrips and stopped saving the + of next line.
```

# Adapter removal and genome mapping:
We first prepare the files needed, i.e. genome:
```
## Genome ##
# 1. Download the latest genome assembly from NCBI
wget --recursive -e robots=off --reject "index.html" --no-host-directories --cut-dirs=6 https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/021/039/105/GCA_021039105.1_S.colias_p1.0/ -P .

# 2. Index the genome:
module load bwa/0.7.17
bwa index GCA_021039105.1_S.colias_p1.0_genomic.fna.gz

# 1a. If the mapping is going to be with Paleomix, then follow the following:
# If the genome is in gz, gunzip it (for Paleomix purposes)
gunzip GCF_019176455.1_IFAPA_SoseM_1_genomic.fna.gz
# and change the ending to .fasta (for Paleomix purposes)
mv GCF_019176455.1_IFAPA_SoseM_1_genomic.fna GCF_019176455.1_IFAPA_SoseM_1_genomic.fasta
# index it again:
bwa index GCF_019176455.1_IFAPA_SoseM_1_genomic.fasta
```

and the yaml file needed for Paleomix. As we have a large number of samples, we prepare the ending of the yaml file using a python script ("make_tail_yaml.py"):
```
#!/usr/bin/env python

# 3 February 2022
# Author: Belen Jimenez-Mena

# Description:
# Script to create the tail of the yaml file to
# be used at Paleomix.
# Usage:
# module loading:
# module load ngs
# module load tools
# module load anaconda3/4.4.0 (or similar, but Python 3 is needed)
# Then, python make_yaml_tail.py
# python make_tail_yaml.py input output
# e.g. python make_tail_yaml.py /home/projects/dp_00007/people/bmen/Mackerel/data/sample_info/sample_list tail_yaml
# Obs: output not possible to choose the folder, it will appear in same folder you run the script
# input is a sample_file name with one line for each sample name (no path)
# output: as a tail of yaml file for Paleomix, with 4 lines for each sample with the name/path

import sys

_, infile, outfile = sys.argv


# opening the input file (=infile) and going through
# all the lines in FASTA file
#with open("filename") as data:
x = 0
with open(infile, 'r') as data, open(outfile, 'w') as outfile:
        lines = data.readlines()
        for line in lines:
                content = "Hey, this is {}".format(line)
                name_ind2 = line.strip()
                #name_ind = "".join(map(str,name_ind2))
                outfile.write("{}:\n".format(name_ind2))
                outfile.write("  {}:\n".format(name_ind2))
                outfile.write("    {}:\n".format(name_ind2))
                #outfile.write("      Lane_1: /home/projects/dp_00007/people/bmen/Mackerel/data/demult_samples/{}.{{Pair}}.fq.gz\n".format(name_ind2))
                outfile.write("      Lane_1: /home/projects/dp_00007/people/bmen/Mackerel/steps/process_reads/processed_{}/{}.AllReads.fastq.gz\n".format(name_ind2,name_ind2))
outfile.close()
```

Append the first part of the yaml file with the second part (the names and paths of the input FASTQ files for each individual):
```
cat head_final_newGenome_yaml tail_yaml > paleo_lib01.yaml
```

Once we have prepared the yaml file needed by Paleomix, we run Paleomix using:
```
# Load all required modules for the job
module load tools
module load ngs
# Modules needed for PALEOMIX
module load intel/redist/2019
module load intel/perflibs/2019
module load gcc
module load R/3.5.0
module load anaconda2/4.4.0
#module load gcc/7.2.0
module load paleomix/1.2.13.2
module load java/1.8.0
module load adapterremoval/2.2.2
module load samtools/1.8
module load picard-tools/2.18.4
module load bwa/0.7.16a
module load bowtie2/2.3.4.1
module load R/3.5.0
module load mapdamage/2.0.6 # check R packages are present by "mapDamage --check-R-packages"
module load gatk/4.0.8.1

# Paleomix line:
paleomix bam_pipeline run paleo_lib01.yaml --max-threads 40 --bwa-max-threads 10 --adapterremoval-max-threads 10 --destination /home/projects/dp_00007/people/bmen/Mackerel/steps/Paleomix
```

# Gstacks
Create loci from the mapped sequences (.bam files):
```
# Load all required modules for the job
module load tools
module load stacks/2.60

# Remember! Rename files if this has not been done before (output from Paleomix adds genome name)
# OR do another pop_file with the new name (that is what is done here: popmap_gstacks)
# Pop map is as follows (I edit it in this case in excel, at individuals_info.csv file)
# E.g.
#NorwegianSea_NwS_295.GCA_021039105.1_S.colias_p1.0(tab)NorwegianSea_NwS_295
#NorwegianSea_NwS_296.GCA_021039105.1_S.colias_p1.0(tab)NorwegianSea_NwS_296
#NorwegianSea_NwS_297.GCA_021039105.1_S.colias_p1.0(tab)NorwegianSea_NwS_297

# Building loci from the aligned paired-end data
# I removed the option --rm-pcr-duplicates because unfortunately we have no way to know pcr duplicates
gstacks -I ../steps/Paleomix -M ../data/sample_info/popmap_gstacks -O ../steps/stacks/ -t 40
```

# Populations
We call SNPs by using populations from STACKS. We also calculate Hardy-Weinberg deviation, population statistics, f-statistics and smooth the statistics across the genome.
```
# Load all required modules for the job
module load tools
module load stacks/2.60

# Run populations
populations -P ../steps/stacks/ -M ../data/sample_info/popmap_gstacks -r 0.8 --vcf --genepop --fstats --smooth --hwe -t 40
```
