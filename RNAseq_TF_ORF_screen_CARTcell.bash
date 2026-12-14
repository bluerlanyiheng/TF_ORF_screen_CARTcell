#!/bin/bash
# conda rna
# process the fastq with adapter
filepath=/path/to/fastq_files;
fastq1Pattern=_R1.fastq.gz # example: _1.clean.fq.gz
workpath=/path/to/output/Results;
paired=true; # false or true
species=human; #human or mouse

# print software version
trim_galore=/path/to/TrimGalore-0.6.10/trim_galore
salmon=/path/to/salmon-1.9.0_linux_x86_64/bin/salmon
echo `fastqc --version`;
echo `multiqc --version`;


# select species
if [ "$species" = "human" ]; then
    echo "Reference genome version GRCh38.p13";
    salmon_index=/path/to/salmon_index/hg38_salmon_transcript;
    gtf=/path/to/salmon_index/human_transcript_gene_map.xls;
else
    echo "Reference genome version GRCm39.p6";
    salmon_index=/path/to/salmon_index/GRCm39_transcripts_index;
    gtf=/path/to/salmon_index/mouse_transcript_gene_map.xls;
fi

mkdir $workpath/1.preTrim_fastqc;
preTrim_fastqc=$workpath/1.preTrim_fastqc;
mkdir $workpath/2.trimGalore_result;
trimGalore_result=$workpath/2.trimGalore_result;
mkdir $workpath/3.afterTrim_fastqc;
afterTrim_fastqc=$workpath/3.afterTrim_fastqc;
mkdir $workpath/4.salmon_result;
salmon_result=$workpath/4.salmon_result;

if $paired; then
    echo "Sequencing type is paired-end";
    fastq2Pattern=$(echo ${fastq1Pattern} | sed 's/1/2/')
    fastq1=$(find ${filepath} -regex ".*${fastq1Pattern}" | sort)
    for file1 in $fastq1
    do
    file2=$(echo $file1 | sed "s/${fastq1Pattern}/${fastq2Pattern}/");
    fileName=$(echo $file1 | sed 's/^.*\///');
    fileName=$(echo $fileName | sed "s/${fastq1Pattern}//");

    echo "Step1: Runing fastqc for ${fileName}...";
    mkdir $preTrim_fastqc/$fileName;
    fastqc -o "${preTrim_fastqc}/${fileName}" -t 16 -q $file1 $file2;

    echo "Step2: Runing trim_galore for ${fileName}...";
    mkdir $trimGalore_result/$fileName;
    /path/to/TrimGalore-0.6.10/trim_galore --phred33 --paired --gzip -o $trimGalore_result/$fileName -j 24 $file1 $file2;

    file1_trim=$(find $trimGalore_result/$fileName -regex ".*_val_1.fq.gz" | sort);
    file2_trim=$(find $trimGalore_result/$fileName -regex ".*_val_2.fq.gz" | sort);

    echo "Step3: Runing fastqc for ${fileName}...";
    mkdir $afterTrim_fastqc/$fileName;
    fastqc -o "$afterTrim_fastqc/${fileName}" -t 16 -q $file1_trim $file2_trim;

    echo "Step4: Runing salmon for ${fileName}...";
    mkdir $salmon_result/$fileName;
    $salmon quant -i $salmon_index -l A \
    -1 $file1_trim -2 $file2_trim -g $gtf -p 32 \
    --validateMappings -o $salmon_result/$fileName;
    done
else
    echo "Sequencing type is single-end";
    fastq1=$(find ${filepath} -regex ".*${fastq1Pattern}" | sort)
    for file1 in $fastq1
    do
    fileName=$(echo $file1 | sed 's/^.*\///');
    fileName=$(echo $fileName | sed "s/${fastq1Pattern}//");

    echo "Step1: Runing fastqc for ${fileName}...";
    mkdir $preTrim_fastqc/$fileName;
    fastqc -o "${preTrim_fastqc}/${fileName}" -t 16 -q $file1;

    echo "Step2: Runing trim_galore for ${fileName}...";
    mkdir $trimGalore_result/$fileName;
    /path/to/TrimGalore-0.6.10/trim_galore --phred33 --gzip -o $trimGalore_result/$fileName -j 24 $file1;

    file1_trim=$(find $trimGalore_result/$fileName -regex ".*_trimmed.fq.gz" | sort);

    echo "Step3: Runing fastqc for ${fileName}...";
    mkdir $afterTrim_fastqc/$fileName;
    fastqc -o "$afterTrim_fastqc/${fileName}" -t 16 -q $file1_trim;

    echo "Step4: Runing salmon for ${fileName}...";
    mkdir $salmon_result/$fileName;
    $salmon quant -i $salmon_index -l A \
    -r $file1_trim -g $gtf -p 32 \
    --validateMappings -o $salmon_result/$fileName;
    done
fi
multiqc "${preTrim_fastqc}" -o "${preTrim_fastqc}";
multiqc "${afterTrim_fastqc}" -o "${afterTrim_fastqc}";
# count mapping rate
salmon_file=$(find $salmon_result -regex ".*salmon_quant.log" | sort);
for file in $salmon_file
do
    fileName=$(echo $file | sed 's/.*4.salmon_result\///');
    fileName=$(echo $fileName | sed 's/\/logs.*//');
    mappingRate=`grep "Mapping rate =" $file | awk '{print $NF}'`;
    totalReads=`grep "Observed " $file | awk '{print $2}'`;
    echo $fileName $totalReads $mappingRate >> $salmon_result/MappingRate.txt;
done
echo "Finish";