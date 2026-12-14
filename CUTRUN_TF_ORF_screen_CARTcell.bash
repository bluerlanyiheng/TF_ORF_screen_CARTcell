#!/bin/bash
# 231 server
#####################################################
#### remove the adapter by trim_galore or fastp #####
#####################################################

filepath=/path/to/raw_fastq_files;
fastq1Pattern=_R1.fq.gz; # example: _1.clean.fq.gz
workpath=/path/to/cutrun_analysis;
paired=true; # false or true
outName=1.trim_galore_out;
tools=trim_galore; # trim_galore or fastp

# print software version
echo `/path/to/TrimGalore-0.6.11/trim_galore --version`;
echo `fastp --version`;
echo `fastqc --version`;
echo `multiqc --version`;

removeAdapter_result=$workpath/$outName;
if [ ! -d $removeAdapter_result ]; then
  mkdir $removeAdapter_result;
fi

fastq1=$(find ${filepath} -regex ".*${fastq1Pattern}" | sort);
if $paired; then
  echo "Sequencing type is paired-end";
  fastq2Pattern=$(echo ${fastq1Pattern} | sed 's/_1/_2/');
  fastq2Pattern=$(echo ${fastq2Pattern} | sed 's/_R1/_R2/');
  for file1 in $fastq1
  do
    file2=$(echo $file1 | sed "s/${fastq1Pattern}/${fastq2Pattern}/");
    fileName=$(basename $file1);
    fileName=$(echo $fileName | sed "s/${fastq1Pattern}//");
    mkdir $removeAdapter_result/$fileName;
    cd $removeAdapter_result/$fileName;
    if [ "$tools" == "trim_galore" ];then
      echo "Runing trim_galore (-q 20 --length 20) for ${fileName}...";
      /path/to/TrimGalore-0.6.11/trim_galore --phred33 --paired --gzip --fastqc --fastqc_args "-t 16 -q -o ${removeAdapter_result}/${fileName}" -o $removeAdapter_result/$fileName -j 24 $file1 $file2;
    else
      echo "Runing fastp (-l 20 -q 20) for ${fileName}...";
      fastp -i $file1 -I $file2 -o $removeAdapter_result/$fileName/${fileName}_R1.trimmed.fastq.gz -O $removeAdapter_result/$fileName/${fileName}_R2.trimmed.fastq.gz \
      -l 20 -q 20 -w 16 \
      --unpaired1 $removeAdapter_result/$fileName/${fileName}_R1.unpaired.fastq.gz --unpaired2 $removeAdapter_result/$fileName/${fileName}_R2.unpaired.fastq.gz;
    fi
  done
else
  echo "Sequencing type is single-end";
  for file1 in $fastq1
  do
    fileName=$(basename $file1);
    fileName=$(echo $fileName | sed "s/${fastq1Pattern}//");
    mkdir $removeAdapter_result/$fileName;
    cd $removeAdapter_result/$fileName;
    if [ "$tools" == "trim_galore" ];then
      echo "Runing trim_galore (-q 20 --length 20) for ${fileName}...";
      /path/to/TrimGalore-0.6.10/trim_galore --phred33 --gzip --fastqc --fastqc_args "-t 16 -q -o ${removeAdapter_result}/${fileName}" -o $removeAdapter_result/$fileName -j 24 $file1;
    else
      echo "Runing fastp (-l 20 -q 20) for ${fileName}...";
      fastp -i $file1 -o $removeAdapter_result/$fileName/${fileName}.trimmed.fastq.gz \
      -l 20 -q 20 -w 16 \
      --failed_out $removeAdapter_result/$fileName/${fileName}_failed.fastq.gz;      
    fi
  done
fi
if [ "$tools" == "trim_galore" ];then
  multiqc $removeAdapter_result -o $removeAdapter_result;
fi



#!/bin/sh
#####################################################
################ CUT&RUN analysis ###################
#####################################################

filepath=/path/to/cutrun_analysis/1.trim_galore_out;
fastq1Pattern=_val_1.fq.gz; # example: _1.clean.fq.gz or _val_1.fq.gz
workpath=/path/to/cutrun_analysis;
paired=true; # false or true
species=human; #human or mouse
mapping_outName=2.mapping_out;
peak_outName=3.peak_calling_out;
maximumFragmentLength=1000;

# print software version
echo `fastqc --version`;
echo `bowtie2 --version`;
echo "picard `picard MarkDuplicates --version`";
echo `macs2 --version`;
echo `samtools --version`;
echo `bamCoverage --version`;
echo `bedtools --version`;
echo `featureCounts -v`;
echo `computeMatrix --version`;
echo `plotProfile --version`;

# select species
if [ "$species" = "human" ]; then
  echo "Reference genome version GRCh38.p13";
  Bowtie2_index=/path/to/reference/GRCh38_hg38.p13/bowtie2_index/GRCh38;
else
  echo "Reference genome version GRCm38.p6";
  # Bowtie2_index=/path/to/reference/GRCm38/bowtie2_index/GRCm38
fi

bowtie2_result=$workpath/$mapping_outName;
if [ ! -d $bowtie2_result ]; then
  mkdir $bowtie2_result;
fi
macs2_result=$workpath/$peak_outName;
if [ ! -d $macs2_result ]; then
  mkdir $macs2_result;
fi

fastq1=$(find ${filepath} -regex ".*${fastq1Pattern}" | sort);

for file1 in $fastq1
do
  fileName=$(echo $file1 | sed 's/^.*\///');
  fileName=$(echo $fileName | sed "s/${fastq1Pattern}//");
  mapping_output=$bowtie2_result/$fileName;
  mkdir $mapping_output;
  macs2_output=$macs2_result/$fileName;
  mkdir $macs2_output;

  if $paired; then
    echo "Sequencing type is paired-end";
    fastq2Pattern=$(echo ${fastq1Pattern} | sed 's/_1/_2/');
    fastq2Pattern=$(echo ${fastq2Pattern} | sed 's/_R1/_R2/');
    file2=$(echo $file1 | sed "s/${fastq1Pattern}/${fastq2Pattern}/");

    #################### step1: mapping ####################
    # https://hbctraining.github.io/Intro-to-ChIPseq/lessons/03_align_and_filtering.html
    echo "1.bowtie2 mapping (-sensitive -X ${maximumFragmentLength} --no-unal --no-mixed --no-discordant)";
    cd $mapping_output
    bowtie2 -p 36 -X $maximumFragmentLength \
    --no-unal --no-mixed --no-discordant \
    -x $Bowtie2_index -1 $file1 -2 $file2 \
    -S $mapping_output/$fileName.sam \
    --un-conc-gz $mapping_output/unmap.fastq.gz 2>Run.bowtie2.log;
    echo "bowtie2 Finish!";
  else
    echo "Sequencing type is single-end";
    #################### step1: mapping ####################
    echo "1.bowtie2 mapping (--very-sensitive -X ${maximumFragmentLength} --no-unal --no-mixed --no-discordant)";
    cd $mapping_output
    bowtie2 -p 36 --very-sensitive -X $maximumFragmentLength \
    --no-unal --no-mixed --no-discordant \
    -x $Bowtie2_index -U $file1 \
    -S $mapping_output/$fileName.sam \
    --un-gz $mapping_output/unmap.fastq.gz 2>Run.bowtie2.log;
    echo "bowtie2 Finish!";
  fi
  samtools view -@ 16 -Sb -h -o $fileName.bam $fileName.sam;
  samtools view -@ 16 -h $fileName.bam | grep -v chrM | samtools sort -@ 16 -O bam -o $fileName.sort.bam;
  samtools view -@ 16 -h -bq 30 -o $fileName.sort.q30.bam $fileName.sort.bam;
  rm $fileName.bam $fileName.sort.bam;
  bedtools bamtobed -i $fileName.sort.q30.bam > $fileName.sort.q30.bed;

  #################### step2: picard remove duplicates ####################
  echo "2.picard remove Duplicates";
  # remove 
  picard MarkDuplicates --REMOVE_DUPLICATES true \
  -I $fileName.sort.q30.bam \
  -O $fileName.sort.q30.rmdup_picard.bam \
  -M $fileName.sort.q30.rmdup_picard.txt;

  # check the duplicate removal
  picard EstimateLibraryComplexity \
  -I $fileName.sort.q30.rmdup_picard.bam \
  -O $fileName.sort.q30.rmdup_picard.check.txt;

  # InsertSizeMetrics
  picard CollectInsertSizeMetrics \
  -I $fileName.sort.q30.rmdup_picard.bam \
  -O insert_size_metrics.txt \
  -H insert_size_histogram.pdf;

  # normalize
  samtools index -@ 16 $fileName.sort.q30.rmdup_picard.bam;
  bamCoverage -p 16 --binSize 10 --normalizeUsing CPM -b $fileName.sort.q30.rmdup_picard.bam -o $fileName.bw;

  #################### step3: call peak ####################
  # https://training.galaxyproject.org/training-material/topics/epigenetics/tutorials/atac-seq/tutorial.html#peak-calling
  # https://www.plob.org/article/24651.html
  # https://yiweiniu.github.io/blog/2019/03/ATAC-seq-data-analysis-from-FASTQ-to-peaks/
  echo "3.Macs2 call peak (-B -p 0.0001)";
  cd $macs2_output;
  #peak macs annotation  
  macs2 callpeak -f BAMPE -B -p 0.0001 --call-summits \
  -t $mapping_output/$fileName.sort.q30.rmdup_picard.bam --name=${fileName} -g hs \
  --keep-dup all --outdir $macs2_output 2>Run.macs2.log;
  echo "MACS2 Finish!";
done

#### stat
echo -e "Sample\tTotalReads\tMappingRate\tMappedReads\trmdupMappedReads\tPercentDuplication\tlibraryComplexity\tTotalPeaks\tFRiP" > $workpath/Metrics.txt;
summary_file=$(find $bowtie2_result -regex ".*bowtie2.log" | sort);
for file in $summary_file
do
  fileName=$(echo $file | sed "s/.*${mapping_outName}\///");
  fileName=$(echo $fileName | sed 's/\/Run.bowtie2.log//');
  mappingRate=`grep "overall alignment rate" $file | awk '{print $1}'`;
  totalReads=`grep "reads; of these:" $file | awk '{print $1}'`;

  q30_mapped_reads=`grep "Unknown Library" ${bowtie2_result}/${fileName}/$fileName.sort.q30.rmdup_picard.txt | awk '{print $4}'`;
  q30_rmdup_mapped_reads=`grep "Unknown Library" ${bowtie2_result}/${fileName}/$fileName.sort.q30.rmdup_picard.txt | awk '{print $8}'`;
  q30_rmdup_mapped_reads=`expr $q30_mapped_reads - $q30_rmdup_mapped_reads`;
  libraryComplexity=`grep "Unknown Library" ${bowtie2_result}/${fileName}/$fileName.sort.q30.rmdup_picard.txt | awk '{print $11}'`;
  percent_duplication=`grep "Unknown Library" ${bowtie2_result}/${fileName}/$fileName.sort.q30.rmdup_picard.txt | awk '{print $10}'`;

  # Fraction of reads in peaks
  awk 'BEGIN{FS=OFS="\t"; print "GeneID\tChr\tStart\tEnd\tStrand"}{print $4, $1, $2+1, $3, "."}' $macs2_result/$fileName/${fileName}_peaks.narrowPeak > $macs2_result/$fileName/${fileName}.saf;
  featureCounts -p -T 12 -F SAF -a $macs2_result/$fileName/${fileName}.saf -o $macs2_result/$fileName/FRiP.txt $bowtie2_result/$fileName/$fileName.sort.q30.rmdup_picard.bam;
  TotalAlignments=`grep "Assigned" $macs2_result/$fileName/FRiP.txt.summary | awk '{print $2}'`;
  TotalAlignments=`expr $TotalAlignments / 2`;
  FRiP=`awk 'BEGIN{printf "%.2f%\n",('$TotalAlignments'/'$q30_rmdup_mapped_reads')*100}'`;

  # peak number
  peaks=`cat $macs2_result/$fileName/${fileName}_peaks.xls | grep ${fileName}_peak | wc -l`;

  #### whole genome region
  # plot heatmap
  cd $bowtie2_result/$fileName;
  computeMatrix reference-point --referencePoint TSS \
  -b 1000 -a 1000 \
  -R /path/to/annotation/UCSC.gencodeV43.hg38.bed \
  -S $bowtie2_result/$fileName/$fileName.bw \
  --skipZeros \
  --binSize 10 \
  --outFileNameMatrix $bowtie2_result/$fileName/outFileNameMatrix \
  -o $bowtie2_result/$fileName/plotMatrix.gz \
  -p 24 \
  --outFileSortedRegions $bowtie2_result/$fileName/regions_TSS.bed

  plotProfile -m $bowtie2_result/$fileName/plotMatrix.gz \
  -out $bowtie2_result/$fileName/TSS_enrichment_lineProfile.pdf \
  --samplesLabel $fileName --plotType lines --startLabel TSS --endLabel TES --plotFileFormat pdf \
  --plotHeight 10 --plotWidth 14 --yAxisLabel "Reads Density" \
  --refPointLabel "TSS"

  plotHeatmap -m $bowtie2_result/$fileName/plotMatrix.gz \
  -out $bowtie2_result/$fileName/TSS_enrichment_heatmapProfile.pdf \
  --samplesLabel sample_name \
  --startLabel TSS --endLabel TES \
  --plotFileFormat pdf

  #### peak region called by macs2
  computeMatrix reference-point --referencePoint TSS \
  -b 1000 -a 1000 \
  -R $macs2_result/$fileName/${fileName}_peaks.narrowPeak \
  -S $bowtie2_result/$fileName/$fileName.bw \
  --skipZeros \
  --binSize 10 \
  --outFileNameMatrix $macs2_result/$fileName/outFileNameMatrix \
  -o $macs2_result/$fileName/plotMatrix.gz \
  -p 24 \
  --outFileSortedRegions $macs2_result/$fileName/regions_TSS.bed

  plotProfile -m $macs2_result/$fileName/plotMatrix.gz \
  -out $macs2_result/$fileName/TSS_enrichment_lineProfile.pdf \
  --samplesLabel $fileName --plotType lines --startLabel TSS --endLabel TES --plotFileFormat pdf \
  --plotHeight 10 --plotWidth 14 --yAxisLabel "Reads Density" \
  --refPointLabel "TSS"

  plotHeatmap -m $macs2_result/$fileName/plotMatrix.gz \
  -out $macs2_result/$fileName/TSS_enrichment_heatmapProfile.pdf \
  --samplesLabel sample_name \
  --startLabel TSS --endLabel TES \
  --plotFileFormat pdf 

  echo -e $fileName"\t"$totalReads"\t"$mappingRate"\t"$q30_mapped_reads"\t"$q30_rmdup_mapped_reads"\t"$percent_duplication"\t"$libraryComplexity"\t"$peaks"\t"$FRiP >> $workpath/Metrics.txt;
done