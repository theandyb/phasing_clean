# Phasing Algorithm Evaluation with Synthetic Diploids

## Citation

This repository archives the scripts and workflows used to generate the results in our manuscript. If you use or adapt this code or reference our benchmark findings, please cite our preprint:

> Beck, A. T., Kang, H. M., & Zöllner, S. (2025). *A Benchmark of Modern Statistical Phasing Methods*. bioRxiv. https://doi.org/10.1101/2025.06.24.660794

```bibtex
@article{Beck2025_PhasingBenchmark,
  author  = {Beck, Andrew T. and Kang, Hyun Min and Z{\"o}llner, Sebastian},
  title   = {A Benchmark of Modern Statistical Phasing Methods},
  journal = {bioRxiv},
  year    = {2025},
  doi     = {10.1101/2025.06.24.660794},
  url     = {[https://www.biorxiv.org/content/10.1101/2025.06.24.660794](https://www.biorxiv.org/content/10.1101/2025.06.24.660794)}
}
```

## Data included in this repository

- `data/1kgp/unrelated_subjects.txt`: List of sample IDs for the 2,504 unrelated individuals from 1000 Genomes Project (1kGP) Phase 3
- `data/1kgp/unrelated_subj.tsv`: Filtered and reformatted version of the [1kGP 2,504 high-coverage sequence index](http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/1000G_2504_high_coverage.sequence.index).
- `data/1kgp/subject_info.csv`: Sample metadata containing `SAMPLE_NAME`, `POPULATION`, `SUPER` (superpopulation), `fatherID`, `motherID`, and `sex` (`1` = male, `2` = female).

## Misc Reference Data

Chromosome sizes and windows:

```bash         
curl https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes > data/hg38.chrom.sizes
cat data/hg38.chrom.sizes | grep 'chrX\s' > data/chrX.sizes

for i in `seq 1 22`; do
echo $i
cat data/hg38.chrom.sizes | grep "chr${i}\s" > data/chr${i}.sizes
bedtools makewindows -g data/chr${i}.sizes -w 10000 > data/chr${i}_10k.bed
done

```

DeCODE sex averaged genetic maps

```bash
mkdir -p data/decode
for chr in $(seq 1 22) X; do
    bigWigToBedGraph -chrom=chr${chr} \
        http://hgdownload.soe.ucsc.edu/gbdb/hg38/recombRate/recombAvg.bw \
        stdout > data/decode/chr${chr}_recomb.bed
done
```

1kGP genetic maps

```bash
for chr in $(seq 1 22) X; do
    bigWigToBedGraph -chrom=chr${chr} \
        http://hgdownload.soe.ucsc.edu/gbdb/hg38/recombRate/recomb1000GAvg.bw \
        stdout > data/1kgp/chr${chr}_recomb.bed
done
```

1kgp pilot mask:

```bash
curl -s ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/working/20160622_genome_mask_GRCh38/PilotMask/20160622.allChr.pilot_mask.bed > data/1kgp/pilot_mask.bed

grep -P "^chrX\t" data/1kgp/pilot_mask.bed > data/1kgp/chrX_pilot_mask.bed

for i in $(seq 1 22); do
    mkdir -p data/1kgp/chr${i}
    grep -P "^chr${i}\t" data/1kgp/pilot_mask.bed > data/1kgp/chr${i}/chr${i}_pilot_mask.bed
done
```

### Genetic maps for phasing

#### Beagle

For this map, we need to append the string 'chr' to the beginning of each row to match the chromosome naming convention of the VCF and fasta files. Note: these come from HapMap

```bash
mkdir -p data/ref_maps/beagle
wget -P data/ref_maps/beagle https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip
unzip -j data/ref_maps/beagle/plink.GRCh38.map.zip "chr_in_chrom_field/*" -d data/ref_maps/beagle/
rm data/ref_maps/beagle/plink.GRCh38.map.zip

for f in data/ref_maps/beagle/plink.chrchr*.map; do
    mv "$f" "${f/chrchr/chr}"
done
```

#### Eagle

The eagle software includes the map in a directory named `tables`. It also is from HapMap, but has been reformatted.

#### SHAPEIT

SHAPEIT5 provides a map in the directory under which it is installed in the subdirectory `resources/maps/b38`


## Downloading and Processing X Chromosome Reference Data

To generate our synthetic diploids, we use start with the [1000 Genomes Project 30x on GRCh38 Phased VCF](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/) for chromosome X:

```bash

aria2c -x 16 -s 16 -k 1M \
    ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz \
    -d data/1kgp -o chrX.vcf.gz
curl ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz.tbi \
    -o data/1kgp/chrX.vcf.gz.tbi
```

We apply the following filtering steps to the raw chromosome X VCF:

1. Subset to the 2,504 unrelated 1kGP Phase 3 samples (`data/1kgp/unrelated_subjects.txt`).
2. Remove the pseudoautosomal regions PAR1 (`chrX:10001-2781479`) and PAR2 (`chrX:155701382-156030895`).
3. Apply the 1kGP pilot genome accessibility mask (`data/1kgp/chrX_pilot_mask.bed`) to remove hard-to-sequence regions.
4. Retain SNPs only (`--types snps`).
5. Strip excess `INFO` and `FORMAT` annotations (`INFO/AF`, `INFO/AC`, `INFO/CM`, and `FORMAT/GT` only).
6. Remove multiallelic sites (positions appearing on more than one record).
7. Remove singleton variants.

First, apply sample, PAR, SNP, annotation, and accessibility mask filters:

```bash
bcftools view -Ov --types snps -S data/1kgp/unrelated_subjects.txt data/1kgp/chrX.vcf.gz | \
bcftools view -Ov -t ^chrX:10001-2781479 | \
bcftools view -Ov -t ^chrX:155701382-156030895 | \
bcftools annotate -x ^INFO/AF,INFO/AC,INFO/CM,^FORMAT/GT | \
bedtools intersect -a - -b data/1kgp/chrX_pilot_mask.bed -wa -header | \
bcftools view -Ob > data/1kgp/chrX_2504_snps_noPAR.bcf
```

We also want to remove positions that have more than one entry (multiallelic sites):

```bash    
bcftools query -f "%POS\n" data/1kgp/chrX_2504_snps_noPAR.bcf | \
awk '{count[$1]++} END {for (key in count) {if (count[key] > 1) {print key}}}' | \
sort -n | \
sed -e 's/^/chrX\t/' > data/1kgp/repeat_sites.txt

bcftools view -T ^data/1kgp/repeat_sites.txt -Ob data/1kgp/chrX_2504_snps_noPAR.bcf > data/1kgp/chrX_2504_snps_noPAR2.bcf
mv data/1kgp/chrX_2504_snps_noPAR2.bcf data/1kgp/chrX_2504_snps_noPAR.bcf
```

This removes 16437 sites.

And finally, we will remove singletons as well:

```bash
bcftools view -Ov data/1kgp/chrX_2504_snps_noPAR.bcf | vcftools --singletons --vcf -
awk '{if ($1 == "chrX") print($1"\t"$2)}' out.singletons > data/1kgp/singletons.txt
rm out.log out.singletons

bcftools view -Ou -T ^data/1kgp/singletons.txt data/1kgp/chrX_2504_snps_noPAR.bcf | \
bcftools +fill-tags -Ob -- -t AF,AC,AN,MAF > data/1kgp/chrX_2504_snps_noPAR_noSing.bcf
```

In our analyses, we found this to remove 438,425 sites. The final bcf file contains 1,722,954 sites.

### Optional MAF-filtered subset

For analyses excluding rare variants ($\text{MAF} \le 0.001$), filter the non-singleton BCF as follows:

```bash
# Remove variants with MAF <= 0.001
bcftools view -i 'MAF[0]>0.001' -Ob data/1kgp/chrX_2504_snps_noPAR_noSing.bcf > data/1kgp/chrX_2504_snps_noPAR_noSing_noRare.bcf
```

### MAF distribution in X

Export per-site minor allele frequencies (`MAF`), allele counts (`AC`), and allele numbers (`AN`) across the filtered chromosome X panel to a tab-delimited table (`data/1kgp/chrX_freq.tsv`; columns: `CHROM`, `POS`, `MAF`, `AC`, `AN`):

```bash
bcftools query -f "%CHROM\t%POS\t%AF\t%AC\t%AN\n" data/1kgp/chrX_2504_snps_noPAR_noSing.bcf | \
  awk '{maf = (1-$3 < $3 ? 1-$3 : $3); print($1"\t"$2"\t"maf"\t"$4"\t"$5)}' > data/1kgp/chrX_freq.tsv
```

### GC Content in Windows on X and autosomes

```bash
curl ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz > data/ref_GRCh38.fna.gz
gunzip data/ref_GRCh38.fna.gz
fastaindex -f data/ref_GRCh38.fna -i data/ref_GRCh38.fna.in
fastafetch -f data/ref_GRCh38.fna -i data/ref_GRCh38.fna.in -q "chrX" > data/chrX.fasta

for i in `seq 1 22`; do
echo $i
fastafetch -f data/ref_GRCh38.fna -i data/ref_GRCh38.fna.in -q "chr${i}" > data/chr${i}.fasta
bedtools complement -i data/1kgp/chr${i}/chr${i}_pilot_mask.bed -g data/chr${i}.sizes | bedtools sort > data/mask_pilot_${i}_fasta.bed
bedtools maskfasta -fi data/chr${i}.fasta -bed data/mask_pilot_${i}_fasta.bed -fo data/chr${i}_mask.fasta
samtools faidx data/chr${i}_mask.fasta
bedtools makewindows -g data/chr${i}.sizes -w 1000 | sort -k 1,1V -k2,2n > data/chr${i}.1kb.sorted.bed
bedtools nuc -fi data/chr${i}_mask.fasta -bed data/chr${i}.1kb.sorted.bed > data/chr${i}_gc1kb_pilot.bed
done

for i in `seq 1 22`; do
echo $i
fastafetch -f data/ref_GRCh38.fna -i data/ref_GRCh38.fna.in -q "chr${i}" > data/chr${i}.fasta
samtools faidx data/chr${i}.fasta
bedtools nuc -fi data/chr${i}.fasta -bed data/chr${i}.1kb.sorted.bed > data/chr${i}_gc1kb_noMask.bed
done


bedtools maskfasta -fi data/chrX.fasta -bed data/mask_pilot_X_fasta.bed -fo data/chrX_mask.fasta
samtools faidx data/chrX_mask.fasta
bedtools makewindows -g data/chrX.sizes -w 1000 | sort -k 1,1V -k2,2n > data/chrX.1kb.sorted.bed
bedtools nuc -fi data/chrX_mask.fasta -bed data/chrX.1kb.sorted.bed > data/chrX_gc1kb_pilot.bed
bedtools nuc -fi data/chrX.fasta -bed data/chrX.1kb.sorted.bed > data/chrX_gc1kb.bed

```

## Downloading and processing Autosomes

For our analysis of trios, we need to download both the phased and unphased VCFs from 1kGP:

```bash
# Phased autosomal VCFs and indexes
for chrom in `seq 1 22`; do
    mkdir -p "data/1kgp/chr${chrom}"
    aria2c -c -x 16 -s 16 -k 1M \
        "ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr${chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz" \
        -d "data/1kgp/chr${chrom}" -o "chr${chrom}_phased.vcf.gz"
    aria2c -c -x 4 -s 4 \
        "ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr${chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz.tbi" \
        -d "data/1kgp/chr${chrom}" -o "chr${chrom}_phased.vcf.gz.tbi"
done
```

### Phased Autosomal VCFs

For the phased autosomal VCFs (`chr1`–`chr22`), we apply the following preprocessing steps:

1. **Annotation cleanup & SNP filtering:** Strip excess `INFO`/`FORMAT` tags (retaining `INFO/AF`, `INFO/AC`, and `FORMAT/GT`) and keep SNPs only (`-v snps`).
2. **Multiallelic removal:** Exclude positions with multiple entries (`repeat_sites_phased.txt`).
3. **Accessibility masking:** Restrict to regions passing the 1kGP pilot genome accessibility mask (`chr${chrom}_pilot_mask.bed`).
4. **Singleton removal:** Identify and remove singleton variants across the 3,202-sample panel (`singletons_phased.txt`).
5. **Unrelated subsetting:** Generate a secondary subset restricted to the 2,504 unrelated individuals (`*_2504.bcf`) alongside the full trio-inclusive panel (`*_noSing.bcf`).

```bash
# 1. Strip excess annotations and retain SNPs only
for chrom in `seq 1 22`; do
    (bcftools annotate -x ^INFO/AF,INFO/AC,^FORMAT/GT "data/1kgp/chr${chrom}/chr${chrom}_phased.vcf.gz" | \
     bcftools view -v snps -Ob > "data/1kgp/chr${chrom}/chr${chrom}_phased.bcf") &
done
wait

# 2. Identify and remove duplicate-position (multiallelic) sites
for chrom in `seq 1 22`; do
    (bcftools query -f "%POS\n" "data/1kgp/chr${chrom}/chr${chrom}_phased.bcf" | \
     awk '{count[$1]++} END {for (key in count) {if (count[key] > 1) {print key}}}' | \
     sort -n | \
     sed -e "s/^/chr${chrom}\t/" > "data/1kgp/chr${chrom}/repeat_sites_phased.txt") &
done
wait

for chrom in `seq 1 22`; do
    (bcftools view -T ^"data/1kgp/chr${chrom}/repeat_sites_phased.txt" -Ob "data/1kgp/chr${chrom}/chr${chrom}_phased.bcf" > "data/1kgp/chr${chrom}/chr${chrom}_phased_biallelic.bcf") &
done
wait

# 3. Apply the 1kGP pilot accessibility mask
for chrom in `seq 1 22`; do
    (bcftools view "data/1kgp/chr${chrom}/chr${chrom}_phased_biallelic.bcf" | \
     bedtools intersect -a - -b "data/1kgp/chr${chrom}/chr${chrom}_pilot_mask.bed" -wa -header | \
     bcftools view -Ob > "data/1kgp/chr${chrom}/chr${chrom}_phased_mask.bcf") &
done
wait

# 4. Identify and remove singleton sites
for chrom in `seq 1 22`; do
    (bcftools view "data/1kgp/chr${chrom}/chr${chrom}_phased_mask.bcf" | \
     vcftools --singletons --out phased_${chrom} --vcf -) &
done
wait

for chrom in `seq 1 22`; do
    awk -v var="$chrom" '{if ($1 == "chr"var) print($1"\t"$2)}' phased_${chrom}.singletons > "data/1kgp/chr${chrom}/singletons_phased.txt"
    rm phased_${chrom}.log phased_${chrom}.singletons
done

for chrom in `seq 1 22`; do
    (bcftools view -Ob -T ^"data/1kgp/chr${chrom}/singletons_phased.txt" "data/1kgp/chr${chrom}/chr${chrom}_phased_mask.bcf" > "data/1kgp/chr${chrom}/chr${chrom}_phased_mask_noSing.bcf") &
done
wait

# 5. Subset to the 2,504 unrelated individuals and index
for chrom in `seq 1 22`; do
    (bcftools view -Ob -S data/1kgp/unrelated_subjects.txt "data/1kgp/chr${chrom}/chr${chrom}_phased_mask_noSing.bcf" > "data/1kgp/chr${chrom}/chr${chrom}_phased_mask_noSing_2504.bcf") &
done
wait

for chrom in `seq 1 22`; do
    (bcftools index "data/1kgp/chr${chrom}/chr${chrom}_phased_mask_noSing.bcf" && \
     bcftools index "data/1kgp/chr${chrom}/chr${chrom}_phased_mask_noSing_2504.bcf") &
done
wait

echo "Done!"
```

### Unphased Autosomal VCF

Because the raw recalibrated unphased VCFs are very large, we download and filter them **one chromosome at a time**—immediately restricting to biallelic SNPs overlapping our filtered phased panel (`chr${chrom}_phased_mask_noSing.bcf`) and removing the raw VCFs before moving to the next chromosome:

1. **Download:** Fetch `chr${chrom}_unphased.vcf.gz` and its `.tbi` index via `aria2c`.
2. **Annotation cleanup & SNP filtering:** Retain `INFO/AF`, `INFO/AC`, `INFO/DP`, and `FORMAT/GT`, keeping SNPs only (`-v snps`).
3. **Site intersection & biallelic harmonization:** Intersect with `chr${chrom}_phased_mask_noSing.bcf`, enforce biallelic status (`-m2 -M2`) in the unphased BCF (`chr${chrom}_unphased_overlap.bcf`), and restrict the phased BCFs (`chr${chrom}_phased_overlap.bcf` and `chr${chrom}_phased_overlap_2504.bcf`) to the exact same biallelic site set.
4. **Disk cleanup:** Remove the raw unphased `.vcf.gz` and `.tbi` files after each chromosome completes.

```bash
# Unphased autosomal VCFs and indexes
for chrom in `seq 1 22`; do
    mkdir -p "data/1kgp/chr${chrom}"
    aria2c -c -x 16 -s 16 -k 1M \
        "ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr${chrom}.recalibrated_variants.vcf.gz" \
        -d "data/1kgp/chr${chrom}" -o "chr${chrom}_unphased.vcf.gz"
    aria2c -c -x 4 -s 4 \
        "ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr${chrom}.recalibrated_variants.vcf.gz.tbi" \
        -d "data/1kgp/chr${chrom}" -o "chr${chrom}_unphased.vcf.gz.tbi"

    # 2. Strip excess annotations, retain SNPs only, and index
    bcftools annotate -x ^INFO/AF,INFO/AC,INFO/DP,^FORMAT/GT "data/1kgp/chr${chrom}/chr${chrom}_unphased.vcf.gz" | \
        bcftools view -v snps -Ob > "data/1kgp/chr${chrom}/chr${chrom}_unphased.bcf"
    bcftools index "data/1kgp/chr${chrom}/chr${chrom}_unphased.bcf"

    # 3. Intersect with phased panel and keep sites strictly biallelic in both
    bcftools isec -n~11 -c all "data/1kgp/chr${chrom}/chr${chrom}_phased_mask_noSing.bcf" "data/1kgp/chr${chrom}/chr${chrom}_unphased.bcf" > "data/1kgp/chr${chrom}/overlap_sites.txt"

    bcftools view -T "data/1kgp/chr${chrom}/overlap_sites.txt" "data/1kgp/chr${chrom}/chr${chrom}_unphased.bcf" | \
        bcftools view -m2 -M2 -Ob > "data/1kgp/chr${chrom}/chr${chrom}_unphased_overlap.bcf"

    bcftools query -f "%CHROM\t%POS\n" "data/1kgp/chr${chrom}/chr${chrom}_unphased_overlap.bcf" > "data/1kgp/chr${chrom}/overlap_sites_biallelic.txt"

    bcftools view -T "data/1kgp/chr${chrom}/overlap_sites_biallelic.txt" -Ob "data/1kgp/chr${chrom}/chr${chrom}_phased_mask_noSing.bcf" > "data/1kgp/chr${chrom}/chr${chrom}_phased_overlap.bcf"
    bcftools view -Ob -S data/1kgp/unrelated_subjects.txt "data/1kgp/chr${chrom}/chr${chrom}_phased_overlap.bcf" > "data/1kgp/chr${chrom}/chr${chrom}_phased_overlap_2504.bcf"

    # 4. Remove raw unphased files to save disk space
    rm -f "data/1kgp/chr${chrom}/chr${chrom}_unphased.vcf.gz" \
          "data/1kgp/chr${chrom}/chr${chrom}_unphased.vcf.gz.tbi" \
          "data/1kgp/chr${chrom}/chr${chrom}_unphased.bcf" \
          "data/1kgp/chr${chrom}/chr${chrom}_unphased.bcf.csi"
done
```

### Extract additional information from vcf

Identify positions where all three members of a trio (mother, father, and child) are heterozygous (`0/1`), which cannot be phased via Mendelian transmission alone. First, generate the sample lists for the 602 1kGP trios (`code/trio_family_lists.R`) and submit the SLURM batch job (`code/batch_triple_hets.sh`) to extract triple-heterozygous positions per trio (`sample_1.tsv`–`sample_602.tsv`), then aggregate per-trio site counts into `output/trio_phase_${chrom}/triple_het.tsv` (columns: `trio_index`, `triple_het_count`):

```bash
# Create required input and SLURM output directories
mkdir -p "data/1kgp/chr1/triple_het/trio_lists"
for chrom in `seq 1 22`; do
    mkdir -p "data/1kgp/chr${chrom}/triple_het"
    mkdir -p "output/trio_phase_${chrom}/slurm"
done

# Generate trio sample lists and extract triple-heterozygous sites via SLURM
Rscript code/trio_family_lists.R
sbatch code/batch_triple_hets.sh

# Once SLURM jobs complete, aggregate triple-het counts per trio (1..602)
for chrom in `seq 1 22`; do
    rm -f "output/trio_phase_${chrom}/triple_het.tmp"
    for i in `seq 1 602`; do
        wc -l "data/1kgp/chr${chrom}/triple_het/sample_${i}.tsv" >> "output/trio_phase_${chrom}/triple_het.tmp"
    done
    awk '{print(NR"\t"$1)}' "output/trio_phase_${chrom}/triple_het.tmp" > "output/trio_phase_${chrom}/triple_het.tsv"
    rm "output/trio_phase_${chrom}/triple_het.tmp"
done
```

## Phasing Synthetic Diploids

First, we sample males from the same sub-populations using the script `code/sample_X_pairs.R`. This generates the file `data/sample_pairs.csv`.

We then submit the batch script `code/batch_phase_sd.sh` to generate the synthetic diploids and their unique reference panel, phase using Beagle5, Eagle2, and SHAPEIT5, and compare the inferred phase to the original haplotypes. Note: you will need to change the variables to reflect the paths on your own computer.

Additional steps:

1.Annotate each heterozygous position with CpG status and 3-mer motif (`code/batch_annotate_het.sh`)
2.Generate `phased_size.txt` in the directory `output/switch_errors/het_loc`

```
for i in `seq 1 1000`; do
size=$(awk 'NR == 1 {val = $2}END{print $2 - val}' output/switch_errors/het_loc/pair_${i}_het_loc.txt)
echo $i"\t"$size >> output/switch_errors/het_loc/phased_size.txt
done
```

3.Generate count of heterozygous sites in each synthetic diploid:

```
for i in `seq 1 1000`; do
wc -l output/switch_errors/het_loc/pair_${i}_het_loc.txt >> output/switch_errors/het_pos_count.tmp
done

awk '{print(NR"\t"$1)}' output/switch_errors/het_pos_count.tmp > output/switch_errors/het_pos_count.tsv
```

4.Count number of hets that are at CpG sites for each synthetic diploid

```
for i in `seq 1 1000`; do
awk -F',' '{n_cpg += $3}END{print(n_cpg)}' output/switch_errors/het_loc/annotated/pair_${i}.csv  >> output/switch_errors/het_cpg_count.tmp
done

awk '{print(NR"\t"$1)}' output/switch_errors/het_cpg_count.tmp > output/switch_errors/het_cpg_count.tsv
```

5. Get maf at variant sites (note: this is done above and can be skipped here)

```
bcftools view data/1kgp/chrX_2504_snps_noPAR_noSing.bcf | vcftools --vcf - --freq --out chrX_freq
awk 'NR>1 {split($5,a,":");split($6,b,":");c = (a[2]<b[2])?a[2]:b[2]; print($1"\t"$2"\t"c)}' chrX_freq.frq > data/1kgp/chrX_maf.tsv
```

6. Get proportions of errors in maf categories: `code/maf_distributions.R`

## Phasing Trio Children

For each of the 602 children of the trios, we need to identify which samples need to be excluded from the reference panel when phasing (i.e., either removing the parents, the child themselves, or no one in the case neither the parents nor the child were part of the 2,504 phase 3 samples). The script in `code/trio_exclude_lists.R` generates a file for each child with a list of IDs to exclude from the reference panel for the children.


## Phasing autosomes

```
for chrom in `seq 1 22`; do
out_dir="/net/snowwhite/home/beckandy/research/phasing_clean/output/trio_phase_${chrom}"
mkdir -p $out_dir/mb_error_rate
mkdir -p $out_dir/beagle
mkdir $out_dir/eagle
mkdir $out_dir/shapeit
mkdir -p $out_dir/het_loc/annotated
mkdir $out_dir/truth
mkdir -p $out_dir/switch_errors/beagle/annotated
mkdir -p $out_dir/switch_errors/eagle/annotated
mkdir -p $out_dir/switch_errors/shapeit/annotated
done

for chrom in `seq 1 22`; do
out_dir="/net/snowwhite/home/beckandy/research/phasing_clean/output/trio_phase_${chrom}/no_th"
mkdir -p $out_dir/mb_error_rate
mkdir -p $out_dir/beagle
mkdir $out_dir/eagle
mkdir $out_dir/shapeit
mkdir -p $out_dir/het_loc/annotated
mkdir $out_dir/truth
mkdir -p $out_dir/switch_errors/beagle/annotated
mkdir -p $out_dir/switch_errors/eagle/annotated
mkdir -p $out_dir/switch_errors/shapeit/annotated
done
```

The batch script `code/batch_phase_trios.sh` submits a job to SLURM for each of the 602 trios and generates 4 phased VCFs: 1 with the "true" phase for the child, and 3 phases inferred using only the reference panel. The batch script `code/batch_compare_trio.sh` generates a list of switch error locations. A summary of these switches is generated by the script `code/trio_phase_results.R` and analysis is documented in `analysis/trio_phasing_results.Rmd`. We also extract some additional summary information on the samples (e.g., number of heterozygous sites)

```
for chrom in `seq 1 22`; do
(for i in `seq 1 602`; do wc -l output/trio_phase_${chrom}/het_loc/pair_${i}_het_loc.txt  >> output/trio_phase_${chrom}/het_pos_count.tmp; done) &
done
wait
echo "Done"

for chrom in `seq 1 22`; do 
(awk '{print(NR"\t"$1)}' output/trio_phase_${chrom}/het_pos_count.tmp > output/trio_phase_${chrom}/het_pos_count.tsv) &
done
wait
echo "Done"
```

### Count hets at CpG in each trio

```
for chrom in `seq 1 22`; do
(for i in `seq 1 602`; do awk -F',' '{n_cpg += $3}END{print(n_cpg)}' "output/trio_phase_${chrom}/no_th/het_loc/annotated/pair_${i}.csv" >> "output/trio_phase_${chrom}/no_th/het_cpg_count.tmp"; done) &
done
wait
echo "Done"

for chrom in `seq 1 22`; do
(awk '{print(NR"\t"$1)}' output/trio_phase_${chrom}/no_th/het_cpg_count.tmp > output/trio_phase_${chrom}/no_th/het_cpg_count.tsv) &
done
wait
echo "Done"
```

### Get maf at variant sites

```
for chrom in `seq 1 22`; do
(bcftools +fill-tags "data/1kgp/chr${chrom}/chr${chrom}_phased_overlap.bcf" -- -t AF | bcftools query -f "%CHROM\t%POS\t%AF\n" | awk '{maf = (1-$3 < $3 ? 1-$3 : $3); print($1"\t"$2"\t"maf)}' > "data/1kgp/chr${chrom}/chr${chrom}_freq.tsv") &
done
wait
echo "Done"
```

* `code/get_maf_at_errors_trio.R`: gets a list of all positions where an error occurs, with count of times it appears, along with maf
* `code/maf_categories_trio.R`: for each proband, get proportions of all error types by bin (output: `maf_props.csv`)
* `error_rates_per_bin.R`: gets rate of each error type in MB bin; this also generates an annotated heterozygous position file for each sample in which the error status for each method is included for each position

## Voting Approach

The scripts for submitting the SLURM job for the voting approach are `code/batch_vote_phase.sh` and `code/batch_vote_phase_trio.sh`. The switch errors are annotated using the SLURM job in `code/batch_annotate_switch_vote.sh`. A summary is generated by `code/vote_summary.R`

## Side Analyses

### Haplotypes around errors

For a single example, we will be looking at the first switch error observed in synthetic diploid number 1, which occurs inbetween positions 2804015 and 2862937 in chrX. We will define haplotypes based on the variants at these two positions, along with the next heterozygous position in synthetic diploid 1: 2887745

The correct haplotypes at these positions are: (1,0,1) and (0, 1, 0)

We obtain the haplotypes at these positions in the entire 2,504 individual sample as follows:

```
bcftools query -l data/1kgp/chrX_2504_snps_noPAR_noSing.bcf | tr '\n' ',' | sed -e 's/,$/\n/' | sed -e 's/^/pos,/' > scratch/haplotype_list.txt

bcftools query -f "%POS[,%GT]\n" -t chrX:3714940,chrX:3733925,chrX:3737426 data/1kgp/chrX_2504_snps_noPAR_noSing.bcf >> scratch/haplotype_list.txt
```

## Running phase_rare

As of now, the only output we are able to obtain are core dumps due to segfaults.

### Generating GLIMPSE chunks

Unfortunately, SHAPEIT5 does not provide a chunk file for chrX in it's resources. We therefore need to generate one ourselves.

Check if chrX_2504_snps_noPAR_noSing.bcf has AC and AN tags, if not add them:

```
bcftools +fill-tags data/1kgp/chrX_2504_snps_noPAR_noSing.bcf -Ob -o data/1kgp/chrX_2504_snps_noPAR_noSing_ACAN.bcf -- -t AN,AC
mv data/1kgp/chrX_2504_snps_noPAR_noSing_ACAN.bcf data/1kgp/chrX_2504_snps_noPAR_noSing.bcf
bcftools index data/1kgp/chrX_2504_snps_noPAR_noSing.bcf
```

We need to use the chunk program from GLIMPSE to split the genome into chunks. First let's generate a sites only version of the 1kgp bcf for chrX:

```
bcftools view -G -Oz -o data/1kgp/chrX_2504_snps_noPAR_noSing_sites.vcf.gz data/1kgp/chrX_2504_snps_noPAR_noSing.bcf
bcftools index data/1kgp/chrX_2504_snps_noPAR_noSing_sites.vcf.gz
``` 

Now we can use GLIMPSE_chunk to split the genome into chunks:

```
mkdir -p data/glimpse_chunks
glimpse_dir=/net/snowwhite/home/beckandy/software/glimpse/chunk/bin
${glimpse_dir}/GLIMPSE2_chunk --input data/1kgp/chrX_2504_snps_noPAR_noSing_sites.vcf.gz \
 --region chrX \
 --map /net/snowwhite/home/beckandy/software/shapeit5/shapeit5/resources/maps/b38/chrX.b38.gmap.gz\
 --sequential \
 --output data/glimpse_chunks/chrX_chunks.txt
```

I'm getting segmentation faults when using phase_rare with this chunk file, so I will try the 6cM version in the ukbb subdirectory:

```
wget https://raw.githubusercontent.com/odelaneau/shapeit5/refs/heads/main/resources/chunks/b38/UKB_WGS_200k/small_chunks_6cM/chunks_chrX.txt -O data/glimpse_chunks/chrX_chunks_6cM.txt
```
## Pipeline without rare variants

We evaluate the performance of the three methods on synthetic diploids constructed using X chromosomes sampled from male 1kGP samples with variants with maf > 0.001. 

1. `sbatch code/batch_phase_sd_noRare.sh` after ensuring required output directories exist