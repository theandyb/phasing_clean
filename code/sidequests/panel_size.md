# Reference Panel Size

## Intro

In our main analyses, for the synthetic diploids we utilize a reference panel of size 2,502; i.e., the 2504 unrelated individuals in the 1kGP sample minus the two which were utilized to make the synthetic diploid. Here we will evaluate the variation in error rates as we vary the number of samples in the reference panel.

## Adding More Samples

### HGDP Samples

Data were acquired from ftp://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/

```
cd data
mkdir hgdp
cd hgdp
wget ftp://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/hgdp_wgs.20190516.full.chrX.vcf.gz

bcftools annotate --remove ^INFO/AC,INFO/AF,INFO/AN,FORMAT/PGT,FORMAT/PID,FORMAT/PL,FORMAT/SB,FORMAT/RGQ hgdp_wgs.20190516.full.chrX.vcf.gz |\
bcftools view -Ob > hgdp_X.bcf
bcftools index hgdp_X.bcf
```

#### Merging with 1kGP

First, we need to get a list of sites in the 1kGP VCF file:

```
cd ../1kgp
bcftools query -f "%CHROM\t%POS\t%REF\t%ALT\n" chrX_2504_snps_noPAR_noSing.bcf > chrX_2504_snps_noPAR_noSing_sites.txt
```

and then merge with the HGDP VCF:

```
bcftools merge --force-samples chrX_2504_snps_noPAR_noSing.bcf ../hgdp/hgdp_X.bcf |\
bcftools view -T chrX_2504_snps_noPAR_noSing_sites.txt -Ob > chrX_1kGP_HGDP.bcf
```

ALTERNATIVELY: We can download the joint callset from gnomAD, and then reduce to the site list we generated above:

```
gcloud storage cp \
    gs://gcp-public-data--gnomad/release/3.1.2/vcf/genomes/gnomad.genomes.v3.1.2.hgdp_tgp.chrX.vcf.bgz \
    .

bcftools view -R chrX_2504_snps_noPAR_noSing_sites.txt gnomad.genomes.v3.1.2.hgdp_tgp.chrX.vcf.bgz |\
bcftools annotate -x ^INFO/AC,INFO/AN,INFO/AF,^FORMAT/GT |\
bcftools view -Ob > chrX_gnomad_hgdp_1kgp.bcf
```
