## calculate the mutation frequencies of the chromosomes included in the panels


# download the chromosomes you are interested in
cd ../GROUP/DATA/malariagen_pf8/VCF
for item in Pf3D7_01_v3 Pf3D7_03_v3 Pf3D7_11_v3 Pf3D7_13_v3 Pf3D7_14_v3 Pf3D7_02_v3
do
  wget https://pf8-release.cog.sanger.ac.uk/snp-only/vcf/${item}.clean.snps.vcf.gz .
  wget https://pf8-release.cog.sanger.ac.uk/snp-only/vcf/${item}.clean.snps.vcf.gz.tbi .
done

# extract the regions you are interested in and calculate the allelic depths
module purge
ml BCFtools/1.12-GCC-10.3.0

for region in "Pf3D7_14_v3:3120480-3121849" "Pf3D7_01_v3:177187-181825" "Pf3D7_03_v3:221112-223145" "Pf3D7_11_v3:1292966-1296696" "Pf3D7_13_v3:1418213-1421552" "Pf3D7_14_v3:3120854-3121849" "Pf3D7_13_v3:1464895-1466619" "Pf3D7_02_v3:317422-321552"
do
  chrom=$(echo $region | cut -d':' -f1)
  in=../GROUP/DATA/malariagen_pf8/VCF/${chrom}.clean.snps.vcf.gz
  out=../GROUP/DATA/malariagen_pf8/VCF/allele_frequencies_${region}.txt
  bcftools index $in
  bcftools view -r $region -f PASS $in | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%AC\t%AN\n' > $out
done
