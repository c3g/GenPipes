# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def check(input_vcf, output_log, chr):
    output_dep = output_log + ".snp.strand.exclude"
    return Job(
        [input_vcf],
        [output_dep],
        [
            ['DEFAULT', 'module_shapeit'],
        ],
        command="""\
shapeit -check {options} \\
  --thread {threads} \\
  --input-vcf {input_vcf} \\
  -M {genome_map} \\
  --input-ref {hap_file} \\
  {legend_file} \\
  {sample_file} \\
  --output-log {output_log} ; true""".format(
        options=global_conf.global_get('shapeit', 'check_options'),
        threads=global_conf.global_get('shapeit', 'check_threads'),
        input_vcf=input_vcf,
        genome_map="${SHAPEIT_PATH}/ALL.integrated_phase1_SHAPEIT_16-06-14.nosing/genetic_map_chr" + chr + "_combined_b37.txt",
        hap_file="${SHAPEIT_PATH}/ALL.integrated_phase1_SHAPEIT_16-06-14.nosing/ALL.chr" + chr + ".integrated_phase1_v3.20101123.snps_indels_svs.genotypes.nosing.haplotypes.gz",
        legend_file="${SHAPEIT_PATH}/ALL.integrated_phase1_SHAPEIT_16-06-14.nosing/ALL.chr" + chr + ".integrated_phase1_v3.20101123.snps_indels_svs.genotypes.nosing.legend.gz",
        sample_file="${SHAPEIT_PATH}/ALL.integrated_phase1_SHAPEIT_16-06-14.nosing/ALL.integrated_phase1_v3.20101123.snps_indels_svs.genotypes.sample",
        output_log=output_log,
        )
    )

def phase(input_vcf, exclude_snps, output, output_log, chr):
    output_dep = output + ".haps"
    return Job(
        [input_vcf, exclude_snps],
        [output_dep],
        [
            ['DEFAULT', 'module_shapeit'],
        ],
        command="""\
shapeit {options} \\
  --thread {threads} \\
  --input-vcf {input_vcf} \\
  -M {genome_map} \\
  --input-ref {hap_file} \\
  {legend_file} \\
  {sample_file} \\
  --exclude-snp {exclude_snps} \\
  --output-log {output_log} \\
  -O {output}""".format(
        options=global_conf.global_get('shapeit', 'phase_options'),
        threads=global_conf.global_get('shapeit', 'phase_threads'),
        input_vcf=input_vcf,
        genome_map="${SHAPEIT_PATH}/ALL.integrated_phase1_SHAPEIT_16-06-14.nosing/genetic_map_chr" + chr + "_combined_b37.txt",
        hap_file="${SHAPEIT_PATH}/ALL.integrated_phase1_SHAPEIT_16-06-14.nosing/ALL.chr" + chr + ".integrated_phase1_v3.20101123.snps_indels_svs.genotypes.nosing.haplotypes.gz",
        legend_file="${SHAPEIT_PATH}/ALL.integrated_phase1_SHAPEIT_16-06-14.nosing/ALL.chr" + chr + ".integrated_phase1_v3.20101123.snps_indels_svs.genotypes.nosing.legend.gz",
        sample_file="${SHAPEIT_PATH}/ALL.integrated_phase1_SHAPEIT_16-06-14.nosing/ALL.integrated_phase1_v3.20101123.snps_indels_svs.genotypes.sample",
        exclude_snps=exclude_snps,
        output_log=output_log,
        output=output,
        )
    )
