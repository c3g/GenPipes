# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.config import *
from ..core.job import *

def run(
        somatic_snv,
        tumor_name,
        output_dir,
        output_file,
        ini_section='pave_annotate'
    ):

    return Job(
        [somatic_snv],
        [output_file],
        [
            [ini_section, 'module_java'],
            [ini_section, 'module_R'],
            [ini_section, 'module_pave'],
        ],
        command="""\
java -Djava.io.tmpdir={tmp_dir} {java_other_options} -Xmx{ram} -jar $PAVE_JAR \\
  {other_options} \\
  -threads {threads} \\
  -ref_genome_version {reference_sequence_version} \\
  -ref_genome {reference_sequence} \\
  -sample {tumor_name} \\
  -vcf_file {somatic_snv} \\
  -ensembl_data_dir {ensembl_data_dir} \\
  -driver_gene_panel {driver_gene_panel} \\
  -gnomad_freq_dir {gnomad_freq_dir} \\
  -mappability_bed {mappability_bed} \\
  -clinvar_vcf {clinvar_vcf} \\
  -output_dir {output_dir} \\
  -output_vcf_file {output_file}""".format(
            tmp_dir=global_conf.global_get(ini_section, 'tmp_dir'),
            java_other_options=global_conf.global_get(ini_section, 'java_other_options'),
            other_options=global_conf.global_get(ini_section, 'other_options', required=False),
            threads=global_conf.global_get(ini_section, 'threads'),
            ram=global_conf.global_get(ini_section, 'ram'),
            reference_sequence_version=global_conf.global_get('DEFAULT', 'assembly_alias2'),
            reference_sequence=global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
            tumor_name=tumor_name,
            somatic_snv=somatic_snv,
            ensembl_data_dir=global_conf.global_get(ini_section, 'ensembl_data_dir', param_type='dirpath'),
            driver_gene_panel=global_conf.global_get(ini_section, 'driver_gene_panel', param_type='filepath'),
            gnomad_freq_dir=global_conf.global_get(ini_section, 'gnomad_freq_dir', param_type='dirpath'),
            mappability_bed=global_conf.global_get(ini_section, 'mappability_bed', param_type='filepath'),
            clinvar_vcf=global_conf.global_get(ini_section, 'clinvar_vcf', param_type='filepath'),
            output_dir=output_dir,
            output_file=output_file
        )
    )
