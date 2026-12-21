# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# GenPipes Modules
from ..core.config import global_conf
from ..core.job import Job

def run(
    tumor_name,
    snv_indel_vcf,
    sv_vcf,
    output_dir,
    ini_section='chord'
    ):

    chord_outputs = [
        os.path.join(output_dir, tumor_name + ".chord.mutation_contexts.tsv"),
        os.path.join(output_dir, tumor_name + ".chord.prediction.tsv")
    ]

    return Job(
        [snv_indel_vcf, sv_vcf],
        chord_outputs,
        [
            [ini_section, 'module_java'],
            [ini_section, 'module_R'],
            [ini_section, 'module_chord']
        ],
        command="""\
java -Djava.io.tmpdir={tmp_dir} {java_other_options} -Xmx{ram} -jar $CHORD_JAR \\
  {other_options} \\
  -threads {threads} \\
  -ref_genome {reference_sequence} \\
  -sample {tumor_name} \\
  -snv_indel_vcf_file {snv_indel_vcf} \\
  -sv_vcf_file {sv_vcf} \\
  -output_dir {output_dir}""".format(
            tmp_dir=global_conf.global_get(ini_section, 'tmp_dir'),
            java_other_options=global_conf.global_get(ini_section, 'java_other_options'),
            other_options=global_conf.global_get(ini_section, 'other_options', required=False),
            threads=global_conf.global_get(ini_section, 'threads'),
            ram=global_conf.global_get(ini_section, 'ram'),
            reference_sequence=global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
            tumor_name=tumor_name,
            snv_indel_vcf=snv_indel_vcf,
            sv_vcf=sv_vcf,
            output_dir=output_dir
        )
    )
