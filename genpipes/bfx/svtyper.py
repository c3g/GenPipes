# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# GenPipes Modules
from ..core.config import global_conf
from ..core.job import Job

def genotyper(
    input_tumor,
    input_normal,
    input_vcf,
    output_vcf,
    ini_section='wham_call_sv'
    ):

    if input_tumor is not None:
        inputs=[input_tumor, input_normal]
    else:
        inputs=[input_normal]

    return Job(
        inputs,
        [output_vcf],
        [
            [ini_section, 'module_python'],
        ],
        command="""\
svtyper --max_reads 5000 \\
  -T {ref_fastq} \\
  -B {input_bam} \\
  {input_vcf} \\
  {output_vcf}""".format(
        ref_fastq=global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
        input_bam=",".join([input for input in inputs]),
        input_vcf="-i " + input_vcf if input_vcf else "",
        output_vcf="> " + output_vcf if output_vcf else "",
        )
    )
