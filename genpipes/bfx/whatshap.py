# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job


def haplotag(
    input_bam,
    input_vcf,
    output_bam,
    ini_section='whatshap'
    ):
    """
    Create a haplotagged bam file with Whatshap.

    :return: a job for whatshap haplotagging
    """

    return Job(
        [input_bam, input_vcf],
        [output_bam],
        [
            [ini_section, "module_whatshap"],
        ],
        command="""\
whatshap haplotag \\
  -o {output_bam} \\
  {other_options} \\
  --reference {genome_fasta} \\
  {input_vcf} \\
  {input_bam}""".format(
            input_bam=input_bam,
            input_vcf=input_vcf,
            output_bam=output_bam,
            genome_fasta=global_conf.global_get(ini_section, 'genome_fasta'),
            other_options=global_conf.global_get(ini_section, 'other_options', required=False)
        )
    )
