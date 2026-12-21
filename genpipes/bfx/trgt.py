# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job


def genotype(
    input_file,
    repeat_file,
    output_prefix,
    ini_section='trgt_genotyping'
    ):
    """
    Call tandem repeats with TRGT.

    :return: a job for trgt genotyping
    """

    genome_fasta = global_conf.global_get(ini_section, 'genome_fasta', required=True)
    outputs = [
        output_prefix + ".vcf.gz",
        output_prefix + ".spanning.bam"
    ]

    return Job(
        [input_file],
        outputs,
        [[ini_section, "module_trgt"]],
        command="""\
trgt genotype {other_options} \\
  --genome {genome_fasta} \\
  --reads {input_file} \\
  --repeats {repeat_file} \\
  --threads {threads} \\
  --output-prefix {output_prefix}""".format(
            threads=global_conf.global_get(ini_section, 'threads'),
            other_options=global_conf.global_get(ini_section, 'other_options', required=False),
            genome_fasta=genome_fasta,
            input_file=input_file,
            repeat_file=repeat_file,
            output_prefix=output_prefix
        ),
        removable_files=outputs
    )
