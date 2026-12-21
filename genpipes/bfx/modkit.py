# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job


def pileup(
    input_bam,
    output_bed,
    ini_section='modkit'
    ):
    """
    Summarize methylation data from Oxford Nanopore Reads with Modkit.

    :return: a job for modkit methylation analysis
    """

    return Job(
        [input_bam],
        [output_bed],
        [
            [ini_section, "module_modkit"],
        ],
        command="""\
modkit pileup \\
  {input_bam} \\
  {output_bed} \\
  --ref {genome_fasta} \\
  {other_options}""".format(
            input_bam=input_bam,
            output_bed=output_bed,
            genome_fasta=global_conf.global_get(ini_section, 'genome_fasta'),
            other_options=global_conf.global_get(ini_section, 'other_options', required=False)
        )
    )
