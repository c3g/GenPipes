# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job


def bam_alignment_qc(bam_file, pickle, ini_section="wub_metrics"):
    """
    """

    return Job(
        [bam_file],
        [pickle],
        [[ini_section, "module_wub"]],
        command="""\
bam_alignment_qc.py -f {reference} \\
  -p {pickle} \\
  {bam_file}""".format(
            reference=global_conf.global_get(ini_section, 'genome_fasta', required=True),
            pickle=pickle,
            bam_file=bam_file
        )
    )
