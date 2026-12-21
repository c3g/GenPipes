# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def circularize(fasta_consensus, corrected_fastq, circlator_output):

    inputs = [fasta_consensus, corrected_fastq]
    outputs = [circlator_output]
    return Job(
        inputs,
        outputs,
        [
            ['circlator', 'module_python'],
            ['circlator', 'module_bwa'],
            ['circlator', 'module_samtools'],
            ['circlator', 'module_mummer'],
            ['circlator', 'module_spades'],
            ['circlator', 'module_prodigal'],
        ],
        command="""\
rm -rf {output} && \\
circlator all \\
  {fasta} \\
  {fastq} \\
  {output}""".format(
            fasta=fasta_consensus,
            fastq=corrected_fastq,
            output=circlator_output
        )
    )
