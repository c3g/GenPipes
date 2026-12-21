# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# GenPipes Modules
from ..core.config import global_conf
from ..core.job import Job

def svim_ont(input_bam, output_directory):
    """
    Create a SVIM SV calling job for nanopore reads.

    :return: a job for nanopore SV calling with SVIM
    """

    genome_fasta = global_conf.global_get('DEFAULT', 'genome_fasta', required=True)

    min_mapq = global_conf.global_get('svim', 'min_map_qual')

    return Job(
        [input_bam],
        [os.path.join(output_directory, "final_results.vcf")],
        [["svim", "module_python"]],
        command="""\
mkdir -p {output_directory} && \\
svim alignment --min_mapq {min_mapq} {other_options} {output_directory} {input_bam} {genome_fasta}
        """.format(
            output_directory=output_directory,
            min_mapq=min_mapq,
            other_options=global_conf.global_get('svim', 'other_options', required=False),
            input_bam=input_bam,
            genome_fasta=genome_fasta
        )
    )
