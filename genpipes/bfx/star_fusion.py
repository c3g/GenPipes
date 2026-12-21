# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import logging
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

log = logging.getLogger(__name__)

def run(fastqs1, fastqs2, output_dir):
    output_file = os.path.join(output_dir, "star-fusion.fusion_predictions.abridged.coding_effect.tsv")
    jxt_file = os.path.join(output_dir, "Chimeric.out.junction")
    star_file = os.path.join(output_dir, "Aligned.out.bam")
    log_file = os.path.join(output_dir, "Log.final.out")

    fastqs2_empty = all(fastq2 is None for fastq2 in fastqs2)

    return Job(
        fastqs1,
        [output_file,jxt_file,star_file,log_file],
        [
            ['run_star_fusion','module_perl'],
            ['run_star_fusion','module_star'],
            ['run_star_fusion','module_samtools'],
            ['run_star_fusion','module_star_fusion'],
            #['run_star_fusion', 'module_gcc']
        ],

        command="""\
    STAR-Fusion --CPU {threads} {options} \\
        --genome_lib_dir {genome_build} \\
        --left_fq {fastq1} \\
        {fastq2} \\
        --output_dir {output_dir}""".format(
            genome_build=global_conf.global_get('run_star_fusion', 'genome_build'),
            threads=global_conf.global_get('run_star_fusion', 'threads', param_type='posint'),
            options=global_conf.global_get('run_star_fusion', 'options'),
            fastq1=",".join(fastq1 for fastq1 in fastqs1),
            fastq2="--right_fq " + ",".join(fastq2 for fastq2 in fastqs2 if fastq2) if not fastqs2_empty else "",
            output_dir=output_dir,
        ),
    )
