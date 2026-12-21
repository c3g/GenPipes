# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import logging
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

log = logging.getLogger(__name__)

def run(fastqs1, fastqs2, chimeric_jxt, star_fusion_bam, output_dir):

    output_file = os.path.join(output_dir, "trinity_out_dir", "Trinity.fasta")
    return Job(
        [chimeric_jxt,star_fusion_bam],
        [output_file],
        [
            ['run_discasm', 'module_java'],
            ['run_discasm', 'module_discasm'],
            ['run_discasm', 'module_perl'],
            ['run_discasm', 'module_bowtie'],
            ['run_discasm', 'module_trinity'],
            ['run_discasm', 'module_bowtie2'],
            ['run_discasm', 'module_jellyfish'],
            ['run_discasm', 'module_salmon'],
	        ['run_discasm', 'module_python'],
        ],

        command="""\
DISCASM {options} \\
        --chimeric_junctions {chimeric_jxt} \\
        --aligned_bam {star_fusion_bam} \\
        --left_fq {fastq1} \\
        --right_fq {fastq2} \\
        --denovo_assembler {denovo_assembler} \\       
        --out_dir {output_dir}""".format(
            chimeric_jxt=chimeric_jxt,
	        star_fusion_bam=star_fusion_bam,
            options=global_conf.global_get('run_discasm_gmap_fusion', 'trinity_options'),
	        denovo_assembler="Trinity",
            fastq1=",".join(fastq1 for fastq1 in fastqs1),
            fastq2=",".join(fastq2 for fastq2 in fastqs2),
            output_dir=output_dir,
        ),
    )
