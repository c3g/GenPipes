# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import logging
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

log = logging.getLogger(__name__)

def run(fusion_lists, fastqs1, fastqs2, sample_name, output_dir):
    output_file = os.path.join(output_dir, sample_name, sample_name + ".fusion_predictions.final.abridged.FFPM.annotated.coding_effect")
    return Job(
        [fusion_lists],
        [output_file],
        [
	        ['fusion_annotation', 'module_perl'],
	        ['fusion_annotation', 'module_python'],
	        ['fusion_annotation', 'module_htslib'],
	        ['fusion_annotation', 'module_jellyfish'],
	        ['fusion_annotation', 'module_salmon'],
	        ['fusion_annotation', 'module_gmap'],
	        ['fusion_annotation', 'module_java'],
	        ['fusion_annotation', 'module_trinity'],
			['fusion_annotation', 'module_bowtie2'],
	        ['fusion_annotation', 'module_star'],
            ['fusion_annotation', 'module_samtools'],
            ['fusion_annotation', 'module_star_fusion'],
	        ['fusion_annotation', "module_gcc"],
        ],

        command="""\
$FUSIONINSPECTOR_HOME/FusionInspector \\
        --fusions {fusion_list} \\
        --genome_lib_dir {genome_build} \\
        --left_fq {fastq1} \\
        --right_fq {fastq2} \\
        --CPU {threads} \\
        --out_prefix {sample_name} \\
        --out_dir {output_dir} \\
        {options}""".format(
            fusion_list=fusion_lists,
	        genome_build=global_conf.global_get('run_star_fusion', 'genome_build'),
            options=global_conf.global_get('fusion_annotation', 'options'),
	        threads=global_conf.global_get('fusion_annotation', 'threads'),
            fastq1=",".join(fastq1 for fastq1 in fastqs1),
            fastq2=",".join(fastq2 for fastq2 in fastqs2),
	        sample_name=sample_name,
            output_dir=os.path.join(output_dir, sample_name),
        ),
    )
