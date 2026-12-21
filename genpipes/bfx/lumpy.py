# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

from ..core.config import global_conf
from ..core.job import Job

def lumpyexpress_pair(normal_bam, tumor_bam, output_vcf, spl_normal=[], spl_tumor=[], dis_normal=[], dis_tumor=[]):
    if tumor_bam is not None and spl_tumor is not None and dis_tumor is not None:
        inputs = [normal_bam, tumor_bam, spl_normal, spl_tumor, dis_normal, dis_tumor]

    else:
        inputs = [normal_bam, spl_normal, dis_normal]

    return Job(
        inputs,
        [output_vcf],
        [
            ['lumpy_paired_sv_calls', 'module_python'],
	        #['lumpy_paired_sv_calls', 'module_samblaster'],
            ['lumpy_paired_sv_calls', 'module_samtools'],
            ['lumpy_paired_sv_calls', 'module_sambamba'],
	    ['lumpy_paired_sv_calls', 'module_lumpy'],
        ],
        command="""\
        lumpyexpress {options} \\
        -B {tumor_bam}{normal_bam} \\
        -o {output_vcf} \\
        -S {splitter_tumor}{splitter_normal} \\
        -D {discordant_tumor}{discordant_normal} \\
        -K $LUMPY_SCRIPTS/lumpyexpress.config""".format(
            options=global_conf.global_get('lumpy_paired_sv_calls', 'options'),
            tumor_bam=tumor_bam + "," if tumor_bam else "",
            normal_bam=normal_bam,
            output_vcf=output_vcf,
            splitter_tumor=spl_tumor + "," if spl_tumor else "",
            splitter_normal=spl_normal if spl_normal else "",
            discordant_tumor=dis_tumor + "," if dis_tumor else "",
            discordant_normal=dis_normal if dis_normal else "",
        )
    )
