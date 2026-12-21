# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

import os

from ..core.config import global_conf
from ..core.job import Job

def run(input, sample_name, output_dir, ini_section='run_breakseq2'):
    output = os.path.join(output_dir, "breakseq.vcf.gz")
    return Job(
        [input],
        [output],
        [
            [ini_section, 'module_python'],
	        [ini_section, 'module_breakseq2'],
	        [ini_section, 'module_samtools'],
	        [ini_section, 'module_bwa']
        ],
        command="""\
bwa_path=`which bwa`; \\
samtools_path=`which samtools`; \\
run_breakseq2.py {options} --bwa "$bwa_path" --samtools "$samtools_path" \\
    --nthreads {threads} \\
    --reference {genome}  \\
    --bplib_gff {gff} \\
    --bams {input} \\
    --sample {sample} \\
    --work {output}""".format(
            options=global_conf.global_get(ini_section,'options'),
            threads=global_conf.global_get(ini_section,'threads'),
            genome=global_conf.global_get(ini_section,'genome_fasta', param_type='filepath'),
	        gff=global_conf.global_get(ini_section,'gff', param_type='filepath'),
	        output=output_dir,
	        input=input,
	        sample=sample_name
        )
    )
