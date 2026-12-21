# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def run(input_bam, input_gtf, output_directory):
    input_base = os.path.basename(input_bam)
    return Job(
        [input_bam, input_gtf],
        [os.path.join(output_directory, input_base + ".metrics.tsv")],
        [
            ['rnaseqc2', 'module_rnaseqc2']
        ],
        command="""\
rnaseqc \\
  {input_gtf} \\
  {input_bam} \\
  {other_options} \\
  {output_directory}""".format(
            input_gtf=input_gtf,
            input_bam=input_bam,
            output_directory=output_directory,
            other_options=global_conf.global_get('rnaseqc2', 'other_options', required=False)
        )
    )

def parse_expression_profiling_efficiency_metrics_pt(input_file):
    """
    """
    return Job(
        [input_file],
        [],
        [],
        command=f"""\
export expression_profiling_efficiency=`awk '{{if ($0 ~ /Expression Profiling Efficiency/) {{print $4}}}}' {input_file}`"""
        )

def parse_rrna_rate_metrics_pt(input_file):
    """
    """
    return Job(
        [input_file],
        [],
        [],
        command=f"""\
export rrna_rate=`awk '{{if ($0 ~ /rRNA Rate/) {{print $3}}}}' {input_file}`"""
        )
