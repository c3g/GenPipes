# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def mosdepth(
        input,
        output_prefix,
        per_base=False,
        regions=None,
        ini_section='mosdepth'
):

    outputs = [
            output_prefix + ".mosdepth.global.dist.txt",
            output_prefix + ".mosdepth.summary.txt",
            output_prefix + ".mosdepth.region.dist.txt"
            ]
    return Job(
            [input],
            outputs,
            [
                [ini_section, 'module_python'],
                [ini_section, 'module_mosdepth']
            ],
            command="""\
mosdepth {other_options} \\
{reference} \\
{per_base} \\
{regions} \\
{chrom} \\
{output_prefix} \\
{input}""".format(
    other_options=global_conf.global_get(ini_section, 'other_options'),
    reference="--fasta " + global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
    per_base="--no-per-base " if not per_base else "",
    regions="--by " + regions if regions else "",
    chrom="--chrom " + global_conf.global_get(ini_section, 'chrom') if global_conf.global_get(ini_section, 'chrom', required=False) else "",
    output_prefix=output_prefix,
    input=input
        )
    )

def run(
        input,
        output_prefix,
        per_base=False,
        regions=None,
        ini_section='mosdepth'
):
    outputs = [
            output_prefix + ".mosdepth.global.dist.txt",
            output_prefix + ".mosdepth.summary.txt",
            output_prefix + ".quantized.bed.gz"
            ]

    if regions is not None:
        outputs.append(output_prefix + ".mosdepth.region.dist.txt")

    return Job(
            [input],
            outputs,
            [
                [ini_section, 'module_python'],
                [ini_section, 'module_mosdepth']
            ],
            command="""\
export MOSDEPTH_Q0=NO_COVERAGE && \\
export MOSDEPTH_Q1=LOW_COVERAGE && \\
export MOSDEPTH_Q2=CALLABLE && \\
export MOSDEPTH_Q3=HIGH_COVERAGE && \\
mosdepth {other_options} \\
--quantize 0:{Q1}:{Q2}:{Q3} \\
{reference} \\
{regions} \\
{chrom} \\
{output_prefix} \\
{input}""".format(
    Q1=global_conf.global_get(ini_section, 'Q1'),
    Q2=global_conf.global_get(ini_section, 'Q2'),
    Q3=global_conf.global_get(ini_section, 'Q3'),
    other_options=global_conf.global_get(ini_section, 'other_options'),
    reference="--fasta " + global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
    per_base="--no-per-base " if not per_base else "",
    regions="--by " + regions if regions else "",
    chrom="--chrom " + global_conf.global_get(ini_section, 'chrom') if global_conf.global_get(ini_section, 'chrom', required=False) else "",
    output_prefix=output_prefix,
    input=input
        )
    )
def parse_dedup_coverage_metrics_pt(input_file):
    """
    """
    return Job(
        [input_file],
        [],
        [],
        command=f"""\
export dedup_coverage=`awk '$1=="total" {{print $4}}' {input_file}`"""
        )
