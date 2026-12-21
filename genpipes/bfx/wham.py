# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later


from ..core.config import global_conf
from ..core.job import Job

def call_sv(input_normal, input_tumor, output, ini_section='wham_call_sv'):
    if input_tumor is not None:
        inputs = [input_normal, input_tumor]

    else:
        inputs = [input_normal]

    return Job(
        inputs,
        [output],
        [
            [ini_section, 'module_wham']
        ],
        command="""\
export EXCLUDE={exclude}
WHAM-GRAPHENING \\
    -k -z   \\
    -x {cores}  \\
    -e $EXCLUDE \\
    -a {genome} \\
    -f {input_tumor}{input_normal} \\
    {output}""".format(
            exclude=global_conf.global_get(ini_section, 'exclude'),
            cores=global_conf.global_get(ini_section, 'cores'),
            genome=global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
            input_tumor=input_tumor + "," if input_tumor else "",
            input_normal=input_normal,
            output=" \\\n  > " + output if output else ""
        )
    )

def merge(input_vcf, output_vcf, ini_section='wham_call_sv'):
    return Job(
        [input_vcf],
        [output_vcf],
        [
            [ini_section, 'module_wham']
        ],
        command="""\
mergeIndvs  \\
    -f {input_vcf}      \\
    {output_vcf}""".format(
            input_vcf=input_vcf,
            output_vcf=" \\\n > " + output_vcf if output_vcf else ""
        )
    )


def genotype(input_vcf, input_normal, input_tumor, output, ini_section='wham_call_sv'):
    if input_tumor is not None:
        inputs = [input_vcf, input_normal, input_tumor]

    else:
        inputs = [input_vcf, input_normal]

    return Job(
        inputs,
        [output],
        [
            [ini_section, 'module_wham']
        ],
        command="""\
WHAM-GRAPHENING \\
    -b {input_vcf}  \\
    -x {cores}  \\
    -a {genome} \\
    -f {input_tumor}{input_normal} \\
    {output}""".format(
            input_vcf=input_vcf,
            cores=global_conf.global_get(ini_section, 'cores'),
            genome=global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
            input_tumor=input_tumor + "," if input_tumor else "",
            input_normal=input_normal,
            output=" \\\n  > " + output if output else ""
        )
    )
