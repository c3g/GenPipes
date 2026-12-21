# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.job import Job

def vcfsamplediff(input_normal, input_tumor, input_vcf, output):
    return Job(
        [input_vcf],
        [output],
        [
            ['vcflib_vcfsamplediff', 'module_vcflib']
        ],
        command="""\
vcfsamplediff \\
  STATUS \\
  {input_normal} {input_tumor} \\
  {input_vcf} \\
  {output}""".format(
        input_normal=input_normal,
        input_tumor=input_tumor,
        input_vcf=input_vcf if input_vcf else " - ",
        output=" \\\n  > " + output if output else ""
        )
    )

def vcffilter(input_vcf, output_vcf, options):
    return Job(
        [input_vcf],
        [output_vcf],
        [
            ['vcflib_vcffilter', 'module_vcflib']
        ],
        command="""\
vcffilter \\
  {options} \\
  {input_vcf} \\
  {output_vcf}""".format(
        options=options,
        input_vcf=input_vcf if input_vcf else "",
        output_vcf=" \\\n  > " + output_vcf if output_vcf else ""
        )
    )

def vcfstreamsort(input_vcf, output_vcf):
    return Job(
        [input_vcf],
        [output_vcf],
        [
            ['vcflib_vcfstreamsort', 'module_vcflib']
        ],
        command="""\
vcfstreamsort \\
  {input_vcf} \\
  {output_vcf}""".format(
        input_vcf=input_vcf if input_vcf else "",
        output_vcf=" \\\n  > " + output_vcf if output_vcf else ""
        )
    )
