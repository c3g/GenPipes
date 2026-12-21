# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def bgzip(input, output):

    return Job(
        [input],
        [output],
        [
            ['htslib_bgzip', 'module_htslib'],
        ],
        command="""\
bgzip -cf \\
    {input} > \\
    {output}""".format(
        input=" \\\n " + input if input else "",
        output=output
        )
    )

def tabix(input, options=None):
    output = input + ".tbi"
    return Job(
        [input],
        [output],
        [
            ['htslib_tabix', 'module_htslib'],
        ],
        command="""\
tabix {options}  \\
    {input}""".format(
        input=input,
        options=options,
        )
    )

def bgzip_tabix(input, output):

    return Job(
        [input],
        [output, output + ".tbi"],
        [
            ['htslib_bgzip_tabix', 'module_htslib'],
        ],
        command="""\
bgzip -cf {input} \\
  > {output} && \\
tabix -pvcf {output}""".format(
        input=" \\\n " + input if input else "",
        output=output,
        options=global_conf.global_get('DEFAULT', 'tabix_options', required=False),
        )
    )

def tabix_split(input, output, chr):

    return Job(
        [input],
        [output],
        [
            ['DEFAULT', 'module_htslib'],
        ],
        command="""\
tabix -h {input} {chr} \\
         {output} \\
        """.format(
        input=" \\\n " + input if input else "",
        chr=chr,
        output=" > " + output if output else ""
        )
    )
