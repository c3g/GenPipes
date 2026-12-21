# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job


def run(input, output, ini_section='run_vcfanno'):
    return Job(
        [input],
        [output],
        [
            [ini_section, 'module_vcfanno'],
        ],

        command="""\\
vcfanno {options} \\
    -lua {lua} {config} \\
    {input} \\
    {output}""".format(
            options=global_conf.global_get(ini_section, 'options'),
            lua=global_conf.global_get(ini_section, 'lua'),
            config=global_conf.global_get(ini_section, 'config'),
            input=input,
            output=" \\\n > " + output if output else "",
        )
    )
