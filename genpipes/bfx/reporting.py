# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def formatvcf(input_vcf, output_vcf):
    return Job(
        [input_vcf],
        [output_vcf],
        [
	        ['format_vcf', 'module_mugqic_tools'],
            ['format_vcf', 'module_python']
        ],
        command="""\
python $PYTHONTOOLS/format2pcgr.py {options} \\
        -i {input}  \\
        -o {output}""".format(
            input=input_vcf,
			output=output_vcf,
            options=global_conf.global_get('format_vcf', 'options'),
        )
    )
