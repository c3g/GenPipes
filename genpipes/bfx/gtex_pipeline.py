# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.job import Job

def collapse_gtf(input_gtf, output_gtf):
    return Job(
        input_files=[input_gtf],
        output_files=[output_gtf],
        module_entries=[
            ['gtex_pipeline', 'module_gtex-pipeline'],
            ['gtex_pipeline', 'module_python']
        ],
        command="""\
        collapse_annotation.py \\
        {input_gtf} \\
        {output_gtf} """.format(
        	input_gtf=input_gtf,
            output_gtf=output_gtf
        )
    )
