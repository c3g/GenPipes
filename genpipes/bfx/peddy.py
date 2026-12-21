# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def run(input, ped, output_dir):
    output = os.path.join(output_dir, ".ped_check.csv")
    return Job(
        [input, ped],
        [output],
        [
            ['run_peddy', 'module_python'],
        ],
        command="""\
python -m peddy --plot {options} \\
    --procs {threads} \\
    --prefix {output} {input} {ped}""".format(
            options=global_conf.global_get('run_peddy', 'options'),
	        threads=global_conf.global_get('run_peddy', 'threads'),
	        input=input,
	        ped=ped,
	        output=output_dir,
        )
    )
