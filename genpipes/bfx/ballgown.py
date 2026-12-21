# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.job import Job

def ballgown( 
    input_files,
    design_file,
    output_dir,
    outputs
    ):

    return  Job(
        input_files + [design_file],
        outputs,
        [
            ['ballgown', 'module_mugqic_tools'],
            ['ballgown', 'module_R']
        ],
        command="""\
Rscript $R_TOOLS/ballgown.R \\
  -d {design_file} \\
  -o {output_dir} \\
  """.format(
            design_file=design_file,
            output_dir=output_dir,
        )
    )
