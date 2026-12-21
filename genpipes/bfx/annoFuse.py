# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.job import Job

def run(input_arriba, input_star_fusion, sample_name):
    return Job(
        [input_arriba, input_star_fusion],
        [sample_name + ".putative_driver_fusions.tsv"],
        [
            ['run_annoFuse', 'module_R'],
            ['run_annoFuse', 'module_mugqic_tools'],
        ],

        command="""\\
Rscript $R_TOOLS/run_annofuse.R \\
    {input_arriba}   \\
    {input_star_fusion}   \\
    {sample_name}""".format(
            input_arriba=input_arriba,
            input_star_fusion=input_star_fusion,
            sample_name=sample_name
        )
    )
