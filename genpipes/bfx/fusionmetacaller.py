# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import logging
import os

# MUGQIC Modules
from ..core.job import Job

log = logging.getLogger(__name__)

def run(input_folder, output_folder, sample_name):
    input = os.path.join(input_folder, sample_name + ".arriba.tsv")
    #output = os.path.join(output_folder, sample_name + ".metacaller.1.tsv")
    output = os.path.join(output_folder, sample_name + ".metacaller.2.tsv")
    return Job(
        [input],
        [output],
        [
            ['fusionmetacaller', 'module_mugqic_tools'],
            ['fusionmetacaller', 'module_R'],
        ],
        command="""\\
Rscript $R_TOOLS/RunFusionMetaCaller.R \\
    {INPUT_FOLDER}   \\
    {OUTPUT_BASE_NAME}""".format(
            INPUT_FOLDER=input_folder,
            OUTPUT_BASE_NAME=os.path.join(output_folder, sample_name)
        )
    )
