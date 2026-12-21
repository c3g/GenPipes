# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

import os

from ..core.job import Job

#Assuming that the module file has already been written and the scripts have been added to path

def run(sample_name, normal_name, tumor_name):
    normal_inputs = [os.path.join("pairedVariants", sample_name, "sCNAphase", normal_name + ".chr" + str(chr) + ".haps") for chr in range(1, 22)]
    #tumor_inputs = [os.path.join(tumor_name + ".chr" + str(chr) + ".vcf") for chr in range(1, 22)]

    return Job(
        normal_inputs,
        [None],
        [
            ['scnaphase', 'module_mugqic_tools'],
            ['scnaphase', 'module_R'],
        ],
        command="""\\
Rscript $R_TOOLS/RunsCNAphaseAnalysis.R \\
    {output_base_name} \\
    {normal_name}   \\
    {tumor_name}""".format(
            normal_name=normal_name,
            tumor_name=tumor_name,
            output_base_name=sample_name + ".inferCN",
        )
    )
