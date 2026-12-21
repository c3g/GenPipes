# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def dada2(
    inputs,
    ampliconLengthFile,
    rawReadsFolder,
    designFile,
    output_directory
    ):
    inputs.append(ampliconLengthFile)
    return  Job(
        inputs,
        [output_directory],
        [
            ['dada2','module_R'],
            ['dada2','module_mugqic_tools'],
        ],
        command="""\
Rscript $R_TOOLS/asva.R \\
  -r {rawReadsFolder} \\
  -d {designFile} \\
  -o {output_directory} \\
  -tr {trainset} \\
  -tax {taxonomy} \\
  -p {pool_parameter} \\
  -amp {amplicon_length_file}""".format(
            rawReadsFolder=rawReadsFolder,
            designFile=designFile,
            output_directory=output_directory,
            trainset=global_conf.global_get('database', 'dada2_trainset'),
            taxonomy=global_conf.global_get('database', 'dada2_taxonomy'),
            pool_parameter=global_conf.global_get('dada2', 'pool_parameter'),
            amplicon_length_file=ampliconLengthFile
        )
    )
