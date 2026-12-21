# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def readcount(input, bed, output):

    return Job(
        [input],
        [output],
        [
            [ 'varscan2_readcount_fpfilter', 'module_bamreadcount'],
        ],
        command="""\
$BAMREADCOUNT_BIN/bam-readcount {options} \\
  -f {reference_sequence} \\
  {input} \\
  -l {bed} \\
  {output}""".format(
        options=global_conf.global_get('varscan2_readcount_fpfilter', 'readcount_options'),
        reference_sequence=global_conf.global_get('varscan2_readcount_fpfilter', 'genome_fasta', param_type='filepath'),
        input=input,
        bed=bed,
        output="> " + output if output else ""
        )
    )
