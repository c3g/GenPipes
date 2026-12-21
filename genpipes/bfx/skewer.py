# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import logging

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

log = logging.getLogger(__name__)

def trim( input1, input2, prefix, adapter_file, quality_offset):
    output_log = prefix + "-trimmed.log"

    if input2:  # Paired end reads
        inputs = [input1, input2]
        output_pair1 = prefix + "-trimmed-pair1.fastq.gz"
        output_pair2 = prefix + "-trimmed-pair2.fastq.gz"
        output = [output_pair1, output_pair2, output_log]
    else:   # Single end reads
        output_single = prefix + "-trimmed.fastq.gz"
        inputs = [input1]
        output = [output_single, output_log]

    return Job(
        inputs,
        output,
        [
            ['skewer_trimming', 'module_skewer']
        ],

        command="""\
$SKEWER_HOME/./skewer --threads {threads} {options} \\
  {adapter_file} \\
  {inputs} \\
  {outputs} \\
  -f {quality_offset}""".format(
        threads=global_conf.global_get('skewer_trimming', 'threads', param_type='posint'),
        options=global_conf.global_get('skewer_trimming', 'options'),
        adapter_file="-x " + adapter_file,
        inputs=" \\\n  ".join(inputs),
        outputs="-o " + prefix,
        quality_offset="solexa" if quality_offset == 64 else "sanger",
        )
    )
