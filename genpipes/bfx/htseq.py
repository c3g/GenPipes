# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.job import Job

def htseq_count(input, gtf, output, options="", stranded="no",input_type="bam"):
    return Job(
        [input],
        [output],
        [['htseq_count', 'module_htseq']],
        command="""\
htseq-count {input} \\
  {options} \\
  --stranded={stranded} \\
  --format={input_type} \\
  {gtf}{output}""".format(
        options=options,
        stranded=stranded,
        input=input,
        gtf=gtf,
        output=" \\\n  > " + output if output else "",
        input_type="-" if input_type == "/dev/stdin" else input_type
        )
    )
