# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# Genpipes Modules
from ..core.config import global_conf
from ..core.job import Job

def sort(input_bam,
         output_bam,
         tmp_dir,
         other_options=None):

    return Job(
        [input_bam],
        [output_bam],
        [
            ['sambamba_sort_sam', 'module_sambamba']
        ],
        command="""\
sambamba sort {options} \\
  {input} \\
  --tmpdir {tmp} \\
  {output}""".format(
            options=other_options if other_options else "",
            input=input_bam,
            output="--out " + output_bam if output_bam else "",
            tmp=tmp_dir
        )
    )

def index(input,
          output,
          other_options=None
          ):

    return Job(
        [input],
        [output],
        [
            ['sambamba_index', 'module_sambamba']
        ],
        command="""\
sambamba index {options} \\
  {input} \\
  {output}""".format(
            options=other_options if other_options else "",
            input=input,
            output=output
        )
    )

def merge(input_bams,
          output_bam,
          ini_section='sambamba_merge_sam_files'
          ):

    return Job(
        input_bams,
        [output_bam],
        [
            [ini_section, 'module_sambamba']
        ],
        command="""\
sambamba merge {options} \\
  {output} \\
  {input}""".format(
            options=global_conf.global_get(ini_section, 'options', required=False),
            input="".join([" \\\n  " + input_bam for input_bam in input_bams]),
            output=output_bam
        )
    )

def markdup(input_bam,
            output_bam,
            tmp_dir,
            other_options=None
            ):
    if not isinstance(input_bam, list):
        input_bam=[input_bam]

    return Job(
        input_bam,
        [output_bam],
        [
            ['sambamba_mark_duplicates', 'module_sambamba']
        ],
        command="""\
sambamba markdup {other_options} \\
  {input} \\
  --tmpdir {tmp} \\
  {output}""".format(
            other_options=other_options,
            tmp=tmp_dir,
            input=" \\\n  ".join(input for input in input_bam),
            output=output_bam
        )
    )

def view(input_bam,
         output_bam,
         options,
         chr=[]
         ):

    return Job(
        [input_bam],
        [output_bam],
        [
            ['DEFAULT', 'module_sambamba'],
        ],
        command="""\
sambamba view {options} \\
  {input} \\
  {output} {chr}""".format(
            options=options,
            input=input_bam,
            output="-o " + output_bam if output_bam else "",
            chr=chr if chr else ""
        )
    )

def flagstat(input, output, options=None):

    return Job(
        [input],
        [output],
        [
            ['DEFAULT', 'module_sambamba'],
        ],
        command="""\
sambamba flagstat {options} \\
  {input} \\
  {output}""".format(
            options=options if options else "",
            input=input,
            output="> " + output
        )
    )
