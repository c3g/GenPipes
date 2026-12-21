# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import *
from ..core.job import *

def index(input):
    return Job(
        [input],
        [input + ".bwt.2bit.64"],
        [['bwa_mem2', 'module_bwa2']],
        command="""\
bwa index \\
  {input}""".format(
      input=input
      )
        )

def mem(
    in1fastq,
    in2fastq=None,
    out_sam=None,
    read_group=None,
    ref=None,
    ini_section='bwa_mem2'
    ):

    return Job(
        [in1fastq, in2fastq, ref + ".bwt.2bit.64" if ref else None],
        [out_sam],
        [
            [ini_section, "module_bwa2"]
        ],
        command="""\
bwa-mem2 mem {other_options} \\
  {read_group} \\
  {idxbase} \\
  {in1fastq}{in2fastq}{out_sam}""".format(
          other_options=global_conf.global_get(ini_section, 'bwa_other_options', required=False),
          read_group=" \\\n  -R " + read_group if read_group else "",
          idxbase=ref if ref else global_conf.global_get(ini_section, 'genome_bwa2_index', param_type='filepath'),
          in1fastq=in1fastq,
          in2fastq=" \\\n  " + in2fastq if in2fastq else "",
          out_sam=" \\\n  > " + out_sam if out_sam else ""
        ),
        removable_files=[out_sam]
    )
