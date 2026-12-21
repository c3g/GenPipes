# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def decompose_and_normalize_mnps(
        inputs,
        vt_output=None
):
    if not isinstance(inputs, list):
        inputs = [inputs]

    return Job(
        inputs,
        [vt_output],
        [
            ['decompose_and_normalize_mnps', 'module_htslib'],
            ['decompose_and_normalize_mnps', 'module_vt']
        ],
        command="""\
zcat {input} | sed 's/ID=AD,Number=./ID=AD,Number=R/' | vt decompose -s - | vt normalize -r {reference_sequence} - | sed -e '#0/.#0/0#' \\
        {vt_output}""".format(
        input=" \\\n  ".join(input for input in inputs),
        reference_sequence=global_conf.global_get('decompose_and_normalize_mnps', 'genome_fasta', param_type='filepath'),
        vt_output="> " + vt_output if vt_output else " ",
        )
    )

def sort(
        input,
        output,
        options
):

    return Job(
        [input],
        [output],
        [
            ['vt_sort', 'module_htslib'],
            ['vt_sort', 'module_vt']
        ],
        command="""\
vt sort {options} -o {output} {input}""".format(
        options=options,
        input=" \\\n " + input if input else "-",
        output=output
        )
    )
