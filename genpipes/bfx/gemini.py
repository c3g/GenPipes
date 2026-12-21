# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later
# Python Standard Modules

# MUGQIC Modules
from ..core.job import Job
from ..core.config import global_conf

def gemini_annotations(
        variants,
        gemini_output
):
    return Job(
        [variants],
        [gemini_output],
        [
            ['gemini_annotations', 'module_gemini'],
            ['gemini_annotations', 'module_htslib']
        ],
        command="""\
gemini load -v {variants} \\
  {options} \\
  --tempdir {temp} \\
  {output}""".format(
            options=global_conf.global_get('gemini_annotations', 'options'),
            variants=variants,
            output=gemini_output,
            temp=global_conf.global_get('DEFAULT', 'tmp_dir')
        )
    )


def set_somatic(ped, database, output):
    return Job(
        [database],
        [output],
        [
            ['gemini_annotations', 'module_gemini'],
            ['gemini_annotations', 'module_htslib']
        ],
        command="""\
gemini amend \\
  --sample {ped} \\
  {database} && \\
gemini set_somatic \\
  {options} \\
  {database} > \\
  {output}""".format(
            options=global_conf.global_get('set_somatic_and_actionable_mutations', 'set_somatic'),
            ped=ped,
            database=database,
            output=output,
        )
    )


def actionable_mutations(database, output):
    return Job(
        [database],
        [output],
        [
            ['gemini_annotations', 'module_gemini'],
            ['gemini_annotations', 'module_htslib']
        ],
        command="""\
gemini actionable_mutations \\
  {database} \\
  > {output}""".format(
            database=database,
            output=output,
        )
    )
