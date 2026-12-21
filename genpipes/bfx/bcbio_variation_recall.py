# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def ensemble(input_callers, output, options):
    
    return Job(
        input_callers,
        [output],
        [
            ['bcbio_ensemble', 'module_bcbio_variation_recall'],
            ['bcbio_ensemble', 'module_bcftools'],
            ['bcbio_ensemble', 'module_java'],
        ],
        command="""\
$BCBIO_VARIATION_RECALL_HOME/bcbio.variation.recall ensemble \\
  {options} \\
  {output} \\
  {reference_sequence} \\
  {input_callers}""".format(
        tmp_dir=global_conf.global_get('bcbio_ensemble', 'tmp_dir'),
        java_other_options=global_conf.global_get('bcbio_ensemble', 'java_other_options'),
        ram=global_conf.global_get('bcbio_ensemble', 'ram'),
        options=options,
        output=output if output else "-",
        reference_sequence=global_conf.global_get('bcbio_ensemble', 'genome_fasta', param_type='filepath'),
        input_callers="  ".join("  \\\n  " + caller for caller in input_callers)
        )
    )

