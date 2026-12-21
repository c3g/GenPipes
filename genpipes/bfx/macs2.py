# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def callpeak (options, genome_size, treatment_files, control_files, output_prefix_name, output, ini_section='macs2_callpeak'):

    return Job(
            treatment_files + control_files,
            output,
            [
                [ini_section, 'module_python'],
                [ini_section, 'module_macs2']
            ],
            command="""\
macs2 callpeak {options} {other_options} \\
  --tempdir {tmp_dir} \\
  --gsize {genome_size} \\
  --treatment \\
  {treatment_files}{control_files} \\
  --name {output_prefix_name} \\
  >& {output_prefix_name}.diag.macs.out""".format(
                options=options,
                other_options=global_conf.global_get(ini_section, 'other_options', required=False),
                tmp_dir=global_conf.global_get(ini_section, "tmp_dir"),
                genome_size=genome_size,
                treatment_files=" \\\n  ".join(treatment_files),
                control_files=" \\\n  --control \\\n  " + " \\\n  ".join(control_files) if control_files else " \\\n  --nolambda",
                output_prefix_name=output_prefix_name
            ),
            name="macs2_callpeak"
        )
