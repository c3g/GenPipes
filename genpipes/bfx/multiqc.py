# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def run(inputs,
        output,
        sample_name=None,
        ini_section='multiqc'):
    if not isinstance(inputs, list):
        inputs = [inputs]
    output = output + ".html"
    if sample_name:
        tmp_output = os.path.join(os.path.dirname(output), f"tmp_multiqc_{sample_name}")
    else:
        tmp_output = os.path.join(os.path.dirname(output), "tmp_multiqc")

    return Job(
        inputs,
        [output],
        [
            [ini_section, 'module_multiqc']
        ],
        command="""\
mkdir -p {tmp_output} && \\
TMPDIR={tmp_output} && \\
multiqc -f {options} \\
{input} \\
-n {output} && \\
rm -rf {tmp_output}""".format(
            options=global_conf.global_get(ini_section, 'options', required=False),
            input=" ".join([" \\\n  " + input for input in inputs]),
            output=output,
            tmp_output=tmp_output
        )
    )

def multiqc_run(
    yamlFile,
    input_files
    ):
    ## for now multiqc will run after hicup alignments are complete. Once Homer is added to multiqc, the input must change to refect homer tag dirs
    return Job(
        input_files,
        ["Analysis_Summary_Report.html"],
        module_entries = [
            ["multiqc_report", "module_multiqc"]
        ],
        command = """\
export MULTIQC_CONFIG_PATH={yamlFile} && \\
  multiqc .""".format(
            yamlFile = yamlFile
        )
    )
