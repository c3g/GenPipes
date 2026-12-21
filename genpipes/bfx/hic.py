# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def create_input(bam_input, sample_name):
    return Job(
        [bam_input],
        [sample_name + ".juicebox.input", sample_name + ".juicebox.input.sorted"],
        [
            ["create_hic_file", "module_mugqic_tools"]
        ],
        command="""
bash CreateHicFileInput.sh \\
    {bam} \\
    {name} \\
    {tmpDir}""".format(
            bam=bam_input,
            name=sample_name,
            tmpDir=os.path.expandvars("$(pwd)")
        ),
        removable_files=[sample_name + ".juicebox.input", sample_name + ".juicebox.input.sorted", bam_input]
    )

def create_hic(juicebox_input, hic_output, assembly):
    return Job(
        [juicebox_input],
        [hic_output],
        [
            ["create_hic_file", "module_java"],
            ["create_hic_file", "module_juicer"]
        ],
        command="""
java -jar $juicer_JAR \\
  pre \\
  -q {q} \\
  {input} \\
  {output} \\
  {assembly}""".format(
	        q=global_conf.global_get('create_hic_file', 'q'),
            input=juicebox_input,
            output=hic_output,
            assembly=assembly
        )
    )
