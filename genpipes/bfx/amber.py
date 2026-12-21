# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def run(normal, 
        tumor, 
        normal_name, 
        tumor_name, 
        output_dir, 
        other_options=None,
        ini_section="amber"
        ):
    tumor_output = os.path.join(output_dir, tumor_name + ".amber.baf.pcf")

    return Job(
        [normal, tumor],
        [tumor_output],
        [
            [ini_section, 'module_java'],
            [ini_section, 'module_R'],
            [ini_section, 'module_amber'],
        ],
        command="""\
java -Djava.io.tmpdir={tmp_dir} {java_other_options} -Xmx{ram} -jar $AMBER_JAR \\
    -threads {threads} {other_options} \\
    -ref_genome_version {build} \\
    -reference {reference} \\
    -reference_bam {reference_bam} \\
    -tumor {tumor} \\
    -tumor_bam {tumor_bam} \\
    -loci {loci} \\
    -output_dir {output_dir}""".format(
        tmp_dir=global_conf.global_get(ini_section, 'tmp_dir'),
        java_other_options=global_conf.global_get(ini_section, 'java_other_options'),
        ram=global_conf.global_get(ini_section, 'ram'),
        threads=global_conf.global_get(ini_section, 'threads'),
        build=global_conf.global_get(ini_section, 'assembly_alias2'),
        loci=global_conf.global_get(ini_section, 'loci'),
        reference=normal_name,
        reference_bam=normal,
        tumor=tumor_name,
        tumor_bam=tumor,
        other_options=other_options if other_options else "",
        output_dir=output_dir,
        )
    )
