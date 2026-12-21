# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job


def pycoqc(readset_name, input_summary, output_directory, input_barcode=None, input_bam=None):
    """
    Create a pycoQC job for nanopore reads QC.

    :return: a job for nanopore QC using pycoQC
    """

    min_qual = global_conf.global_get('pycoqc', 'min_pass_qual')

    out_html = os.path.join(output_directory, readset_name + ".html")
    out_json = os.path.join(output_directory, readset_name + ".json")

    return Job(
        [input_summary, input_bam],
        [out_html, out_json],
        [["pycoqc", "module_pycoqc"]],
        command="""\
mkdir -p {output_directory} && \\
pycoQC --verbose {other_options} --summary_file {input_summary}{input_barcode}{input_bam} \\
    --report_title {readset_name} \\
    --min_pass_qual {min_qual} \\
    --html_outfile {out_html} \\
    --json_outfile {out_json}
        """.format(
            output_directory=output_directory,
            other_options=global_conf.global_get('pycoqc', 'other_options', required=False),
            input_summary=input_summary,
            input_barcode=" --barcode_file " + input_barcode if input_barcode else "",
            input_bam=" --bam_file " + input_bam if input_bam else "",
            readset_name=readset_name,
            min_qual=min_qual,
            out_html=out_html,
            out_json=out_json
        ),
        removable_files=[out_json]
    )
