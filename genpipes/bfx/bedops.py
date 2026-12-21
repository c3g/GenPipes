# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.job import Job


def sort_bed(input_bed, output_file, other_options=""):
    return Job(
        [input_bed],
        [output_file],
        [
            ['bed_sort', 'module_bedops']
        ],
        name="bed_sort." + os.path.basename(input_bed),
        command="""
sort-bed {other_options} \\
  {input} \\
  > {output}""".format(
            other_options=other_options,
            input=input_bed,
            output=output_file
        )
    )

def bedmap_echoMapId(bed1, bed2, output, split=True, other_options=""):
    return Job(
        [bed1, bed2],
        [output],
        [
            ['bedmap_echoMapId', 'module_bedops']
        ],
        name="bedmap_echoMapId." + os.path.basename(output),
        command="""
bedmap {other_options} \\
  --echo --echo-map-id \\
  {bed1} \\
  {bed2} \\
  {split} > {output}""" .format(
            other_options=other_options,
            bed1=bed1,
            bed2=bed2,
            split=" | tr '|' '\\t' " if split else "",
            output=output
        )
    )
