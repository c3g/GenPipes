# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.job import Job

def blat_dna_vs_dna(ref, query, output, other_options=""):
    return Job(
        [ref, query],
        [output],
        [['blat_dnavsdna', 'module_ucsc']],
        command="""\
blat -t=dna -q=dna \\
  {ref} \\
  {query} \\
  {output} \\
  {other_options}""".format(
        ref=ref,
        query=query,
        output=output,
        other_options=other_options
        )
    )
