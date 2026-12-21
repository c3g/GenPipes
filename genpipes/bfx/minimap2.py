# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job


def minimap2_ont(
    input,
    read_group,
    out_sam=None,
    ini_section='minimap2_ont'
    ):
    """
    Align nanopore reads to a reference using minimap2.

    :return: a job for nanopore alignment
    """

    genome_fasta = global_conf.global_get(ini_section, 'genome_fasta', required=True)

    return Job(
        [input],
        [out_sam],
        [
            [ini_section, "module_minimap2"]
        ],
        command="""\
minimap2 \\
  -t {threads} \\
  -ax {minimap_preset} {other_options} \\
  -R {read_group} \\
  {genome_fasta} \\
  {input}{out_sam}""".format(
            threads=global_conf.global_get(ini_section, 'threads'),
            minimap_preset=global_conf.global_get(ini_section, 'preset'),
            read_group=read_group,
            other_options=global_conf.global_get(ini_section, 'minimap2_other_options', required=False),
            genome_fasta=genome_fasta,
            input=input + "/*.fastq*" if input else "-",
            out_sam=" \\\n  > " + out_sam if out_sam else ""
        ),
        removable_files=[out_sam]
    )
