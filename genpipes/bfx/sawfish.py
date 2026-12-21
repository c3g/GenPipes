# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job


def discover(
    input_file,
    output_dir,
    ini_section='sawfish'
    ):
    """
    Discover structural variants with sawfish.

    :return: a job for sawfish discover
    """

    genome_fasta = global_conf.global_get(ini_section, 'genome_fasta', required=True)
    outputs = [
        output_dir,
        output_dir + "/contig.alignment.bam",
        output_dir + "/sawfish.log"
    ]

    return Job(
        [input_file],
        outputs,
        [
            [ini_section, "module_sawfish"]
        ],
        command="""\
sawfish discover {other_options} \\
  --ref {genome_fasta} \\
  {expected_cn} \\
  --bam {input_file} \\
  --threads {threads} \\
  --output-dir {output_dir}""".format(
            threads=global_conf.global_get(ini_section, 'threads'),
            other_options=global_conf.global_get(ini_section, 'discover_options', required=False),
            genome_fasta=genome_fasta,
            expected_cn="--expected-cn " + global_conf.global_get(ini_section, 'cn_bed', required=False) if global_conf.global_get(ini_section, 'cn_bed', required=False) else "",
            input_file=input_file,
            output_dir=output_dir
        ),
    )

def joint_call(
    input_dir,
    output_dir,
    ini_section='sawfish'
    ):
    """
    Call structural variants with sawfish.

    :return: a job for sawfish discover
    """

    outputs = [
        output_dir + "/genotyped.sv.vcf.gz"
    ]

    return Job(
        [input_dir],
        outputs,
        [
            [ini_section, "module_sawfish"]
        ],
        command="""\
sawfish joint-call {other_options} \\
  --sample {input_dir} \\
  --threads {threads} \\
  --output-dir {output_dir}""".format(
            threads=global_conf.global_get(ini_section, 'threads'),
            other_options=global_conf.global_get(ini_section, 'call_options', required=False),
            input_dir=input_dir,
            output_dir=output_dir
        ),
    )
