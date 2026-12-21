# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job


def run(
    normal_bam,
    tumor_bam,
    output_dir,
    tumor_name,
    platform,
    region=None,
    ini_section='clairS'
    ):
    """
    Call somatic small variants with ClairS

    :return: a job for ClairS somatic small variant calling
    """

    outputs = [
        os.path.join(output_dir, "output.vcf.gz"),
        os.path.join(output_dir, "clair3_normal_germline_output.vcf.gz"),
        os.path.join(output_dir, "indel.vcf.gz"),
        os.path.join(output_dir, "snv.vcf.gz")
    ]

    return Job(
        [normal_bam, tumor_bam],
        outputs,
        [
            [ini_section, "module_clairS"],
        ],
        command="""\
run_clairs {other_options} \\
  --normal_bam_fn={normal_bam} \\
  --tumor_bam_fn {tumor_bam} \\
  --ref_fn={genome_fasta} \\
  --threads={threads} \\
  --platform="{platform}" \\
  --clair3_model_path={model_path} \\
  {region} {sites_to_call} \\
  --sample_name={tumor_name} \\
  --output_dir={output}""".format(
            other_options=global_conf.global_get(ini_section, 'other_options', required=False),
            normal_bam=normal_bam,
            tumor_bam=tumor_bam,
            genome_fasta=global_conf.global_get(ini_section, 'genome_fasta'),
            threads=global_conf.global_get(ini_section, 'threads'),
            platform=platform,
            model_path=global_conf.global_get(ini_section, 'model_path', param_type='dirpath'),
            region=region if region else "",
            sites_to_call="--vcf_fn=" + global_conf.global_get(ini_section, 'sites_to_call', required=False, param_type='filepath') if global_conf.global_get(ini_section, 'sites_to_call', required=False) else "",
            tumor_name=tumor_name,
            output=output_dir
        )
    )
