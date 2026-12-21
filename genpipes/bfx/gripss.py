# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# GenPipes Modules
from ..core.config import global_conf
from ..core.job import Job

def filter(
    gridss_vcf,
    gripss_vcf,
    gripss_filtered_vcf,
    output_id,
    sample,
    reference
    ):
    return Job(
        [gridss_vcf],
        [
            gripss_vcf,
            gripss_filtered_vcf
        ],
        [
            ['gripss_filter', 'module_java'],
            ['gripss_filter', 'module_gripss']
        ],
        command="""\
java -Djava.io.tmpdir={tmp_dir} {java_other_options} -Xmx{ram} -jar $GRIPSS_JAR  \\
  -ref_genome {reference_sequence} \\
  -known_hotspot_file {known_hotspot} \\
  -pon_sgl_file {pon_sgl} \\
  -pon_sv_file {pon_sv} \\
  -vcf {gridss_vcf} \\
  -output_id {output_id} \\
  -output_dir {outdir} \\
  -sample {sample} \\
  -reference {reference}""".format(
            tmp_dir=global_conf.global_get('gripss_filter', 'tmp_dir'),
            java_other_options=global_conf.global_get('gripss_filter', 'java_other_options'),
            ram=global_conf.global_get('gripss_filter', 'ram'),
            reference_sequence=global_conf.global_get('gripss_filter', 'genome_fasta', param_type='filepath'),
            known_hotspot=global_conf.global_get('gripss_filter', 'known_hotspot', param_type='filepath'),
            pon_sgl=global_conf.global_get('gripss_filter', 'pon_sgl', param_type='filepath'),
            pon_sv=global_conf.global_get('gripss_filter', 'pon_sv', param_type='filepath'),
            gridss_vcf=gridss_vcf,
            output_id=output_id,
            outdir=os.path.dirname(gripss_vcf),
            sample=sample,
            reference=reference
        )
    )
