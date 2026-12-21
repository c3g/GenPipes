# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def scalpel_somatic(inputNormal, inputTumor, outputDir, bed, ini_section='scalpel'):

    return Job(
        [inputNormal, inputTumor, bed],
        [os.path.join(outputDir, 'main', 'somatic.5x.indel.vcf'), os.path.join(outputDir, 'main', 'common.5x.indel.vcf')],
        [
            [ini_section, 'module_perl'],
            [ini_section, 'module_scalpel']
        ],
        command="""\
scalpel-discovery --somatic \\
  --ref {reference_sequence} \\
  --normal {inputNormal} \\
  --tumor {inputTumor} \\
  --dir {outputDir} \\
  --numprocs {cores_per_job} \\
  --bed {bed}""".format(
        reference_sequence=global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
        inputNormal=inputNormal,
        inputTumor=inputTumor,
        outputDir=outputDir,
        cores_per_job=global_conf.global_get(ini_section, 'cores_per_job'),
        bed=bed
        )
    )

def scalpel_somatic_2pass(inputNormal, inputTumor, outputDir, bed, ini_section='scalpel'):

    return Job(
        [inputNormal, inputTumor, bed],
        [os.path.join(outputDir, 'main', 'somatic.5x.indel.vcf'), os.path.join(outputDir, 'main', 'common.5x.indel.vcf')],
        [
            [ini_section, 'module_perl'],
            [ini_section, 'module_scalpel']
        ],
        command="""\
scalpel-discovery --somatic --two-pass \\
  --ref {reference_sequence} \\
  --normal {inputNormal} \\
  --tumor {inputTumor} \\
  --dir {outputDir} \\
  --numprocs {cores_per_job} \\
  --bed {bed}""".format(
        reference_sequence=global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
        inputNormal=inputNormal,
        inputTumor=inputTumor,
        outputDir=outputDir,
        cores_per_job=global_conf.global_get(ini_section, 'cores_per_job'),
        bed=bed
        )
    )
