# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def paired(
        input_normal,
        input_tumor,
        tumor_name,
        output=None,
        region=[],
        ini_section='vardict_paired'
):
    return Job(
        [input_normal, input_tumor, region],
        [output],
        [
        [ini_section, 'module_vardict'],
        [ini_section, 'module_samtools'],
        [ini_section, 'module_perl'],
        [ini_section, 'module_R']
        ],
        command="""\
vardict \\
  -G {reference} \\
  -N {tumor_name} \\
  -b "{paired_samples}" \\
  {vardict_options}{region}{output}""".format(
        reference=global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
        tumor_name=tumor_name,
        paired_samples=input_tumor + "|" + input_normal,
        vardict_options=global_conf.global_get(ini_section, 'vardict_options'),
        region=" \\\n  " + region if region else "",
        output=" \\\n  > " + output if output else ""
        )
    )

def paired_java(
        input_normal,
        input_tumor,
        tumor_name,
        output=None,
        region=[],
        ini_section='vardict_paired'
):
    return Job(
        [input_normal, input_tumor, region],
        [output],
        [
        [ini_section, 'module_java'],
        [ini_section, 'module_vardict_java'],
        [ini_section, 'module_samtools'],
        [ini_section, 'module_perl'],
        [ini_section, 'module_R']
        ],
        command="""\
java {java_other_options} -Djava.io.tmpdir={tmp_dir} -Xms768m -Xmx{ram} -classpath {classpath} \\
  -G {reference} \\
  -N {tumor_name} \\
  -b "{paired_samples}" \\
  {vardict_options}{region}{output}""".format(
        tmp_dir=global_conf.global_get(ini_section, 'tmp_dir'),
        reference=global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
        tumor_name=tumor_name,
        paired_samples=input_tumor + "|" + input_normal,
        java_other_options=global_conf.global_get(ini_section, 'java_other_options'),
        ram=global_conf.global_get(ini_section, 'ram'),
        classpath=global_conf.global_get(ini_section, 'classpath'),
        vardict_options=global_conf.global_get(ini_section, 'vardict_options'),
        region=" \\\n  " + region if region else "",
        output=" \\\n  > " + output if output else ""
        )
    )

def testsomatic(
        input=None,
        output=None,
        ini_section='vardict_paired'
):
    return Job(
        [input],
        [output],
        [
        [ini_section, 'module_vardict_java'],
        [ini_section, 'module_R']
        ],
        command="""\
$VARDICT_BIN/testsomatic.R {input} {output}""".format(
        input=" \\\n " + input if input else "",
        output=" \\\n  > " + output if output else ""
        )
    )


def var2vcf(
        output,
        normal_name,
        tumor_name,
        input=None,
        ini_section='vardict_paired'
):
    return Job(
        [input],
        [output],
        [
        [ini_section, 'module_vardict_java'],
        [ini_section, 'module_perl']
        ],
        command="""\
perl $VARDICT_BIN/var2vcf_paired.pl \\
    -N "{pairNames}" \\
    {var2vcf_options}{input}{output}""".format(
        pairNames=tumor_name + "|" + normal_name,
        var2vcf_options=global_conf.global_get(ini_section, 'var2vcf_options'),
        input=" \\\n " + input if input else "",
        output=" \\\n  > " + output if output else ""
        )
    )

def dict2beds(
        dictionary,
        beds,
        ini_section='vardict_paired'
):
    return Job(
        [dictionary],
        beds,
        [
            [ini_section, 'module_mugqic_tools'],
            [ini_section, 'module_python']
        ],
        command="""\
dict2BEDs.py \\
  --dict {dictionary} \\
  --beds {beds} {dict2bed_options}""".format(
        dictionary=dictionary if dictionary else global_conf.global_get(ini_section, 'genome_dictionary', param_type='filepath'),
        beds=' '.join(beds),
        dict2bed_options=global_conf.global_get(ini_section, 'dict2bed_options')
        )
    )
