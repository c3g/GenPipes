# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def run(tumor, patient_name, normal, bed, ini_section='svaba_run'):
    outputs = [patient_name + ".svaba.sv.vcf"]

    if normal:
        somatic_sv = patient_name + ".svaba.somatic.sv.vcf"
        germline_sv = patient_name + ".svaba.germline.sv.vcf"
        outputs = [somatic_sv, germline_sv]

    return Job(
        [tumor, normal],
        outputs,
        [
            [ini_section, 'module_svaba']
        ],
        command="""\
svaba run {options} \\
        -G {ref} \\
        -D {dbsnp}{bed} \\
        -a {name} \\
        -t {tumor} \\
        {normal}""".format(
            options=global_conf.global_get(ini_section, 'options'),
            ref=global_conf.global_get(ini_section, 'ref', param_type='filepath'),
            dbsnp=global_conf.global_get(ini_section, 'dbsnp'),
            bed=" -k " + bed if bed else "",
            name=patient_name,
            normal="-n " + normal if normal else "",
            tumor=tumor,
        )
    )
