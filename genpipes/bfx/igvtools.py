# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def compute_tdf(input, output):
    return Job(
        [input],
        [output],
        [
            ['compute_tdf', 'module_java'],
            ['compute_tdf', 'module_igvtools']
        ],
        command="""\
 java -Xmx{ram}  -Djava.awt.headless=true -jar $IGVTOOLS_JAR count {option} \\
  {input} \\
  {output} \\
  {genome}""".format(
        ram=global_conf.global_get('igvtools_compute_tdf', 'ram'),
        option=global_conf.global_get('igvtools_compute_tdf', 'option'),
        input=input,
        output=output,
        genome=global_conf.global_get('compute_tdf', 'igv_genome', param_type='filepath')
        )
    )
