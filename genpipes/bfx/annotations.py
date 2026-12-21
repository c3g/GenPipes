# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
import os
from ..core.job import Job

def structural_variants(input, output):
    return Job(
        [input],
        [os.path.abspath(output)],
        [
            ['sv_annotation', 'module_python'],
            ['sv_annotation', 'module_sv_annotations']
        ],
        command="""\
rm -f {output} && \\
python $SVANNOT_PATH/simple_sv_annotation.py \\
        -g $SVANNOT_PATH/az-cancer-panel.txt \\
        -k $SVANNOT_PATH/fusion_pairs.txt  \\
        -o {output} \\
        {input}""".format(
            input=input,
            output=output,
        )
 )
