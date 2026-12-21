# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.job import Job

def call_TADs(matrix, output_dir, res, minwin, maxwin):

    prefix = os.path.splitext(os.path.basename(matrix))[0]

    output_scores = os.path.join(output_dir, "".join(("BoundaryScores_", prefix, "_binSize" , f'{float(int(res)/1000):g}' ,"_minW" + minwin + "_maxW" + maxwin + "_minRatio1.5.txt")))
    output_calls = os.path.join(output_dir, "".join(("TADBoundaryCalls_", prefix, "_binSize" , f'{float(int(res)/1000):g}' ,"_minW" + minwin + "_maxW" + maxwin + "_minRatio1.5_threshold0.2.txt")))

    return Job(
        [matrix],
        [output_scores, output_calls],
        [
            ["identify_TADs", "module_R"],
            ["identify_TADs", "module_mugqic_tools"]
        ],
        command="""
Rscript {RobusTAD} \\
  -i {input_matrix} \\
  -H \\
  -b {res} \\
  --minWin {minwin} \\
  --maxWin {maxwin} \\
  -o {ouput_dir}""".format(
            ouput_dir=output_dir,
            RobusTAD=os.path.expandvars("${R_TOOLS}/RobusTAD.R"),
            input_matrix=matrix,
            res=int(res)/1000,
            minwin=minwin,
            maxwin=maxwin
        ),
        removable_files=[matrix]
    )
