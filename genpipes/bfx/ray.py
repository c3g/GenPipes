# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def ray(pathOut, pair1=[], pair2=[], single=[], options=""):
    if len(pair1)!=len(pair2):
        raise Exception("Error Ray: the number of paired files is different :" + len(pair1) + " - " + len(pair2))

    inputList = []
    strPair=""
    for i in range(len(pair1)):
        strPair = strPair + "-p " + pair1[i] + " " + pair2[i] + " "
        inputList.append(pair1[i])
        inputList.append(pair2[i])

    strSingle=""
    for i in range(len(single)):
        strSingle = strSingle + "-s " + single[i] + " "
        inputList.append(single[i])

    return Job(
        inputList,
        [#TODO add output files
         os.path.join(pathOut, "Scaffolds.fasta"),
         os.path.join(pathOut, "ScaffoldLengths.txt")
        ],
        [
            ['ray_assembly', 'module_gcc'],
            ['ray_assembly', 'module_openmpi'],
            ['ray_assembly', 'module_ray']
        ],
        command="""\
mpiexec {optionmpi} Ray -k {kmer} \\
  {pair} \\
  {single} \\
  -o {output}""".format(
        optionmpi=global_conf.global_get('ray_assembly', 'openmpi_options', required=False),
        rmdir=pathOut,
        mkdir=pathOut,
        kmer=global_conf.global_get('ray_assembly', 'kmer'),
        options=options,
        pair=strPair,
        single=strSingle,
        output=pathOut
        )
    )
