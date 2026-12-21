# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def intra_chrom_matrix_plot(fileNameRN, sample_name, chrom, res, output_dir, fileNamePlot, newFileNamePlot):
    return Job(
        [fileNameRN],
        [newFileNamePlot],
        [
            ["interaction_matrices_Chr", "module_python"],
            ["interaction_matrices_Chr", "module_HiCPlotter"]
        ],
        command="""\
HiCPlotter.py \\
  -f {fileNameRN} \\
  -n {name} \\
  -chr {chr} \\
  -r {res} \\
  -fh 0 \\
  -o {output_dir} \\
  -ptr 0 \\
  -hmc {hmc} && \\
mv {fileNamePlot} {newFileNamePlot}""".format(
            res=res,
            chr=chrom,
            fileNameRN=fileNameRN,
            name=sample_name,
            output_dir=output_dir,
            hmc=global_conf.global_get('interaction_matrices_Chr', 'hmc'),
            fileNamePlot=fileNamePlot,
            newFileNamePlot=newFileNamePlot
        ),
        name=f"interaction_matrices_Chr.plotting.{sample_name}_{chrom}_res{res}"
    )

def genome_wide_matrix_plot(fileNameRN, sample_name, res, output_dir, output_file):
    return Job(
        [fileNameRN],
        [output_file],
        [
            ["interaction_matrices_Chr", "module_python"],
            ["interaction_matrices_Chr", "module_HiCPlotter"]
        ],
        command="""\
HiCPlotter.py \\
  -f {fileNameRN} \\
  -n {name} \\
  -chr Genome \\
  -r {res} \\
  -fh 0 \\
  -o {output_dir} \\
  -ptr 0 \\
  -hmc {hmc} \\
  -wg 1""".format(
            res=res,
            fileNameRN=fileNameRN,
            name=sample_name,
            output_dir=output_dir,
            hmc=global_conf.global_get('interaction_matrices_Chr', 'hmc')
        ),
        name=f"interaction_matrices_genome.plotting.{sample_name}_res{res}"
    )
