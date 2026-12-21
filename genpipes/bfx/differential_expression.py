# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def deseq(
    design_file,
    count_matrix,
    output_dir
    ):

    localfit = "-l" if global_conf.global_get('differential_expression_deseq', 'localfit') else ""

    return  Job(
        [count_matrix],
        [os.path.join(output_dir, "deseq_results.csv"), os.path.join(output_dir, "dge_results.csv")],
        [
            ['differential_expression_deseq', 'module_mugqic_tools'],
            ['differential_expression_deseq', 'module_R']
        ],
        command="""\
Rscript $R_TOOLS/deseq.R \\
  -d {design_file} \\
  -c {count_matrix} \\
  -o {output_dir} \\
  {localfit}""".format(
            design_file=design_file,
            count_matrix=count_matrix,
            output_dir=output_dir,
            localfit=localfit
        )
    )

def deseq2(
    design_file,
    count_matrix,
    output_dir,
    outputs,
    batch_file=None
    ):

    localfit = "-l" if global_conf.global_get('differential_expression_deseq', 'localfit') else ""

    return  Job(
        [count_matrix],
        outputs,
        [
            ['differential_expression_deseq', 'module_mugqic_tools'],
            ['differential_expression_deseq', 'module_R']
        ],
        command="""\
Rscript $R_TOOLS/deseq2.R \\
  -d {design_file} \\
  -c {count_matrix} \\
  {batch_file} \\
  -o {output_dir} \\
  {localfit}""".format(
            design_file=design_file,
            count_matrix=count_matrix,
            batch_file=f"-b {batch_file}" if batch_file else "",
            output_dir=output_dir,
            localfit=localfit
        )
    )

def edger(
    design_file,
    count_matrix,
    output_dir,
    outputs
    ):

    return  Job(
        [count_matrix],
        outputs,
        [
            ['differential_expression_edger', 'module_mugqic_tools'],
            ['differential_expression_edger', 'module_R']
        ],
        command="""\
Rscript $R_TOOLS/edger.R \\
  -d {design_file} \\
  -c {count_matrix} \\
  -o {output_dir}""".format(
            design_file=design_file,
            count_matrix=count_matrix,
            output_dir=output_dir
        )
    )

def goseq(
    input_file,
    input_columns,
    output_file,
    gene_size_file=None,
    gene_ontology_file=None,
    ):

    return  Job(
        [input_file],
        [output_file],
        [
            ['differential_expression_goseq', 'module_mugqic_tools'],
            ['differential_expression_goseq', 'module_R']
        ],
        command="""\
Rscript $R_TOOLS/goseq.R {other_options} \\
  -a {gene_size_file} \\
  -G {gene_ontology_file} \\
  -d {input_file} \\
  -c {input_columns} \\
  -o {output_file}""".format(
            other_options=global_conf.global_get('differential_expression_goseq','other_options'),
            gene_size_file=gene_size_file if gene_size_file else global_conf.global_get('differential_expression_goseq', 'gene_size', param_type='filepath'),
            gene_ontology_file=gene_ontology_file if gene_ontology_file else global_conf.global_get('differential_expression_goseq', 'gene_ontology', param_type='filepath'),
            input_file=input_file,
            input_columns=input_columns,
            output_file=output_file
        )
    )

def sleuth(
    design_file,
    count_matrix,
    tx2gene_file,
    output_dir
    ):

    return Job(
        [count_matrix],
        [os.path.join(output_dir, "results.wt.gene.csv")],
        [
            ['sleuth_differential_expression', 'module_mugqic_tools'],
            ['sleuth_differential_expression', 'module_R']
        ],
        command="""\
Rscript $R_TOOLS/sleuth.R \\
  -d {design_file} \\
  -t {tx2gene_file} \\
  -o {output_dir}""".format(
            design_file=design_file,
            tx2gene_file=tx2gene_file,
            output_dir=output_dir
        )
    )
