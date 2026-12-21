# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

from ..core.job import Job

def bigWigToBedGraph(input_bigWigFile, output_bedgraph):
    # Remove the chr_ prefix to convert on whole genome or change chrom number to convert only for specified chromosome
    # bigWigFile_name = os.path.basename(bigWigFile)
    # output_bedgraph = os.path.join(output_dir, "chr1_"+bigWigFile_name+".bedgraph")

    return Job(
        [input_bigWigFile],
        [],
        [['ucsc', 'module_ucsc']],
        name="bigwig_to_bedgraph",
        command="""bigWigToBedGraph {bigwig} {output_file}""".format(
            bigwig=input_bigWigFile,
            output_file=output_bedgraph
            )
        )

def bigWigInfo(input_bigwig, output):
   # output = os.path.join(output_dir, "bigwiginfo_"+ os.path.basename(input_bigwig) + ".txt")

    return Job(
        [input_bigwig],
        [output],
        [['ucsc', 'module_ucsc']],
        name="bigwiginfo",
        command="""bigWigInfo {input_bigwig} > {output}""".format(
            input_bigwig=input_bigwig,
            output=output
            )
        )
