# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os
import re

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def bedGraphToBigWig(input_bed_graph, output_wiggle, header=True, ini_section='ucsc'):

    # If using GRCh37 assembly then create temporary dict file
    # only using autosomal + X + Y chromosomes and adding chr (e.g. chr1, instead of 1)
    if (global_conf.global_get('DEFAULT', 'assembly') == 'GRCh37') :
        chromosome_size_file = re.sub(".fa.fai", ".withchr.fa.fai",
                                      global_conf.global_get(ini_section,
                                                                 'chromosome_size', param_type='filepath'))
        chromosome_prefix = "chr"
        chromosome_sed = "| sed 's/MT/chrM/'"
    else :
        chromosome_size_file = global_conf.global_get(ini_section, 'chromosome_size', param_type='filepath')
        chromosome_prefix = ""
        chromosome_sed = ""

    # Check it the input is a real bedGrah (i.e. contains the bedGraph header : track type=bedGraph)
    # or if it is just a regular bed file (i.e. no bedGraph header)
    if header :
        remove_head_command="""\
({open} {input_bed_graph} | head -n 1 > {input_bed_graph}.head.tmp ; ec=$?; if [ "$ec" -eq 141 ]; then exit 0; else exit "$ec"; fi) && \\
{open} {input_bed_graph} | awk ' NR > 1 ' | sort  --temporary-directory={temp_dir} -k1,1 -k2,2n | \\
awk '{{if($0 !~ /^[A-W]/) print "{chrom}"$0; else print $0}}' | grep -v "GL\\|lambda\\|pUC19\\|KI\\|\\KN\\|random" {chromosome_sed} | \\
awk '{{printf "%s\\t%d\\t%d\\t%4.4g\\n", $1,$2,$3,$4}}' > {input_bed_graph}.body.tmp && \\
cat {input_bed_graph}.head.tmp {input_bed_graph}.body.tmp > {input_bed_graph}.sorted && \\
rm {input_bed_graph}.head.tmp {input_bed_graph}.body.tmp""".format(
            open="zcat" if (os.path.splitext(input_bed_graph)[1] == ".gz") else "cat",
            input_bed_graph=input_bed_graph,
            temp_dir=global_conf.global_get(ini_section, 'tmp_dir', required=True),
            chrom=chromosome_prefix,
            chromosome_sed=chromosome_sed
        )
    else:
        remove_head_command="""\
{open} {input_bed_graph} | sort --temporary-directory={temp_dir} -k1,1 -k2,2n | \\
awk '{{if($0 !~ /^[A-W]/) print "{chrom}"$0; else print $0}}' | grep -v "GL\\|lambda\\|pUC19\\|KI\\|\\KN\\|random" {chromosome_sed} | \\
awk '{{printf "%s\\t%d\\t%d\\t%4.4g\\n", $1,$2,$3,$4}}' > {input_bed_graph}.sorted""".format(
            open="zcat" if (os.path.splitext(input_bed_graph)[1] == ".gz") else "cat",
            input_bed_graph=input_bed_graph,
            temp_dir=global_conf.global_get(ini_section, 'tmp_dir', required=True),
            chrom=chromosome_prefix,
            chromosome_sed=chromosome_sed
        )

    return Job(
        [input_bed_graph],
        [input_bed_graph+".sorted", output_wiggle],
        [
            [ini_section, 'module_ucsc']
        ],
        command="""\
{remove_head_command} && \\
bedGraphToBigWig \\
  {input_bed_graph}.sorted \\
  {chromosome_size} \\
  {output_wiggle}""".format(
            remove_head_command=remove_head_command,
            chromosome_size=chromosome_size_file,
            input_bed_graph=input_bed_graph,
            output_wiggle=output_wiggle
        ),
        removable_files=[input_bed_graph+".sorted"]
    )

def bedToBigBed(bed_file, bigBed_file, ini_section='ucsc'):

    return Job(
        [bed_file],
        [bigBed_file],
        [
            [ini_section, 'module_ucsc']
        ],
        command="""\
bedToBigBed \\
  {bed_file} \\
  {chromosome_size} \\
  {bigBed_file}""".format(
            chromosome_size=global_conf.global_get(ini_section, 'chromosome_size', param_type='filepath'),
            bed_file=bed_file,
            bigBed_file=bigBed_file
        )
    )
