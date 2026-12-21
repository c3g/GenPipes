# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def sym_link(input, readset, out_dir, type=None):
    sample = ""
    if type == "raw_reads":
        sample = readset.sample.name

    else:
        sample = readset.name


    prefix = os.path.join(out_dir, "deliverables", sample, global_conf.global_get('DEFAULT', 'experiment_type_abrev'), type)
    input_postfix = input.split("/")[-1]

    output = os.path.join(prefix, input_postfix)

    return Job(
        [input],
        [output],
        command="""\
mkdir -p {prefix} && \\       
ln -sf \\
  {input} \\
  {output}""".format(
        prefix=prefix,
        input=os.path.join(out_dir,input),
        output=output
        )
    )

def sym_link_pair(input, tumor_pair, out_dir, type=None, sample=None, profyle=False):
    if profyle:
        pair = ""
        if not (type == "raw_reads" or type == "alignment"):
            pair = tumor_pair.pair_profyle + "/"

        if sample == "Normal":
            prefix = os.path.join(out_dir, "analyses", tumor_pair.name, tumor_pair.normal_profyle, global_conf.global_get('DEFAULT', 'experiment_type_abrev'), pair + type)

        else:
            prefix = os.path.join(out_dir, "analyses", tumor_pair.name, tumor_pair.tumor_profyle, global_conf.global_get('DEFAULT', 'experiment_type_abrev'), pair + type)

    else:
        if sample == "Normal":
            prefix = os.path.join(out_dir, "deliverables", tumor_pair.name, tumor_pair.normal.name, global_conf.global_get('DEFAULT', 'experiment_type_abrev'), type)

        else:
            prefix = os.path.join(out_dir, "deliverables", tumor_pair.name, tumor_pair.tumor.name, global_conf.global_get('DEFAULT', 'experiment_type_abrev'), type)

    input_postfix = input.split("/")[-1]
    output = os.path.join(prefix, input_postfix)

    return Job(
        [input],
        [output],
        command="""\
mkdir -p {prefix} && \\
ln -s -f \\
  {input} \\
  {output}""".format(
        prefix=prefix,
        input=os.path.join(out_dir, input),
        output=output
        )
    )

def md5sum(input, output, out_dir):

    #output_file = os.path.join(out_dir, output)

    return Job(
        [input],
        [output],
    command="""\
md5sum {input} \\
  > {output}""".format(
        input=os.path.join(out_dir, input),
        output=os.path.join(out_dir, output),
        )
    )
