# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def reference(
    prefix1,
    fasta_reference,
    fasta_consensus,
    title,
    prefix2,
    outfile,
    prefix3,
    infile2,
    outfile2,
    ini_section='mummer_reference'
    ):

    job = Job(
        [fasta_reference, fasta_consensus],
        [outfile, outfile + ".png", outfile2],
        [
            [ini_section, 'module_perl'],
            [ini_section, 'module_mummer'],
            [ini_section, 'module_gnuplot']
        ],
        command="""\
promer --maxmatch \\
  --mincluster {c} \\
  --prefix {prefix1} \\
  {fasta_reference} \\
  {fasta_consensus} && \\
mummerplot --png --layout --filter \\
  --title {title} \\
  --prefix {prefix2} \\
  {outfile} && \\
dnadiff \\
  --prefix {prefix3} \\
  {fasta_reference} \\
  {fasta_consensus} && \\
show-snps -rlTC \\
  -x {x} \\
  {infile2} \\
  > {outfile2}""".format(
        c=global_conf.global_get(ini_section, 'c', param_type='posint'),
        prefix1=prefix1,
        fasta_reference=fasta_reference,
        fasta_consensus=fasta_consensus,
        title=title,
        prefix2=prefix2,
        outfile=outfile,
        prefix3=prefix3,
        x=global_conf.global_get(ini_section, 'x', param_type='posint'),
        infile2=infile2,
        outfile2=outfile2
    ))

    # Mammouth does not have libgd by default. Module must be loaded explicitely
    if global_conf.global_get(ini_section, 'module_libgd', required=False):
        job.modules.append(global_conf.global_get(ini_section, 'module_libgd', required=False))

    return job

def self(
    prefix1,
    fasta_consensus,
    title,
    prefix2,
    outfile,
    ini_section='mummer_self'
    ):

    job = Job(
        [fasta_consensus],
        [outfile, outfile + ".png"],
        [
            [ini_section, 'module_perl'],
            [ini_section, 'module_mummer'],
            [ini_section, 'module_gnuplot']
        ],
        command="""\
nucmer --maxmatch \\
  --mincluster {c} \\
  --prefix {prefix1} \\
  {fasta_consensus} \\
  {fasta_consensus} && \\
mummerplot --png --layout --filter \\
  --title {title} \\
  --prefix {prefix2} \\
  {outfile}""".format(
        c=global_conf.global_get(ini_section, 'c', param_type='posint'),
        prefix1=prefix1,
        fasta_consensus=fasta_consensus,
        title=title,
        prefix2=prefix2,
        outfile=outfile
    ))

    # Mammouth does not have libgd by default. Module must be loaded explicitely
    if global_conf.global_get(ini_section, 'module_libgd', required=False):
        job.modules.append(global_conf.global_get(ini_section, 'module_libgd', required=False))

    return job
