# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def ensemble(lumpy, manta, cnvkit, wham, delly, gatk, bam, sample_name, workdir, outdir, isize_mean, isize_sd, output_vcf, breakseq=None):
    return Job(
        [lumpy, manta, cnvkit, wham, delly, breakseq, gatk, bam],
        [output_vcf],
        [
            ['metasv_ensemble', 'module_spades'],
            ['metasv_ensemble', 'module_age'],
            ['metasv_ensemble', 'module_metasv'],
            ['metasv_ensemble', 'module_bedtools'],
        ],
        command="""\
run_metasv.py {options} \\
  --num_threads {threads} \\
  --reference {genome} \\
  --lumpy_vcf {lumpy} \\
  --manta_vcf {manta} \\
  {cnvkit} \\
  {wham} \\
  {delly} \\
  {gatk} \\
  {breakseq} \\
  --bam {bam} \\
  --sample {sample_name} \\
  --spades spades.py \\
  --age age_align \\
  --workdir {workdir} \\
  --outdir {outdir} \\
  {isize_mean} \\
  {isize_sd}""".format(
        options=global_conf.global_get('metasv_ensemble', 'options'),
        threads=global_conf.global_get('metasv_ensemble', 'threads'),
        genome=global_conf.global_get('metasv_ensemble', 'genome_fasta', type='filepath'),
        lumpy=lumpy,
        manta=manta,
        wham="--wham_vcf " + wham if wham else "",
        delly="--delly_vcf " + delly if delly else "",
        gatk="--gatk_vcf " + gatk if gatk else "",
        cnvkit="--cnvkit_vcf " + cnvkit if cnvkit else "",
        breakseq="--breakseq_vcf " + breakseq if breakseq else "",
        bam=bam,
        sample_name=sample_name,
        workdir=workdir,
        outdir=outdir,
        isize_mean="--isize_mean " + isize_mean if isize_mean else "",
        isize_sd="--isize_sd " + isize_sd if isize_sd else "",
        )
    )
