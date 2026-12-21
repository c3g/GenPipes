# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def bisulfite_genotyper(input, cpg_output, snp_output):

    return Job(
        [input],
        [cpg_output, snp_output],
        [
            ['bissnp', 'module_java'],
            ['bissnp', 'module_bissnp']
        ],
        command="""\
java -Djava.io.tmpdir={tmp_dir} {java_other_options} -Xmx{ram} -jar $BISSNP_JAR \\
  --analysis_type BisulfiteGenotyper \\
  --reference_sequence {reference_genome} \\
  --input_file {input} \\
  --dbsnp {dbsnp} \\
  --vcf_file_name_1 {cpg_output} \\
  --vcf_file_name_2 {snp_output} \\
  --num_threads {threads}""".format(
            tmp_dir=global_conf.global_get('bissnp', 'tmp_dir'),
            java_other_options=global_conf.global_get('bissnp', 'java_other_options'),
            ram=global_conf.global_get('bissnp', 'ram'),
            reference_genome=global_conf.global_get('bissnp', 'genome_fasta'),
            input=input,
            dbsnp=global_conf.global_get('bissnp', 'known_variants'),
            cpg_output=cpg_output,
            snp_output=snp_output,
            threads=global_conf.global_get('bissnp', 'threads'),
        )
    )
