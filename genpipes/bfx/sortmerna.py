# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.config import global_conf
from ..core.job import Job

def paired(input1, input2, output_directory, output_directory_sample, sample, ini_section="sortmerna"):
    return Job(
		input_files=[input1, input2],
		output_files=[output_directory, output_directory_sample, os.path.join(output_directory_sample, sample + ".aligned.log")],
		module_entries=[
            [ini_section, 'module_sortmerna']
        ],
        command="""\
sortmerna --threads {threads} {other_options} \\
	--ref $SORTMERNA_DATA/rRNA_databases/rfam-5.8s-database-id98.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/rfam-5s-database-id98.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-arc-16s-id95.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-arc-23s-id98.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-bac-16s-id90.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-bac-23s-id98.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-euk-18s-id95.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-euk-28s-id98.fasta \\
	--reads {input1} \\
	--reads {input2} \\
    --aligned {output_directory_sample}/{sample}.aligned \\
    --kvdb {output_directory_sample}/kvdb \\
    --readb {output_directory_sample}/readb \\
    --idx-dir {output_directory}/idx-dir""".format(
			input1=input1,
			input2=input2,
        	threads=global_conf.global_get(ini_section, 'threads', required=True),
        	output_directory=output_directory,
        	output_directory_sample=output_directory_sample,
        	sample=sample,
        	other_options = global_conf.global_get(ini_section, 'other_options')
        )
	)

def single(input1, output_directory, output_directory_sample, sample, ini_section = "sortmerna"):
    return Job(
		input_files=[input1],
		output_files=[output_directory, output_directory_sample, os.path.join(output_directory_sample, sample + ".aligned.log")],
		module_entries=[
            [ini_section, 'module_sortmerna'],
        ],
        command="""\
sortmerna --threads {threads} {other_options} \\
	--ref $SORTMERNA_DATA/rRNA_databases/rfam-5.8s-database-id98.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/rfam-5s-database-id98.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-arc-16s-id95.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-arc-23s-id98.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-bac-16s-id90.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-bac-23s-id98.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-euk-18s-id95.fasta \\
	--ref $SORTMERNA_DATA/rRNA_databases/silva-euk-28s-id98.fasta \\
	--reads {input1} \\ 
    --aligned {output_directory_sample}/{sample}.aligned \\
    --kvdb {output_directory_sample}/kvdb \\
    --readb {output_directory_sample}/readb \\
    --idx-dir {output_directory}/idx-dir""".format(
			input1=input1,
        	threads=global_conf.global_get(ini_section, 'threads', required=True),
        	output_directory=output_directory,
        	output_directory_sample=output_directory_sample,
        	sample=sample,
        	other_options = global_conf.global_get(ini_section, 'other_options')
		)
	)
