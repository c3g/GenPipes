################################################################################
# Copyright (C) 2025 C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
#
# This file is part of GenPipes.
#
# GenPipes is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# GenPipes is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with GenPipes.  If not, see <http://www.gnu.org/licenses/>.
################################################################################

# Python Standard Modules
import argparse
import logging
import os
import shtab

# GenPipes Modules
from ...core.config import global_conf, _raise, SanitycheckError
from ...core.job import Job, concat_jobs, pipe_jobs
from ...core.sample_tumor_pairs import parse_tumor_pair_file
from .. import common

from ...bfx import (
    bash_cmd as bash,
    bwa2,
    fastp,
    redux,
    sambamba
    )
from ...bfx.tool_container import in_container

log = logging.getLogger(__name__)

class OncoWGTS(common.Illumina):
    """
Onco WGTS Pipeline
================

A pipeline to analyse tumor/normal whole genome (and later transcriptome) sequencing data with the Hartwig WiGiTS tools. It reproduces, step by step, the analysis of [nf-core/oncoanalyser](https://github.com/nf-core/oncoanalyser) 3.0.0 with the same tools, versions and settings.

Available so far: FASTQ splitting, alignment with BWA-MEM2 and read post-processing with REDUX. Both protocols currently run the same DNA steps, so the readset file must only contain DNA readsets.

Attributes:
    pairs (file): The tumor pairs file, optional for the current steps.
    tumor_pairs (dict): The parsed tumor pairs file, empty without pairs file.
    output_dirs (dict): Output directory paths, relative to the pipeline output directory.
    """

    def __init__(self, *args, protocol="wgs", pairs_file=None, **kwargs):
        self._protocol = protocol
        self.pairs = pairs_file
        # Add pipeline specific arguments
        super().__init__(*args, **kwargs)

    @classmethod
    def argparser(cls, argparser):
        super().argparser(argparser)
        cls._argparser.add_argument(
            "-p",
            "--pairs",
            help="pairs file",
            type=argparse.FileType('r')
            ).complete = shtab.FILE
        cls._argparser.add_argument(
            "-t",
            "--type",
            help="Type of protocol (default wgs)",
            dest='protocol',
            choices=["wgs", "wgts"],
            default="wgs"
            )
        return cls._argparser

    @property
    def tumor_pairs(self):
        """
        The tumor_pairs attribute is a property that returns a parsed tumor pairs file.
        Returns:
            dict: A dictionary of tumor pairs.
        """
        if not hasattr(self, "_tumor_pairs"):
            self._tumor_pairs = parse_tumor_pair_file(self.pairs.name, self.samples) if self.pairs else {}
        return self._tumor_pairs

    @property
    def output_dirs(self):
        """
        Output directory paths.
        Returns:
            dict: Output directory paths.
        """
        return {
            'alignment_directory': os.path.relpath(os.path.join(self.output_dir, 'alignment'), self.output_dir)
        }

    @property
    def nb_splits(self):
        """
        Number of chunks per readset. It has to be known when the jobs are created, so it is a fixed number and not a
        number of reads per chunk as in oncoanalyser. 1 means no split.
        """
        return global_conf.global_get('split_fastq', 'nb_splits', required=False, param_type='posint') or 1

    def split_directory(self, readset):
        """
        Directory of the FASTQ and BAM chunks of a readset.
        """
        return os.path.join(self.output_dirs['alignment_directory'], readset.sample.name, readset.name, "split")

    def alignment_chunks(self, readset):
        """
        Single definition of the chunk files of a readset, shared by all the steps reading or writing them.
        Returns:
            list: One (chunk name, FASTQ 1, FASTQ 2, sorted BAM) tuple per chunk, or only one for the whole readset without split.
        """
        if readset.run_type != "PAIRED_END":
            _raise(SanitycheckError(f"Error: run type {readset.run_type} is invalid for readset {readset.name} (should be PAIRED_END)!"))
        if not (readset.fastq1 and readset.fastq2):
            _raise(SanitycheckError(f"Error: FASTQ1 and FASTQ2 are required for readset {readset.name}, BAM input is not supported!"))

        if self.nb_splits == 1:
            bam = os.path.join(self.output_dirs['alignment_directory'], readset.sample.name, readset.name, f"{readset.name}.sorted.bam")
            return [(readset.name, readset.fastq1, readset.fastq2, bam)]

        directory = self.split_directory(readset)
        return [
            (f"{readset.name}.{i:04d}", fastq1, fastq2, os.path.join(directory, f"{i:04d}.{readset.name}.sorted.bam"))
            for i, (fastq1, fastq2) in enumerate(fastp.split_files(directory, readset.name, self.nb_splits), 1)
        ]

    def split_fastq(self):
        """
        Split the FASTQ files of each readset into a fixed number of chunks (nb_splits in the ini) with [fastp](https://github.com/OpenGene/fastp), to align them in parallel.
        Reads are neither trimmed nor filtered. No job is created when nb_splits is 1.
        """
        jobs = []
        if self.nb_splits == 1:
            log.info("nb_splits is 1: FASTQ files are aligned without being split")
            return jobs

        for readset in self.readsets:
            # Checks that the readset is supported
            self.alignment_chunks(readset)
            directory = self.split_directory(readset)
            split_job = in_container(
                fastp.split(
                    readset.fastq1,
                    readset.fastq2,
                    directory,
                    readset.name,
                    self.nb_splits,
                    ini_section='split_fastq'
                ),
                'split_fastq'
            )
            jobs.append(
                concat_jobs(
                    [
                        bash.mkdir(directory),
                        split_job
                    ],
                    name=f"split_fastq.{readset.name}",
                    samples=[readset.sample],
                    readsets=[readset],
                    output_dependency=split_job.output_files,
                    removable_files=[]
                )
            )

        return jobs

    def bwa_mem2_sort_chunks(self):
        """
        Align each chunk (or each readset if it was not split) to the reference genome with [BWA-MEM2](https://github.com/bwa-mem2/bwa-mem2), then sort and index it with [Sambamba](http://lomereiter.github.io/sambamba/index.html).
        Chunks are not merged here: REDUX takes all the chunks of a sample as input.
        """
        jobs = []
        # Given to bwa2.mem as ref because it is a prefix: left to itself, bwa2.mem requires a file with that exact name
        genome_index = global_conf.global_get('bwa_mem2_sort_chunks', 'genome_bwa2_index', param_type='prefixpath')
        sequencing_center = global_conf.global_get('bwa_mem2_sort_chunks', 'sequencing_center', required=False)
        sequencing_technology = global_conf.global_get('bwa_mem2_sort_chunks', 'sequencing_technology', required=False) or "Illumina"

        for readset in self.readsets:
            # Same read group as bwa_mem2_samtools_sort in the other pipelines. It differs from the oncoanalyser one
            # (ID is sample.library.lane), without effect on the results: WiGiTS tools only carry it along.
            read_group = "'@RG" + \
                f"\\tID:{readset.name}" + \
                f"\\tSM:{readset.sample.name}" + \
                f"\\tLB:{readset.library or readset.sample.name}" + \
                (f"\\tPU:{readset.sample.name}.{readset.run}.{readset.lane}" if readset.run and readset.lane else "") + \
                (f"\\tCN:{sequencing_center}" if sequencing_center else "") + \
                f"\\tPL:{sequencing_technology}'"

            for chunk_name, fastq1, fastq2, bam in self.alignment_chunks(readset):
                jobs.append(
                    concat_jobs(
                        [
                            bash.mkdir(os.path.dirname(bam)),
                            # Jobs do not run with pipefail: without it, a crash of bwa-mem2 would give a truncated
                            # BAM and a successful job
                            Job(command="set -o pipefail"),
                            pipe_jobs(
                                [
                                    in_container(
                                        bwa2.mem(
                                            fastq1,
                                            fastq2,
                                            read_group=read_group,
                                            ref=genome_index,
                                            ini_section='bwa_mem2_sort_chunks'
                                        ),
                                        'bwa_mem2_sort_chunks'
                                    ),
                                    in_container(
                                        sambamba.view(
                                            "/dev/stdin",
                                            None,
                                            global_conf.global_get('sambamba_sort_chunks', 'view_options')
                                        ),
                                        'sambamba_sort_chunks'
                                    ),
                                    in_container(
                                        sambamba.sort(
                                            "/dev/stdin",
                                            bam,
                                            global_conf.global_get('sambamba_sort_chunks', 'tmp_dir'),
                                            global_conf.global_get('sambamba_sort_chunks', 'sort_options')
                                        ),
                                        'sambamba_sort_chunks'
                                    )
                                ],
                                removable_files=[]
                            )
                        ],
                        name=f"bwa_mem2_sort_chunks.{chunk_name}",
                        samples=[readset.sample],
                        readsets=[readset],
                        # sambamba sort also writes the index
                        output_dependency=[bam, f"{bam}.bai"],
                        removable_files=[bam, f"{bam}.bai"]
                    )
                )

        return jobs

    def redux(self):
        """
        Merge all the aligned chunks of a sample, mark duplicates and form consensus reads, unmap problematic regions and measure base quality and microsatellite jitter with [REDUX](https://github.com/hartwigmedical/hmftools/tree/master/redux).
        There is one job per sample, for tumor and normal samples separately.
        """
        jobs = []
        tumors = [tumor_pair.tumor.name for tumor_pair in self.tumor_pairs.values()]

        for sample in self.samples:
            output_dir = os.path.join(self.output_dirs['alignment_directory'], sample.name, "redux")
            redux_job = in_container(
                redux.run(
                    [bam for readset in sample.readsets for _, _, _, bam in self.alignment_chunks(readset)],
                    sample.name,
                    output_dir,
                    tumor=sample.name in tumors,
                    ini_section='redux'
                ),
                'redux'
            )
            jobs.append(
                concat_jobs(
                    [
                        bash.mkdir(output_dir),
                        redux_job
                    ],
                    name=f"redux.{sample.name}",
                    samples=[sample],
                    readsets=list(sample.readsets),
                    output_dependency=redux_job.output_files,
                    removable_files=[]
                )
            )

        return jobs

    @property
    def step_list(self):
        return self.protocols()[self._protocol]

    def protocols(self):
        """
        Returns the protocol for the pipeline.
        Returns:
            dict: A dictionary of protocols for the pipeline.
        """
        return {
            'wgs': [
                self.split_fastq,
                self.bwa_mem2_sort_chunks,
                self.redux
            ], 'wgts': [
                self.split_fastq,
                self.bwa_mem2_sort_chunks,
                self.redux
            ]
        }

def main(parsed_args):
    """
    The function that will call this pipeline!
    Parameters:
        parsed_args (argparse.Namespace): The parsed arguments from the command line.
    """

    # Pipeline config
    config_files = parsed_args.config

    # Common Pipeline options
    genpipes_file = parsed_args.genpipes_file
    container = parsed_args.container
    clean = parsed_args.clean
    json_pt = parsed_args.json_pt
    force = parsed_args.force
    force_mem_per_cpu = parsed_args.force_mem_per_cpu
    job_scheduler = parsed_args.job_scheduler
    output_dir = parsed_args.output_dir
    steps = parsed_args.steps
    readset_file = parsed_args.readsets_file
    design_file = parsed_args.design_file
    protocol = parsed_args.protocol
    pairs_file = parsed_args.pairs

    pipeline = OncoWGTS(config_files, genpipes_file=genpipes_file, steps=steps, readsets_file=readset_file, clean=clean, force=force, force_mem_per_cpu=force_mem_per_cpu, job_scheduler=job_scheduler, output_dir=output_dir, design_file=design_file, json_pt=json_pt, container=container, protocol=protocol, pairs_file=pairs_file)

    pipeline.submit_jobs()
