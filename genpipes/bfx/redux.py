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
import os

# GenPipes Modules
from ..core.config import global_conf
from ..core.job import Job

def run(
    input_bams,
    sample_name,
    output_dir,
    tumor=False,
    ini_section='redux'
    ):
    """
    Merge the BAMs of one sample, mark duplicates or form consensus reads, unmap problematic regions and write the
    base quality recalibration and microsatellite jitter tables with
    [REDUX](https://github.com/hartwigmedical/hmftools/tree/master/redux).

    Arguments:
        input_bams (list): coordinate-sorted and indexed BAMs, all from the same sample.
        sample_name (str): sample name, used as prefix of all output files.
        output_dir (str): output folder, it has to exist.
        tumor (bool): allow the MSI model options, which only apply to tumor samples.
        ini_section (str): ini section holding the REDUX settings.
    Returns:
        Job: a job writing <output_dir>/<sample_name>.redux.bam, its index and the REDUX tables.
    """
    if not isinstance(input_bams, list):
        input_bams = [input_bams]

    prefix = os.path.join(output_dir, f"{sample_name}.redux")

    options = []
    for option in ['log_level', 'sequencing_type']:
        value = global_conf.global_get(ini_section, option, required=False)
        if value:
            options.append(f"-{option} {value}")

    for flag in ['form_consensus', 'umi_enabled', 'umi_duplex', 'skip_duplicate_marking', 'bqr_use_all_regions', 'bqr_write_plot']:
        if global_conf.global_get(ini_section, flag, required=False, param_type='boolean'):
            options.append(f"-{flag}")

    umi_duplex_delim = global_conf.global_get(ini_section, 'umi_duplex_delim', required=False)
    if umi_duplex_delim:
        options.append(f"-umi_duplex_delim '{umi_duplex_delim}'")

    msi_model_coefficients = global_conf.global_get(ini_section, 'msi_model_coefficients', required=False) if tumor else None
    if msi_model_coefficients:
        options.append(f"-msi_model_coefficients {msi_model_coefficients}")
    msi_model_error_rates = global_conf.global_get(ini_section, 'msi_model_error_rates', required=False) if tumor else None
    if msi_model_error_rates:
        options.append(f"-msi_model_error_rates {msi_model_error_rates}")

    other_options = global_conf.global_get(ini_section, 'other_options', required=False)
    if other_options:
        options.append(other_options)

    # Only list files REDUX always writes with the chosen options: a missing output would restart the job every time.
    outputs = [
        f"{prefix}.bam",
        f"{prefix}.bam.bai",
        f"{prefix}.bqr.tsv",
        f"{prefix}.duplicate_freq.tsv",
        f"{prefix}.jitter_params.tsv",
        f"{prefix}.ms_table.tsv.gz"
    ]
    if "-bqr_write_plot" in options:
        outputs.append(f"{prefix}.bqr.png")
    if msi_model_coefficients and msi_model_error_rates:
        outputs.append(f"{prefix}.msi_prediction.tsv")

    return Job(
        [*input_bams, *[f"{input_bam}.bai" for input_bam in input_bams]],
        outputs,
        [
            [ini_section, 'module_java'],
            [ini_section, 'module_R'],
            [ini_section, 'module_samtools'],
            [ini_section, 'module_redux']
        ],
        command="""\
java -Djava.io.tmpdir={tmp_dir} {java_other_options} -Xmx{ram} -jar {jar} \\
  -sample {sample_name} \\
  -input_bam {input_bams} \\
  -ref_genome {genome_fasta} \\
  -ref_genome_version {ref_genome_version} \\
  -ref_genome_msi_file {ref_genome_msi_file} \\
  -unmap_regions {unmap_regions} \\
  -bamtool {bamtool} \\
  {options} \\
  -threads {threads} \\
  -output_bam {prefix}.bam \\
  -output_dir {output_dir}""".format(
            tmp_dir=global_conf.global_get(ini_section, 'tmp_dir'),
            java_other_options=global_conf.global_get(ini_section, 'java_other_options', required=False),
            ram=global_conf.global_get(ini_section, 'ram'),
            jar=global_conf.global_get(ini_section, 'redux_jar', required=False) or "$REDUX_JAR",
            sample_name=sample_name,
            input_bams=",".join(input_bams),
            genome_fasta=global_conf.global_get(ini_section, 'genome_fasta', param_type='filepath'),
            ref_genome_version=global_conf.global_get(ini_section, 'ref_genome_version'),
            ref_genome_msi_file=global_conf.global_get(ini_section, 'ref_genome_msi_file', param_type='filepath'),
            unmap_regions=global_conf.global_get(ini_section, 'unmap_regions', param_type='filepath'),
            # REDUX checks that this path exists: a bare "samtools" is refused
            bamtool=global_conf.global_get(ini_section, 'bamtool', required=False) or "$(which samtools)",
            options=" \\\n  ".join(options),
            threads=global_conf.global_get(ini_section, 'threads', param_type='posint'),
            prefix=prefix,
            output_dir=output_dir
        )
    )
