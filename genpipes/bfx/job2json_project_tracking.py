# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import logging
import os

from ..core.job import Job

log = logging.getLogger(__name__)

def run(input_file, samples, readsets, job_name, metrics):
    """
    Calls job2json_project_tracking within jobs to update metrics
    """
    # The project tracking json file is provided as an environment variable.
    # Variable is exported prior to job submission to avoid having the json filename in the job script.
    # The json filename contains a timestamp that caused unwanted restarts.
    return Job(
        [input_file],
        [],
        [],
        command="""\
module purge && \\
{job2json_project_tracking_script} \\
  -s {samples} \\
  -r {readsets} \\
  -j {job_name} \\
  -o $PT_JSON_OUTFILE \\
  -m {metrics}""".format(
    job2json_project_tracking_script=os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(__file__))), "tools", "job2json_project_tracking.py"),
    samples=samples,
    readsets=readsets,
    job_name=job_name,
    metrics=metrics
    )
  )
