# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import os

# MUGQIC Modules
from ..core.job import Job

# This is general to all jobs
def render(
    job_input,
    job_name,
    input_rmarkdown_file,
    samples,
    readsets,
    render_output_dir,
    module_section="DEFAULT",
    prerun_r=""
    ):

    # input_rmarkdown_file='/root/blu/awe.some.Rmd';render_output_dir='report'
    output_markdown_file = os.path.join(render_output_dir, os.path.splitext(os.path.basename(input_rmarkdown_file))[0] + '.md')

    if not isinstance(job_input, list):
        job_input = [job_input]

    return Job(
        job_input, [output_markdown_file],
        [
            [module_section, 'module_R'],
            [module_section, 'module_pandoc']
        ],
        command="""\
R --no-save --no-restore <<-'EOF'
{prerun_r}
input_rmarkdown_file = '{input_rmarkdown_file}'
render_output_dir    = '{render_output_dir}'
rmarkdown_file       = basename(input_rmarkdown_file) # honoring a different WD that location of Rmd file in knitr is problematic
file.copy(from = input_rmarkdown_file, to = rmarkdown_file, overwrite = T)
rmarkdown::render(input = rmarkdown_file, output_format = c("html_document","md_document"), output_dir = render_output_dir  )
file.remove(rmarkdown_file)
EOF""".format(
            input_rmarkdown_file=input_rmarkdown_file,
            render_output_dir=render_output_dir,
            prerun_r=prerun_r
        ),
        name=job_name,
        samples=samples,
        readsets=readsets,
        report_files=[output_markdown_file],
    )
