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

"""
Run the command of a bfx job from a per-tool container image instead of a native module.

This is a temporary layer, meant to be deleted once every tool is installed as a module. The bfx wrappers know
nothing about it: pipelines apply in_container() to the jobs the wrappers return. To remove it, delete this file,
replace in_container(job, section) by job in the pipelines and drop the container_* keys from the ini files.

Not related to the GenPipes --container option, which runs GenPipes and all of its jobs inside one image.
"""

# Python Standard Modules
import os

# GenPipes Modules
from ..core.config import global_conf, _raise, SanitycheckError

def in_container(job, ini_section):
    """
    Make a job run inside the image set by container_image in ini_section. Without container_image, the job is
    returned unchanged and runs with its native modules.

    The job must hold a single command, as returned by a bfx function: apply it before concat_jobs or pipe_jobs.

    ini keys:
        container_image: image file or unpacked sandbox folder
        module_apptainer: module providing apptainer, it replaces the native modules of the job
        container_binds: comma-separated extra paths to bind (optional). The output folder, tmp_dir and the folders
            of inputs given as absolute paths are always bound.
    """
    image = global_conf.global_get(ini_section, 'container_image', required=False)
    if not image:
        return job

    if not os.path.exists(os.path.expandvars(image)):
        _raise(SanitycheckError(f"Error: container_image \"{image}\" of section [{ini_section}] does not exist!"))

    # Jobs run from the output folder, hence $PWD. Shell variables are expanded by the host before apptainer starts.
    binds = ["$PWD", global_conf.global_get(ini_section, 'tmp_dir')]
    binds.extend(bind.strip() for bind in global_conf.global_get(ini_section, 'container_binds', required=False, param_type='list'))
    for input_file in job.input_files:
        # /dev is already mounted by apptainer (e.g. /dev/stdin)
        if os.path.isabs(input_file) and not input_file.startswith("/dev/"):
            folder = os.path.dirname(input_file)
            if not any(folder == bind or folder.startswith(bind.rstrip("/") + "/") for bind in binds):
                binds.append(folder)

    # -e: do not leak host variables (JAVA_TOOL_OPTIONS, PYTHONPATH, R_LIBS...) into the image
    job.command = f"""\
apptainer exec -e \\
  --bind {",".join(dict.fromkeys(binds))} \\
  {image} \\
  {job.command}"""
    job.modules = [global_conf.global_get(ini_section, 'module_apptainer')]

    return job
