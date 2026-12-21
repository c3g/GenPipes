# SPDX-FileCopyrightText: C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
# SPDX-License-Identifier: LGPL-3.0-or-later

# Python Standard Modules
import re

class Step(object):
    def __init__(self, create_jobs, analyse_type=None):
        # Step name is used in Bash $JOB_ID variable, hence only alphanumeric and "_" characters are allowed
        step_name = create_jobs.__name__
        if re.search(r"^[a-zA-Z]\w+$", step_name):
            self._name = step_name
        else:
            raise Exception(f"""Error: step name "{step_name}" is invalid (should match [a-zA-Z][a-zA-Z0-9_]+)!""")

        self._name = step_name
        self._create_jobs = create_jobs
        self._jobs = []
        self._analyse_type = analyse_type

    @property
    def name(self):
        return self._name

    @name.setter
    def name(self, value):
        self._name = value

    @property
    def create_jobs(self):
        return self._create_jobs

    @create_jobs.setter
    def create_jobs(self, value):
        self._create_jobs = value

    @property
    def jobs(self):
        return self._jobs

    @jobs.setter
    def jobs(self, value):
        self._jobs = value

    @property
    def analyse_type(self):
        return self._analyse_type

    @analyse_type.setter
    def analyse_type(self, value):
        self._analyse_type = value

    def add_job(self, job):
        self.jobs.append(job)
        job.id = self.name + "_" + str(len(self.jobs)) + "_JOB_ID"
