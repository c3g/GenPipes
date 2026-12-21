################################################################################
# Copyright (C) 2027 C3G, The Victor Phillip Dahdaleh Institute of Genomic Medicine at McGill University
#
# This file is part of GenPipes Pipelines.
#
# GenPipes Pipelines is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# GenPipes Pipelines is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with GenPipes Pipelines.  If not, see <http://www.gnu.org/licenses/>.
################################################################################
"""
List the continuous integration tests (CIT) of every pipeline.

Each pipeline lists its tests in genpipes/pipelines/<pipeline>/cit_tests.txt, one per line:
    <test name> <arguments for `genpipes <pipeline>`, after the -c ini files>
Placeholders: {testdata} = $MUGQIC_INSTALL_HOME/testdata, {pipelines} = the genpipes/pipelines folder.
Lines starting with # and empty lines are skipped.

Output, one line per test: <pipeline> <test name> <arguments>. The CIT driver
(c3g/cit_scripts, jobs/genpipes/genpipes_cit.sh) runs each of them with the
pipeline's base ini, the cluster ini and cit.ini.
"""

import os
import re
import sys

PIPELINES_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'pipelines')
# The test name becomes an output folder name: keep it plain.
NAME = re.compile(r'^[A-Za-z0-9][A-Za-z0-9_.-]*$')


def read_tests(pipelines_dir, testdata):
    """
    Return (tests, problems): tests is a list of (pipeline, name, arguments), problems a list of messages.
    """
    tests, problems, seen = [], [], set()
    for pipeline in sorted(os.listdir(pipelines_dir)):
        folder = os.path.join(pipelines_dir, pipeline)
        path = os.path.join(folder, 'cit_tests.txt')
        if not os.path.isfile(path):
            if os.path.isfile(os.path.join(folder, 'cit.ini')):
                problems.append(f"{pipeline}: has a cit.ini but no cit_tests.txt")
            continue
        count = 0
        with open(path) as f:
            for lineno, line in enumerate(f, 1):
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                name, _, args = line.partition(' ')
                where = f"{pipeline}/cit_tests.txt:{lineno}"
                if not NAME.match(name) or name in seen:
                    problems.append(f"{where}: bad or duplicate test name '{name}'")
                    continue
                args = args.strip().replace('{testdata}', testdata).replace('{pipelines}', pipelines_dir)
                if '{' in args:
                    problems.append(f"{where}: unknown placeholder in '{args}'")
                    continue
                # ini files of this repo can be checked here; test data lives on the clusters only
                missing = [a for a in args.split() if a.startswith(pipelines_dir) and not os.path.isfile(a)]
                if missing:
                    problems.append(f"{where}: missing file(s) {' '.join(missing)}")
                seen.add(name)
                count += 1
                tests.append((pipeline, name, args))
        if count == 0:
            problems.append(f"{pipeline}/cit_tests.txt: no tests")
    return tests, problems


def main(args):
    testdata = os.path.join(os.environ.get('MUGQIC_INSTALL_HOME', '/cvmfs/soft.mugqic/root'), 'testdata')
    tests, problems = read_tests(PIPELINES_DIR, testdata)
    for problem in problems:
        print(f"ERROR: {problem}", file=sys.stderr)
    if not args.check:
        for test in tests:
            print(' '.join(test))
    if problems:
        sys.exit(1)
