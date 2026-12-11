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
Wrappers around BioDiscML (https://github.com/mickaelleclercq/BioDiscML), a
machine-learning-based biomarker discovery tool developed at Universite
Laval. Added to GenPipes as part of CFI Innovation Fund 2025 project #45950
(C3G core facility renewal), Activity 1.4 "New ML tools in GenPipes".

BioDiscML expects a single samples x features CSV file with a class column,
which is not the shape GenPipes count matrices come in (features x samples,
tab-separated, no class information). ``format_input`` bridges the two by
reformatting a GenPipes count matrix and design file into a BioDiscML-ready
training file for a given contrast.
"""

# Python Standard Modules
import os
import shlex

# GenPipes Modules
from ..core.config import global_conf
from ..core.job import Job


def format_input(
    count_matrix,
    design_file,
    contrast_name,
    output_csv
    ):
    """
    Reformat a GenPipes count matrix (features x samples, tab-separated)
    and its design file into the samples x features CSV expected by
    BioDiscML, appending a class column built from the design file's 1/2
    coding for the given contrast (1 = control, 2 = case). Samples coded 0,
    or absent from the contrast, are excluded.
    """
    class_column = global_conf.global_get('biodiscml', 'class_column_name')

    return Job(
        [count_matrix, design_file],
        [output_csv],
        [
            ['biodiscml', 'module_python']
        ],
        command="""\
( python3 - <<'EOF'
import csv

class_column = "{class_column}"
contrast_name = "{contrast_name}"

with open("{design_file}") as handle:
    reader = csv.reader(handle, delimiter='\\t')
    header = next(reader)
    contrast_index = header.index(contrast_name)
    labels = {{}}
    for row in reader:
        if not row:
            continue
        code = row[contrast_index]
        if code == "1":
            labels[row[0]] = "control"
        elif code == "2":
            labels[row[0]] = "case"

with open("{count_matrix}") as handle:
    reader = csv.reader(handle, delimiter='\\t')
    header = next(reader)
    sample_names = header[1:]
    kept_indices = [i for i, name in enumerate(sample_names) if name in labels]
    feature_rows = [row for row in reader if row]

with open("{output_csv}", "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["sample"] + [row[0] for row in feature_rows] + [class_column])
    for i in kept_indices:
        sample_name = sample_names[i]
        writer.writerow([sample_name] + [row[i + 1] for row in feature_rows] + [labels[sample_name]])
EOF
)""".format(
            class_column=class_column,
            contrast_name=contrast_name,
            design_file=design_file,
            count_matrix=count_matrix,
            output_csv=output_csv
        )
    )


def config(
    project_name,
    train_file,
    work_dir,
    output_config
    ):
    """
    Generate a BioDiscML config.conf file for a training run on
    ``train_file`` (as produced by ``format_input``).

    ``positiveClass`` is set to ``case`` (the design file's ``2``), so that
    the sensitivity, specificity, PPV, FDR, F-score and AUPRC reported by
    BioDiscML (>= 1.9) are those of the case class.

    ``wd`` is set to ``work_dir``: BioDiscML writes all its output files
    there, whatever the current directory. BioDiscML prefixes ``trainFile``
    with ``wd``, so ``train_file`` (which must be in ``work_dir``) is given
    relative to it.
    """
    class_column = global_conf.global_get('biodiscml', 'class_column_name')
    sampling = global_conf.global_get('biodiscml', 'sampling')
    number_of_best_models = global_conf.global_get('biodiscml', 'number_of_best_models')
    sorting_metric = global_conf.global_get('biodiscml', 'number_of_best_models_sorting_metric')
    cpus = global_conf.global_get('biodiscml', 'cpus')
    seed = global_conf.global_get('biodiscml', 'seed')
    other_options = global_conf.global_get('biodiscml', 'other_options', required=False)

    return Job(
        [train_file],
        [output_config],
        command="""\
mkdir -p {work_dir} && \\
( cat > {output_config} << CONF
project={project_name}
wd={work_dir}
trainFile={train_file}
excluded=sample
sampling={sampling}
doClassification=true
classificationClassName={class_column}
positiveClass=case
numberOfBestModels={number_of_best_models}
numberOfBestModelsSortingMetric={sorting_metric}
cpus={cpus}
seed={seed}
{other_options}
CONF
)""".format(
            work_dir=work_dir,
            output_config=output_config,
            project_name=project_name,
            train_file=os.path.relpath(train_file, work_dir),
            sampling=sampling,
            class_column=class_column,
            number_of_best_models=number_of_best_models,
            sorting_metric=sorting_metric,
            cpus=cpus,
            seed=seed,
            other_options=other_options
        )
    )


def train(
    config_file,
    train_file,
    outputs
    ):
    """
    Train BioDiscML models: feature ranking, then model/feature-subset
    search and evaluation across the classifiers configured in
    ``config_file``. Produces the ``<project>_c.classification.results.csv``
    summary table used by ``best_model`` to extract the final signature(s).
    Output files are written to the ``wd`` set in ``config_file``.
    """
    return Job(
        [config_file, train_file],
        outputs,
        [
            ['biodiscml', 'module_java'],
            ['biodiscml', 'module_biodiscml']
        ],
        command="""\
java -Djava.io.tmpdir={tmp_dir} {java_other_options} -Xmx{ram} -jar $BIODISCML_JAR \\
  -config {config_file} \\
  -train""".format(
            tmp_dir=global_conf.global_get('biodiscml', 'tmp_dir'),
            java_other_options=global_conf.global_get('biodiscml', 'java_other_options', required=False),
            ram=global_conf.global_get('biodiscml', 'ram'),
            config_file=config_file
        )
    )


def best_model(
    config_file,
    results_file,
    sentinel
    ):
    """
    Select the best model(s) from a BioDiscML training run (complete or
    interrupted), according to the sorting metric configured in
    ``config_file``, and write their signature/feature files
    (``<project>_d.<model>.*``) to the ``wd`` set in ``config_file``.

    These files are named after the selected model and its hyperparameters
    (e.g. ``<project>_d.misc.FLR_-R0.5_MCC_fb.all_features.csv``), which are
    only known after training, so they can't be declared as job outputs.
    ``sentinel`` (``<contrast>.bestmodel.done``) is a marker file created with
    ``touch`` once ``-bestmodel`` has finished: it is declared as the output
    instead, and the report step depends on it.
    """
    return Job(
        [config_file, results_file],
        [sentinel],
        [
            ['biodiscml', 'module_java'],
            ['biodiscml', 'module_biodiscml']
        ],
        command="""\
java -Djava.io.tmpdir={tmp_dir} {java_other_options} -Xmx{ram} -jar $BIODISCML_JAR \\
  -config {config_file} \\
  -bestmodel && \\
touch {sentinel}""".format(
            tmp_dir=global_conf.global_get('biodiscml', 'tmp_dir'),
            java_other_options=global_conf.global_get('biodiscml', 'java_other_options', required=False),
            ram=global_conf.global_get('biodiscml', 'ram'),
            config_file=config_file,
            sentinel=sentinel
        )
    )


def report(
    work_dir,
    project_name,
    notebook,
    sentinel,
    output_html,
    dataset_name="",
    ini_section='biodiscml_report'
    ):
    """
    Render the self-contained interactive HTML report for a completed
    BioDiscML run (model leaderboard, per-model PCA / clustered heatmap /
    confusion matrix / boxplots). Executes the bundled Jupyter notebook
    ``notebook`` with nbconvert, with code cells hidden. The output has no
    external dependency (Plotly embedded, no CDN).

    The report reads the results table and the ``<project>_d.*features.csv``
    files written by ``-bestmodel``. Their names depend on the selected
    models, so the job depends on ``sentinel`` instead, the marker file
    created at the end of ``best_model`` (see ``best_model``). The sorting
    metric is the same one used for ``-bestmodel``, so the retained model(s)
    are highlighted consistently. ``dataset_name`` (the input matrix file
    name, without extension) is the report title.
    """
    sorting_metric = global_conf.global_get('biodiscml', 'number_of_best_models_sorting_metric')
    # Shown in the report header: the version is the last part of the module name (mugqic/BioDiscML/1.9)
    biodiscml_version = global_conf.global_get('biodiscml', 'module_biodiscml').rsplit('/', 1)[-1]

    return Job(
        [sentinel],
        [output_html],
        [
            # The report module declares its Python as a prereq, so load it first.
            [ini_section, 'module_python'],
            [ini_section, 'module_biodiscml_report']
        ],
        command="""\
BIODISCML_OUTPUT_DIR=$(cd {work_dir} && pwd) \\
PROJECT={project_name} \\
SORT_METRIC={sorting_metric} \\
BIODISCML_VERSION={biodiscml_version} \\
DATASET_NAME={dataset_name} \\
jupyter nbconvert --to html --execute --no-input \\
  --HTMLExporter.mathjax_url="" \\
  --HTMLExporter.require_js_url="" \\
  --output $(cd {work_dir} && pwd)/{output_name} \\
  {notebook}""".format(
            work_dir=work_dir,
            project_name=project_name,
            sorting_metric=sorting_metric,
            biodiscml_version=biodiscml_version,
            dataset_name=shlex.quote(dataset_name),
            output_name=os.path.basename(output_html),
            notebook=notebook
        )
    )
