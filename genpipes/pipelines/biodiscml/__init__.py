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
import csv
import os

import shtab

# GenPipes Modules
from ...core.config import global_conf
from ...core.job import concat_jobs
from ...core.pipeline import Pipeline
from ...bfx import bash_cmd as bash
from ...bfx import biodiscml
from ..common import GenPipesPipeline

# Notebook bundled with the pipeline; override with `report_notebook` in the [biodiscml_report] ini section.
DEFAULT_REPORT_NOTEBOOK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "biodiscml_report.ipynb")


class BioDiscML(Pipeline):
    r"""
BioDiscML Pipeline
==================

Runs [BioDiscML](https://github.com/mickaelleclercq/BioDiscML) (Biomarker Discovery by Machine Learning)
on an arbitrary omics feature matrix (gene expression, proteomics, metabolomics, methylation,
clinico-pathological variables...) to discover a minimal biomarker signature and the best-performing
classifier for one or more contrasts.

BioDiscML automates the machine learning steps of biomarker discovery: data pre-processing, feature
ranking and selection, model selection and performance evaluation. It trains a large variety of
[Weka](https://www.cs.waikato.ac.nz/ml/weka/) classifiers across several feature search strategies
(forward/backward stepwise selection, "top k" features) and optimization criteria, evaluates each model
with several procedures (10-fold cross-validation, leave-one-out cross-validation, repeated holdout,
bootstrap, and an independent test set when sampling is enabled), and ranks them. It also retrieves
correlated features not included in the final model, to better understand the signature.

Unlike GenPipes' sequencing pipelines, this pipeline does not take FASTQ/BAM readsets as input: it takes a
features x samples matrix plus a GenPipes-style design file. It is deliberately standalone rather than a
step embedded in another pipeline, since BioDiscML itself is omics-agnostic: it can be pointed at the
output of rnaseq (`rawCountMatrix.tsv`, ideally after normalization and filtering), methylseq, or any
other feature table, GenPipes-produced or not.

Added as part of CFI Innovation Fund 2025 project #45950, Activity 1.4 ("New ML tools in GenPipes").

Input files
-----------

**Feature matrix** (`--feature-matrix`): tab-separated, features as rows and samples as columns. The first
column holds the feature IDs, the header row holds the sample names:

```text
gene	sample1	sample2	sample3	sample4
GENE_A	7.21	6.12	7.14	5.98
GENE_B	1.89	6.63	2.61	6.20
```

BioDiscML ranks features itself (information gain) and keeps at most the 1000 best, but its training time
grows quickly with the number of features and samples. Pre-filtering the matrix (e.g. removing lowly
expressed genes, or keeping the most variable/differential features) is strongly recommended for
large omics tables.

**Design file** (`--design`): the standard GenPipes
[design file](https://genpipes.readthedocs.io/en/latest/get-started/concepts/design_file.html): one row
per sample, one column per contrast, coded `1` (control), `2` (case) or `0` (excluded from that
contrast). Sample names must match the feature matrix header.

```text
sample	treated_vs_control
sample1	1
sample2	2
sample3	1
sample4	2
```

Each contrast is run independently, in its own `<contrast>/` output directory. Use `--contrasts` to run
only some of the design file's columns.

Configuration
-------------

BioDiscML is normally driven by a `config.conf` file. The pipeline generates it for each contrast from the
`[biodiscml]` section of the ini files:

| ini parameter | BioDiscML option | Description |
| --- | --- | --- |
| `class_column_name` | `classificationClassName` | Name of the class column built from the design file (`control`/`case`) |
| `sampling` | `sampling` | Split the data into a train set (2/3) and a test set (1/3) before training |
| `number_of_best_models` | `numberOfBestModels` | Number of models retained by `best_model` |
| `number_of_best_models_sorting_metric` | `numberOfBestModelsSortingMetric` | Metric used to rank and retain the models (default `AVG_MCC`; any column of the results file) |
| `cpus` | `cpus` | Number of threads used by BioDiscML; keep equal to `[biomarker_discovery] cluster_cpu` |
| `seed` | `seed` | Seed of BioDiscML's random number generators (default `1`): the same data, configuration and seed give the same results |
| `other_options` | any | Extra `key=value` lines appended verbatim to `config.conf` (one per line) |

The pipeline also sets `positiveClass=case`: the class-specific metrics (sensitivity, specificity, PPV,
FDR, F-score, AUPRC) are those of the `case` samples (coded `2` in the design file).

Any other BioDiscML option can be passed through `other_options`; see BioDiscML's
[config.conf template](https://github.com/mickaelleclercq/BioDiscML/blob/master/config.conf) for the
full list. For example, to restrict training to a few classifiers ("fast way") instead of BioDiscML's
full classifier collection:

```ini
[biodiscml]
other_options=
  classificationFastWay=true
  ccmd=bayes.NaiveBayes, AUC, top10
  ccmd=trees.J48, MCC, top10
```

`ram` sets the Java maximum heap (`-Xmx`); it must stay below the `cluster_mem` of the
`[biomarker_discovery]` and `[best_model]` sections, since the Java 8 build used by BioDiscML does not
detect the job's memory limit by itself.

Output files
------------

For each contrast, the pipeline writes into `<contrast>/`:

- `<contrast>.biodiscml_input.csv`: the training file given to BioDiscML (samples x features, plus the
  class column).
- `config.conf`: the generated BioDiscML configuration.
- `<contrast>_a.*`, `<contrast>_b.*`: BioDiscML's intermediate files (merged input data, then features
  ranked by information gain), in CSV and ARFF (Weka) formats.
- `<contrast>_c.classification.results.csv`: summary of all trained models with their evaluation metrics
  and selected features. Its main columns are:

  | Column | Description |
  | --- | --- |
  | `ID` | Model unique identifier |
  | `classifier`, `Options` | Weka classifier and its hyperparameters |
  | `OptimizedValue` | Criterion optimized during feature selection |
  | `SearchMode` | Feature search: forward (F), backward (B), forward-backward (FB), backward-forward (BF) stepwise selection, or "top k" features |
  | `nbrOfFeatures` | Number of features in the signature |
  | `TRAIN_10CV_*` | 10-fold cross-validation on the train set |
  | `TRAIN_LOOCV_*` | Leave-one-out cross-validation on the train set |
  | `TRAIN_RH_*`, `TRAIN_BS_*` | Repeated holdout and bootstrap on the train set |
  | `TEST_*` | Evaluation on the test set (empty when `sampling=false`) |
  | `TRAIN_TEST_RH_*`, `TRAIN_TEST_BS_*` | Repeated holdout and bootstrap on merged train and test sets |
  | `AVG_*`, `STD_*` | Average and standard deviation of the BER, MAE and MCC across all evaluations |
  | `AttributeList` | Selected features |

  Each evaluation reports accuracy (`ACC`), AUC, AUPRC, sensitivity (`SEN`), specificity (`SPE`),
  Matthews correlation coefficient (`MCC`), mean absolute error (`MAE`) and balanced error rate (`BER`),
  among others. Sensitivity, specificity, PPV, FDR, F-score and AUPRC are computed for the `case` class.
  See BioDiscML's [readme](https://github.com/mickaelleclercq/BioDiscML/blob/master/readme.md#output-files)
  for the complete list.
- For each retained model, `<contrast>_d.<model>.*`:
  - `*details.txt`: detailed information about the model, its performance, full signature and correlated
    features;
  - `*features.csv`: the values of the signature's features (`train_features.csv` for the train set,
    `all_features.csv` for train and test sets);
  - `*corrFeatures.csv`: the same, plus the features correlated with the signature;
  - `*.model`: the serialized Weka model, usable with BioDiscML's `-predict` mode on new data.
- `<contrast>.bestmodel.done`: marker file created at the end of the `best_model` step.
- `<contrast>.biodiscml_report.html`: the interactive HTML report (see `biodiscml_report`).

In the output directory itself, `log_report.<timestamp>.tsv` summarizes every job of the run.

Example
-------

```bash
genpipes biodiscml \
  --feature-matrix feature_matrix.tsv \
  --design design.tsv \
  -c $GENPIPES_INIS/biodiscml/biodiscml.base.ini $GENPIPES_INIS/common_ini/narval.ini \
  -o biodiscml_output \
  -g biodiscml_commands.sh
bash biodiscml_commands.sh
```

References
----------

Leclercq M, Vittrant B, Martin-Magniette ML, Scott Boyer MP, Perin O, Bergeron A, Fradet Y, Droit A.
Large-Scale Automatic Feature Selection for Biomarker Discovery in High-Dimensional OMICs Data.
*Front Genet.* 2019;10:452. [doi:10.3389/fgene.2019.00452](https://doi.org/10.3389/fgene.2019.00452)
([PMC6532608](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6532608/))
    """

    def __init__(self, *args, protocol="biodiscml", feature_matrix=None, design_file=None, contrasts=None, **kwargs):
        self.protocol = protocol
        self._feature_matrix = feature_matrix
        self._design_file = design_file
        self._contrasts_arg = contrasts
        super(BioDiscML, self).__init__(*args, **kwargs)

    @classmethod
    def argparser(cls, argparser):
        super().argparser(argparser)
        cls._argparser.add_argument(
            "--feature-matrix",
            dest="feature_matrix",
            help="Feature matrix to mine for biomarkers: features x samples, tab-separated, first column "
                 "= feature ID, header row = sample names (e.g. a GenPipes rawCountMatrix.tsv, or any "
                 "other omics feature table).",
            type=argparse.FileType('r'),
            required=True
            ).complete = shtab.FILE
        cls._argparser.add_argument(
            "--design",
            dest="design_file",
            help="GenPipes-style design file: one row per sample, one column per contrast, coded "
                 "1 (control) / 2 (case) / 0 (excluded).",
            type=argparse.FileType('r'),
            required=True
            ).complete = shtab.FILE
        cls._argparser.add_argument(
            "--contrasts",
            dest="contrasts",
            help="Comma-separated contrast column names (from the design file) to run BioDiscML on. "
                 "Default: all columns in the design file."
            )
        return cls._argparser

    @property
    def feature_matrix(self):
        return self._feature_matrix

    @property
    def design_file(self):
        return self._design_file

    @property
    def contrasts(self):
        if self._contrasts_arg:
            return [contrast.strip() for contrast in self._contrasts_arg.split(",") if contrast.strip()]
        with open(self.design_file.name) as handle:
            header = next(csv.reader(handle, delimiter='\t'))
        return header[1:]

    def biomarker_discovery(self):
        """
        For each requested contrast, reformats the feature matrix and design file into a BioDiscML
        training file (samples x features, with a class column built from the design file's 1/2 coding),
        generates a BioDiscML config.conf and trains models across BioDiscML's classifiers. Every trained
        model is appended to `<contrast>_c.classification.results.csv` as soon as it is evaluated.

        BioDiscML's full training (about 7,200 classifier/feature search combinations) can take many hours,
        or days, on large matrices. The best models are usually found early: on a 62 samples x 2,000
        features dataset, ~99% of the models were trained in the first 10% of the total runtime, the rest
        being a few slow classifiers (e.g. `rules.DTNB`, hours per model) that did not improve the top
        models. With 8 CPUs, ~85% of the models were trained in 24 h, with essentially the same best models.

        The default walltime (24 h) is therefore meant to cover most of the search, not all of it. If the
        training is stopped by the walltime, the models already trained are kept, and the next steps can be
        run on them with `-s 2-3`. To train longer, e.g. on larger datasets, raise the walltime with a
        custom ini file given after the base ini:

        ```ini
        [biomarker_discovery]
        cluster_walltime=72:00:00
        ```

        To train faster, pre-filter the features, or restrict the classifiers with `classificationFastWay`
        (see Configuration).
        """
        feature_matrix = os.path.relpath(self.feature_matrix.name, self.output_dir)
        design_file = os.path.relpath(self.design_file.name, self.output_dir)

        jobs = []
        for contrast in self.contrasts:
            contrast_directory = os.path.join(self.output_dir, contrast)
            train_file = os.path.join(contrast_directory, f"{contrast}.biodiscml_input.csv")
            config_file = os.path.join(contrast_directory, "config.conf")
            # BioDiscML always inserts ".classification." for doClassification=true runs
            results_file = os.path.join(contrast_directory, f"{contrast}_c.classification.results.csv")

            jobs.append(
                concat_jobs(
                    [
                        bash.mkdir(contrast_directory),
                        biodiscml.format_input(
                            feature_matrix,
                            design_file,
                            contrast,
                            train_file
                        ),
                        biodiscml.config(
                            contrast,
                            train_file,
                            contrast_directory,
                            config_file
                        ),
                        biodiscml.train(
                            config_file,
                            train_file,
                            [results_file]
                        )
                    ],
                    name=f"biomarker_discovery.{contrast}"
                )
            )

        return jobs

    def best_model(self):
        """
        For each contrast, selects the best model(s) among those trained by `biomarker_discovery`, ranked by
        the `number_of_best_models_sorting_metric` of the `[biodiscml]` ini section, and writes their
        signature and feature files (`<contrast>_d.<model>.*`). It also works on the models of an
        interrupted training (`-s 2-3`).

        The `_d` files are named after the selected models, which are only known after training, so the step
        creates a marker file, `<contrast>.bestmodel.done`, once it has finished: the `biodiscml_report` step
        depends on it.
        """
        jobs = []
        for contrast in self.contrasts:
            contrast_directory = os.path.join(self.output_dir, contrast)
            config_file = os.path.join(contrast_directory, "config.conf")
            results_file = os.path.join(contrast_directory, f"{contrast}_c.classification.results.csv")
            sentinel = os.path.join(contrast_directory, f"{contrast}.bestmodel.done")

            jobs.append(
                concat_jobs(
                    [
                        biodiscml.best_model(
                            config_file,
                            results_file,
                            sentinel
                        )
                    ],
                    name=f"best_model.{contrast}"
                )
            )

        return jobs

    def biodiscml_report(self):
        """
        For each contrast, renders a self-contained interactive HTML report from the BioDiscML outputs
        (`<contrast>.biodiscml_report.html`): ranked model leaderboard with the model(s) retained by
        `-bestmodel` highlighted, and for each retained model a PCA with confidence ellipses, a
        hierarchically clustered heatmap, the confusion matrix and per-feature boxplots. No external
        dependency: Plotly is embedded, the file opens in any browser.

        The report is rendered from a Jupyter notebook bundled with the pipeline
        (`biodiscml_report.ipynb`); set `report_notebook` in the `[biodiscml_report]` ini section to use a
        custom one.
        """
        notebook = global_conf.global_get('biodiscml_report', 'report_notebook', required=False) or DEFAULT_REPORT_NOTEBOOK

        jobs = []
        for contrast in self.contrasts:
            contrast_directory = os.path.join(self.output_dir, contrast)
            sentinel = os.path.join(contrast_directory, f"{contrast}.bestmodel.done")
            report_html = os.path.join(contrast_directory, f"{contrast}.biodiscml_report.html")

            jobs.append(
                concat_jobs(
                    [
                        biodiscml.report(
                            contrast_directory,
                            contrast,
                            notebook,
                            sentinel,
                            report_html,
                            dataset_name=os.path.splitext(os.path.basename(self.feature_matrix.name))[0],
                            ini_section='biodiscml_report'
                        )
                    ],
                    name=f"biodiscml_report.{contrast}"
                )
            )

        return jobs

    # Not a GenPipesPipeline (no readsets), but its log_report step only relies on the base Pipeline
    log_report = GenPipesPipeline.log_report

    def protocols(self):
        return {
            "biodiscml": [
                self.biomarker_discovery,
                self.best_model,
                self.biodiscml_report,
                self.log_report
            ]
        }

    @property
    def step_list(self):
        return self.protocols()[self._protocol]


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

    # Specific pipeline options
    feature_matrix = parsed_args.feature_matrix
    design_file = parsed_args.design_file
    contrasts = parsed_args.contrasts

    pipeline = BioDiscML(
        config_files,
        genpipes_file=genpipes_file,
        steps=steps,
        feature_matrix=feature_matrix,
        design_file=design_file,
        contrasts=contrasts,
        clean=clean,
        force=force,
        force_mem_per_cpu=force_mem_per_cpu,
        job_scheduler=job_scheduler,
        output_dir=output_dir,
        json_pt=json_pt,
        container=container
    )

    pipeline.submit_jobs()
