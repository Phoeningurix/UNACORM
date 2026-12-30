# UNACORM – DNA codecs under different error models

This is a fork of [UNACORM](https://github.com/AAnzel/UNACORM), the Unified DNA Codecs Platform by Aleksandar Anžel et al., extended by [Phoeningurix](https://github.com/Phoeningurix). UNACORM encodes files as DNA, simulates errors and decodes them again, so that DNA storage codecs can be compared.

The original ReadMe, with the paper, the citation, all codecs and their authors, is in [ReadMe_Original.md](ReadMe_Original.md).

**Contents:** [Summary](#summary) · [What was added](#what-was-added) · [Error models](#error-models) · [Results](#results) · [Where to find the results](#where-to-find-the-results) · [Project structure](#project-structure) · [How to run it](#how-to-run-it) · [Limitations](#limitations) · [Credits and license](#credits-and-license)

## Summary

**Question:** How well do DNA codecs recover a file, and does the answer depend on how the DNA errors are modelled?

**Approach:** Four codecs (SimpleCode, XORBasedCode, RaptorCode and DNA-Aeon) stored the same image (10,246 bytes) under three error models: UNACORM's original one, one in which some base changes are more likely than others, and one in which errors build up over storage time. Every combination of codec, model and error level was run three times, 471 runs in total.

**Main findings:**

- **The choice of codec matters far more than the choice of error model.** The ranking of the codecs is the same under all three models.
- **DNA-Aeon tolerates the most errors.** It recovered the file in every run up to about 1.1 to 1.3 % errors per base, depending on the model.
- **RaptorCode comes second**, with full recovery up to about 0.4 % (original and 2:1 model) or 0.75 % (Markov model).
- **SimpleCode and XORBasedCode** failed at the lowest error level of the original and 2:1 models (0.035 %). XORBasedCode still returned most of the file at low error rates.

![Recovered share of the file by error model, low error rates](Custom_Data/error_models_all_codecs/recovered_low_errors.png)

## What was added

| Addition | Where | Purpose |
|---|---|---|
| Transition/transversion error model | [Source/simulate_errors_ts_tv.py](Source/simulate_errors_ts_tv.py) | Makes some base changes more likely than others |
| Markov storage error model | [Source/simulate_errors_markov.py](Source/simulate_errors_markov.py) | Lets errors build up over months of storage |
| Command-line pipeline | [Source/run_cli.py](Source/run_cli.py) | Runs one file through the codecs without the website and saves every intermediate step |
| Codec evaluation | [Source/evaluate_codecs.py](Source/evaluate_codecs.py) | Repeats runs over many error levels and draws success rate graphs |
| Error model tests | [Error_Model_Tests/](Error_Model_Tests/) | Produced the results below: all four codecs, all three models, time and memory limits |
| Results | [Custom_Data/](Custom_Data/) | Tables, graphs, encoded DNA and decoded files |

Existing code was changed in these places:

- **DNA-Aeon decoder fixed** ([decode.py](Source/Encodings/DNA_Aeon/decode.py)). It read the packets that the encoder had saved *before* errors were added, so decoding succeeded no matter how damaged the DNA was. It now reads the packets recovered from the damaged DNA.
- **DNA-Aeon failures are reported** ([encode.py](Source/Encodings/DNA_Aeon/encode.py), [unified.py](Source/Encodings/DNA_Aeon/unified.py)). A crash now raises an error, and output from an earlier run can't be reused by mistake.
- **DNA-Aeon codebooks keep Unix line endings** ([.gitattributes](.gitattributes)). The encoder crashes with Windows line endings.
- **[utilities.py](Source/utilities.py)** can select an error model, save intermediate steps, and accept decoded results returned as a list.
- **[Dockerfile](Dockerfile) and [environment.yml](environment.yml)** include Chromium and `kaleido`, which are needed to export graphs as PDF or PNG.

## Error models

A *transition* swaps A↔G or C↔T. A *transversion* is any other base change.

| Model | Which base changes happen | Error level | Share of all errors |
|---|---|---|---|
| `original` | All three other bases are equally likely | Multiplier; 1 = 3.59 % errors per base | 66 % substitutions, 23 % deletions, 11 % insertions |
| `ts_tv` (2:1) | A transition is twice as likely as each transversion | Same as `original` | Same as `original` |
| `markov` | Same 2:1 rule, applied month by month | Storage time in years | 84 % substitutions, 8 % deletions, 8 % insertions |

The Markov model uses 3.17 × 10⁻⁷ errors per base and month. This rate and the 84/8/8 split come from the "E coli" storage entry in [Source/mesa.json](Source/mesa.json), the configuration of the MESA simulator. One MESA storage cycle is taken as one month. The model calculates the probabilities after *t* months as the matrix power *P^t*, so bases can also change several times or change back.

For comparison: 1,000 years are about 0.38 % errors per base, 5,000 years about 1.9 % and 25,000 years about 9.1 %.

## Results

### Where each codec stops working

A run counts as a success if the complete file was recovered. Extra bits after the end of the file are allowed, because SimpleCode always fills up its last sequence. The percentages are errors per base.

| Codec | Model | All 3 runs successful up to | Some runs successful | No run successful from |
|---|---|---|---|---|
| DNA-Aeon | original | 0.35 (1.26 %) | 0.375 (1.35 %): 2 of 3 | 0.4 (1.43 %) |
| | 2:1 | 0.3 (1.08 %) | 0.325 (1.17 %): 2 of 3 | 0.35 (1.26 %) |
| | Markov | 3,250 years (1.25 %) | 3,500 years (1.31 %): 1 of 3 | 4,000 years (1.52 %) |
| RaptorCode | original | 0.1 (0.36 %) | – | 0.2 (0.72 %) |
| | 2:1 | 0.1 (0.36 %) | – | 0.2 (0.72 %) |
| | Markov | 2,000 years (0.75 %) | – | 3,000 years (1.12 %) |
| SimpleCode | original, 2:1 | no errors only | – | 0.01 (0.035 %) |
| | Markov | no errors only | 1 year: 2 of 3 | 10 years (0.005 %) |
| XORBasedCode | original, 2:1 | no errors only | – | 0.01 (0.035 %) |
| | Markov | no errors only | 1 year: 2 of 3 | 10 years (0.004 %) |

### How the codecs fail

- **DNA-Aeon and RaptorCode fail abruptly.** They recover everything up to a threshold and almost nothing beyond it.
- **XORBasedCode fails gradually.** With the original model it still returned 98 % of the file at 0.035 % errors, 80 % at 0.36 % and 53 % at 0.72 %.
- **SimpleCode loses most of the file early:** on average it returned 10 % at 0.035 % errors with the original model.

The recovered share counts pieces of at least 8 bytes that are still in the right order, even if they have moved.

### Differences between the error models

- **Original and 2:1:** The results are close. DNA-Aeon fails slightly earlier with the 2:1 model, but three runs per level are too few to call this a real effect.
- **Markov:** RaptorCode survives 0.75 % errors here, but fails at 0.72 % with the other two models. A likely reason is that the Markov model has fewer insertions and deletions, which shift the rest of a sequence. This was not tested separately.

### Runtime

DNA-Aeon is much slower than the others: on average 6.3 minutes per run (at most 17.5), compared with less than a second for every other codec. It used up to 11.7 GB of memory. No run was stopped by the limits of 30 minutes per step and 13 GB.

## Where to find the results

Everything is in [Custom_Data/](Custom_Data/). Start with these graphs:

| Location | Content |
|---|---|
| [error_models_all_codecs/](Custom_Data/error_models_all_codecs/) | One panel per error model with all four codecs. `success_*` shows the success rate, `recovered_*` the recovered share of the file |
| [recovery_rate_per_codec/](Custom_Data/recovery_rate_per_codec/) | One graph per codec that compares the three error models |

Names ending in `_low_errors` are zoomed in on up to 2 % errors per base.

The complete test is in [Custom_Data/results/](Custom_Data/results/):

| File | Content |
|---|---|
| [summary.csv](Custom_Data/results/summary.csv) | One line per codec, error model and level, with the success rate |
| [results.csv](Custom_Data/results/results.csv) | Every single run, with errors, times, memory and seed |
| [recovered.csv](Custom_Data/results/recovered.csv) | Recovered share of the file for every run |
| [failures.csv](Custom_Data/results/failures.csv) | Where and why each codec failed first |
| [settings.json](Custom_Data/results/settings.json), [log.txt](Custom_Data/results/log.txt) | Settings and log of the test |
| [figures/](Custom_Data/results/figures/) | 30 graphs, each as `png`, `pdf` and interactive `html` |
| [encoded/](Custom_Data/results/encoded/), [decoded/](Custom_Data/results/decoded/) | The DNA sequences and the decoded files |

These tables and some of the overview graphs in `figures/` also contain runs of RepetitionCode, which is not part of this comparison.

The tested file is [Claude_Monet_Impression_medium.jpg](Custom_Data/Claude_Monet_Impression_medium.jpg).

## Project structure

```text
UNACORM/
├── ReadMe.md                      this file
├── ReadMe_Original.md             ReadMe of the original project
├── CONTRIBUTE.md                  how to add a codec
├── Dockerfile, environment.yml    installation
├── Custom_Data/                   NEW: test file and results
│   ├── error_models_all_codecs/   main graphs, one panel per error model
│   ├── recovery_rate_per_codec/   main graphs, one per codec
│   └── results/                   tables, all graphs, DNA and decoded files
├── Error_Model_Tests/             NEW: scripts that produced the results
│   ├── start.ps1                  starts, stops and continues a test
│   ├── run_overnight.py           the test itself, runs in the container
│   ├── merge_results.py           combines runs of several tests
│   ├── test_markov.py             checks the Markov model
│   ├── test_runner.py             checks the test script
│   ├── error_models_all_codecs/   scripts for the main graphs
│   ├── recovery_rate_per_codec/   scripts for the main graphs
│   └── COMMANDS.md                all commands and options
├── Data/                          files and cached results of the original benchmark
└── Source/
    ├── main.py, 1_home.py … 5_contact.py   the website (Streamlit)
    ├── utilities.py               encoding, errors, decoding (CHANGED)
    ├── visualize.py               graphs of the website
    ├── simulate_errors.py         original error model
    ├── simulate_errors_ts_tv.py   NEW: 2:1 error model
    ├── simulate_errors_markov.py  NEW: Markov error model
    ├── run_cli.py                 NEW: one file, without the website
    ├── evaluate_codecs.py         NEW: many error levels and repetitions
    ├── mesa_call.py, mesa.json    connection to the MESA simulator
    ├── benchmark_ui.py, benchmark_hpc.py   the original benchmark
    └── Encodings/                 one folder per codec (DNA_Aeon CHANGED)
```

## How to run it

### 1. Install

You need [Docker](https://docs.docker.com/engine/install/). The commands are for PowerShell.

```powershell
git clone https://github.com/Phoeningurix/UNACORM.git
```

```powershell
cd UNACORM
```

```powershell
docker build -t unacorm-local:stable .
```

Create the container. The two `-v` options share the test folders with your computer, so that you can use your own files and the results are kept:

```powershell
docker run -d --name unacorm-local -p 8501:8501 --add-host=host.docker.internal:host-gateway -v "${PWD}/Custom_Data:/app/Custom_Data" -v "${PWD}/Error_Model_Tests:/app/Error_Model_Tests" unacorm-local:stable
```

The website is now at <http://localhost:8501>. It uses the original error model or MESA; the new models are only available through the scripts below. Next time, `docker start unacorm-local` is enough.

For an installation without Docker (Conda), see [ReadMe_Original.md](ReadMe_Original.md#unacorm-conda-environment).

### 2. Test one file

[run_cli.py](Source/run_cli.py) encodes a file, adds errors, decodes it and shows the DNA before and after:

```powershell
docker exec -w /app unacorm-local conda run --no-capture-output -n unacorm_env python Source/run_cli.py Custom_Data/Claude_Monet_Impression_medium.jpg --methods RaptorCode --multiplier 0.1 --error-model ts_tv --out Custom_Data/cli
```

`Custom_Data/cli/` then contains two tables (`…_summary.csv`, `…_detail.csv`) and a folder per run with `encoded.fasta`, `after_errors.fasta`, the decoded file and `pipeline_log.txt`.

### 3. Evaluate codecs over many error levels

[evaluate_codecs.py](Source/evaluate_codecs.py) repeats this for several error levels and compares the `original` and `ts_tv` models:

```powershell
docker exec -w /app unacorm-local conda run --no-capture-output -n unacorm_env python Source/evaluate_codecs.py Custom_Data/Claude_Monet_Impression_medium.jpg --methods RaptorCode,XORBasedCode --error-model original,ts_tv --multipliers 0,0.05,0.1,0.2 --runs 3 --out Custom_Data/evaluation
```

The results are in `Custom_Data/evaluation/<model>/`, the comparison in `Custom_Data/evaluation/compare_original_vs_ts_tv/`. If you run the same command again, it continues where it stopped. DNA-Aeon usually needs more than the default limit of 120 seconds, so add for example `--timeout 1800` for it.

Both scripts list their codecs with `--list-methods` and their options with `--help`. They do not support the Markov model.

### 4. Compare all three error models

This is the test behind the results above, and the only one that includes the Markov model. The container must be running.

```powershell
cd Error_Model_Tests
```

If PowerShell refuses to run scripts, enter this once per window:

```powershell
Set-ExecutionPolicy -Scope Process Bypass
```

A short test with the fast codecs:

```powershell
.\start.ps1 -File Claude_Monet_Impression_medium.jpg -Codecs "SimpleCode,XORBasedCode,RaptorCode"
```

All four codecs, with the limits used for the results. DNA-Aeon alone needed about 14.5 hours, and Docker needs more than 13 GB of memory:

```powershell
.\start.ps1 -File Claude_Monet_Impression_medium.jpg -Codecs "SimpleCode,XORBasedCode,RaptorCode,DNA_Aeon" -Timeout 30 -MaxMemoryGB 13 -AeonThreads 6 -MaxHours 24
```

Show the progress:

```powershell
.\start.ps1 -Status
```

The results are written to `Error_Model_Tests/results/<file>_<date>/`, with the same files as `Custom_Data/results/`. Don't use the website during a test, because DNA-Aeon shares its working files with it. [COMMANDS.md](Error_Model_Tests/COMMANDS.md) explains how to stop and continue a test, and all options.

The published results combine several tests with seed 1. Afterwards, extra levels were added for DNA-Aeon to narrow down its threshold (such as 0.35 and 3,250 years). The command above doesn't include them; add them with `-Multipliers` and `-Years`.

### 5. Redraw the graphs and check the scripts

Redraw the main graphs from the saved results, without new runs. The new files are placed next to the script:

```powershell
docker exec unacorm-local /opt/conda/envs/unacorm_env/bin/python /app/Error_Model_Tests/error_models_all_codecs/plot_error_models.py
```

```powershell
docker exec unacorm-local /opt/conda/envs/unacorm_env/bin/python /app/Error_Model_Tests/recovery_rate_per_codec/plot_recovery_per_codec.py
```

Check the Markov model and the test script (in `Error_Model_Tests`):

```powershell
.\start.ps1 -Check
```

## Limitations

- **One small file.** Other sizes or file types may give different thresholds.
- **Three runs per level.** Success rates can only be 0, 33, 67 or 100 %, so small differences are not reliable.
- **Unevenly spaced levels.** Only DNA-Aeon was tested with extra levels near its threshold. RaptorCode's threshold lies somewhere between the two levels in the table.
- **Default settings.** Codecs add different amounts of redundancy, and the results were not adjusted for this.
- **Two changes in the 2:1 model.** It also draws a new base for every error, while the original model reuses one base for each sequence. A difference between the two can't be traced to the 2:1 rule alone.
- **Simulated errors only.** The Markov model covers storage, but not synthesis, copying or sequencing. Its storage times depend on the MESA rate and on treating one cycle as one month.
- **Not all UNACORM codecs are compared.** RepetitionCode, The2DCode, LTCode and OnlineCode are not included.

## Credits and license

UNACORM was created by Aleksandar Anžel, Chisom Anyabolu and co-authors: *The Unified Evaluation App for DNA Data Storage Codecs*, [arXiv:2608.09673](https://arxiv.org/abs/2608.09673). Please cite their paper if you use the platform. The BibTeX entry and the authors of each codec are in [ReadMe_Original.md](ReadMe_Original.md).

This ReadMe was made using [Claude](https://claude.com/claude-code), an AI assistant by Anthropic.

Licensed under the GNU General Public License, version 3.0 ([LICENSE](LICENSE)).
