# Commands for the codec tests

Run all commands in PowerShell, from this folder:

```powershell
cd path\to\UNACORM\Error_Model_Tests
```

If PowerShell refuses to run the script, enter this once per window:

```powershell
Set-ExecutionPolicy -Scope Process Bypass
```

## 1. Before a test

Start Docker Desktop, then the UNACORM container:

```powershell
docker start unacorm-local
```

Only if you want MESA runs:

```powershell
docker start mesa_dna_sim-postgres-1 mesa_dna_sim-redis-1 mesa_dna_sim-web-1
```

Check that everything is running:

```powershell
docker ps
```

Put the file you want to test into `Custom_Data`. Its name must not contain spaces.

While a test runs: keep the PC on and the lid open, and don't use the UNACORM
website (DNA_Aeon shares its working files with it).

## 2. Start a test

Choose the file from a list:

```powershell
.\start.ps1
```

Start directly with a file:

```powershell
.\start.ps1 -File Claude_Monet_Impression_medium.jpg
```

The test runs in rounds. In every round, each codec runs once without errors and
once at every error level. The graphs use complete rounds only, so all codecs
have the same number of runs.

With MESA as well (slow, off by default):

```powershell
.\start.ps1 -File Claude_Monet_Impression_medium.jpg -Models "original,ts_tv,markov,mesa"
```

Only some codecs and error models:

```powershell
.\start.ps1 -File Claude_Monet_Impression_medium.jpg -Codecs "RaptorCode,XORBasedCode" -Models "original,ts_tv,markov"
```

Only DNA_Aeon, one run per level, at most 3 minutes per step:

```powershell
.\start.ps1 -File Claude_Monet_Impression_medium.jpg -Codecs DNA_Aeon -Models "original,ts_tv,markov" -Runs 1 -Timeout 3
```

Your own error levels and years:

```powershell
.\start.ps1 -File Claude_Monet_Impression_medium.jpg -Multipliers "0.01,0.05,0.1,0.5" -Years "1,100,1000,5000"
```

A second, independent test with other random errors:

```powershell
.\start.ps1 -File Claude_Monet_Impression_medium.jpg -Seed 2
```

## 3. While a test is running

Show the progress of the latest test:

```powershell
.\start.ps1 -Status
```

Stop after the current run. The graphs are still drawn:

```powershell
.\start.ps1 -Stop
```

## 4. Continue a test or redraw its graphs

List all tests. The folder name is needed for the next commands:

```powershell
Get-ChildItem .\results -Directory | Sort-Object LastWriteTime | Select-Object Name, LastWriteTime
```

Continue a stopped or interrupted test. It keeps its file, codecs, levels,
limits and seed (put in the folder name):

```powershell
.\start.ps1 -Resume FOLDER_NAME
```

Only redraw the tables and graphs, without new runs:

```powershell
.\start.ps1 -Resume FOLDER_NAME -PlotOnly
```

Redraw them so that only bit-for-bit identical files count as a success:

```powershell
.\start.ps1 -Resume FOLDER_NAME -PlotOnly -Strict
```

Redrawing replaces the old graphs in that folder.

## 5. Look at the results

Open the folder with all tests:

```powershell
explorer .\results
```

Open the graphs of one test:

```powershell
explorer .\results\FOLDER_NAME\figures\png
```

| File | Content |
|---|---|
| `figures/` | all graphs as `png`, `pdf` and interactive `html` |
| `figures/.../comparison` | overview: success rate, one row per error model |
| `figures/.../recovered` | overview: how much of the file was recovered |
| `figures/.../decoding_time` | overview: average decoding time |
| `figures/.../failure_reasons` | overview: how the runs ended (wrong, crashed, time limit, memory limit) |
| `..._low_errors` | the same graph, zoomed in on low error rates |
| `..._linear_time` | the same graph with a linear time axis, comparable to the error axes |
| `results.csv` | every single run, with its highest memory use (`Peak_memory_GB`) |
| `summary.csv` | one line per codec, error model and level |
| `failures.csv` | where and why each codec failed first, and how many runs failed or were stopped by a limit |
| `recovered.csv` | recovered share of the file for every run |
| `decoded/`, `encoded/` | the decoded files and the DNA |
| `log.txt` | the log |

## 6. Check the test scripts and the error module

Run this after you change `Source/simulate_errors_markov.py`, and not while a
test is running:

```powershell
.\start.ps1 -Check
```

`start.ps1` copies the three error modules from `Source` into the container at
every start, so your changes are always used.

## All options

| Option | Default | Meaning |
|---|---|---|
| `-File` | list to choose from | file in `Custom_Data` |
| `-Codecs` | all five | `SimpleCode,RepetitionCode,XORBasedCode,RaptorCode,DNA_Aeon` |
| `-Models` | first three | `original,ts_tv,markov,mesa,uniform` |
| `-Multipliers` | 0.01 to 2.5 | error levels for `original`, `ts_tv` and `uniform` |
| `-Years` | 1 to 25000 | storage times for `markov` and `mesa` |
| `-Runs` | 3 | rounds = runs per level for every codec |
| `-MaxHours` | 8 | no new run starts after this time |
| `-Seed` | 1 | same seed = same errors |
| `-Timeout` | 10 | minutes for encoding and for decoding, the same for all codecs |
| `-MaxMemoryGB` | 12 | a codec that uses more memory is stopped |
| `-AeonThreads` | 8 (its own setting) | sequences that DNA_Aeon decodes at the same time; fewer need less memory but more time |
| `-MesaMaxMinutes` | 3 | leave MESA out for codecs that need longer per run |
| `-NoMesa` | off | start no (more) MESA runs |
| `-Strict` | off | only identical files count as a success |

Put lists in quotes and separate them with commas.

`TIMEOUT` and `OUT_OF_MEMORY` mean that a codec was stopped by a limit of the
test. They do not show that it can't correct the errors.

## Reusing runs of earlier tests

This puts the finished runs of several tests into a new folder, without changing the old ones. DNA_Aeon runs that were stopped by a limit are left out.
The limits and the search for the drop of the success rate are set at the top of `merge_results.py`.

```powershell
python merge_results.py NEW_FOLDER OLD_FOLDER_1 OLD_FOLDER_2
```

Then start the missing runs. This also continues the test after a shutdown:

```powershell
.\start.ps1 -Resume NEW_FOLDER -MaxHours 1000
```
