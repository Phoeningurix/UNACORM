"""
Puts the finished runs of several tests into one new test folder, so that they
don't have to be repeated. The old folders are not changed. Start the missing
runs afterwards with: start.ps1 -Resume <new folder>

    python merge_results.py <new folder> <old folder> [<old folder> ...]

The first old folder is the main one: its settings are used. A run that exists
in several folders is taken from the first one that has it. DNA_Aeon runs that
were stopped by the time or memory limit are left out, so they are repeated with
the new limits. "Note" in results.csv says where each run comes from.
"""

import csv
import json
import os
import shutil
import sys

RESULTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
NEW_SETTINGS = {
    "runs": 3,
    "timeout": 30.0,  # minutes
    "max_memory_gb": 13.0,
    "aeon_threads": 6,
    "show_all_runs": True,  # graphs also use runs of incomplete rounds
    "search": ["DNA_Aeon"],  # look for the drop of the success rate at the end
    "search_steps": 3,
    "time_note": (
        "DNA_Aeon decoded 2 to 8 sequences at the same time, depending on the run,"
        " so its times are only roughly comparable."
    ),
}


def read(name):
    with open(os.path.join(RESULTS, name, "settings.json"), encoding="utf-8") as file:
        settings = json.load(file)
    with open(os.path.join(RESULTS, name, "results.csv"), encoding="utf-8", newline="") as file:
        reader = csv.DictReader(file)
        return settings, list(reader), reader.fieldnames


def main(new, *old):
    path = os.path.join(RESULTS, new)
    main_settings, _, columns = read(old[0])
    merged = {}
    for name in old:
        settings, rows, _ = read(name)
        for key in ("file", "seed"):  # other errors or another file don't fit together
            if settings[key] != main_settings[key]:
                sys.exit(f"{name} has another {key}")
        for row in rows:
            key = (row["Codec"], row["Model"], float(row["Level"]), int(row["Run"]))
            stopped = row["Status"] in ("TIMEOUT", "OUT_OF_MEMORY")
            if key in merged or row["Status"] in ("SKIPPED", "TEST_ERROR"):
                continue
            if row["Codec"] == "DNA_Aeon" and stopped:
                continue
            note = f"reused from {name}"
            if row["Codec"] == "DNA_Aeon":
                note += f", {settings.get('aeon_threads') or 8} sequences at the same time"
            merged[key] = (name, {**row, "Note": "; ".join(filter(None, [row["Note"], note]))})

    os.makedirs(path)  # fails if the folder exists already
    with open(os.path.join(path, "settings.json"), "w", encoding="utf-8") as file:
        json.dump({**main_settings, **NEW_SETTINGS}, file, indent=2)
    with open(os.path.join(path, "results.csv"), "w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, columns)
        writer.writeheader()
        writer.writerows(row for _, row in merged.values())
    shutil.copytree(os.path.join(RESULTS, old[0], "encoded"), os.path.join(path, "encoded"))

    copied = 0
    for (codec, model, level, run), (name, row) in merged.items():
        if row["Status"] not in ("OK", "WRONG_OUTPUT"):
            continue  # there is no decoded file
        unit = "y" if model in ("markov", "mesa") else "x"
        extension = os.path.splitext(main_settings["file"])[1]
        file = os.path.join(
            "decoded", codec, model, f"{level:g}{unit}_run{run}_{row['Status']}{extension}"
        )
        os.makedirs(os.path.dirname(os.path.join(path, file)), exist_ok=True)
        shutil.copyfile(os.path.join(RESULTS, name, file), os.path.join(path, file))
        copied += 1
    print(f"{len(merged)} runs and {copied} decoded files are in {new}")
    for name in old:
        print(f"  {sum(source == name for source, _ in merged.values()):4} from {name}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
