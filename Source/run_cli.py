"""
Command-line entry point for running the UNACORM pipeline on one file without
the Streamlit frontend.

It runs the same steps as the Upload page: encode the file with each chosen
codec, optionally simulate DNA errors, decode it, and write the summary and
detailed benchmark tables as CSV files.

By default it also keeps the intermediate results of every codec run in
<out>/<file name>/<date_time>_<codec>_x<multiplier>/:
    encoded.fasta       DNA sequences right after encoding
    after_errors.fasta  the same sequences after error simulation
    decoded_<file>      the reconstructed file, saved even if it is wrong
    pipeline_log.txt    which steps succeeded or failed, and the result
and prints the first few sequences before and after errors side by side.

MESA storage simulation is not supported here, because it relies on a
Streamlit progress bar. Errors are simulated with simulate_errors.py instead.

Example (run from anywhere):
    python Source/run_cli.py path/to/file.txt --methods SimpleCode,DNA_Aeon \
        --multiplier 0.5 --out results
"""

import argparse
import difflib
import os
import sys
import time

# utilities.py uses paths relative to the Source/ directory (e.g. ../Data and
# Encodings/), so we have to run from there. Resolve user paths first.
_PATH_SOURCE_DIR = os.path.dirname(os.path.abspath(__file__))
_PATH_START_DIR = os.getcwd()


def _parse_args():
    parser = argparse.ArgumentParser(
        description="Run the UNACORM encode/decode pipeline on a file."
    )
    parser.add_argument("file", nargs="?", help="path to the input file")
    parser.add_argument(
        "--methods",
        default="all",
        help="comma-separated codec names, or 'all' (default: all)",
    )
    parser.add_argument(
        "--multiplier",
        type=float,
        default=0.0,
        help="error multiplier between 0.0 and 2.5; 0 skips error simulation"
        + " (default: 0.0)",
    )
    parser.add_argument(
        "--error-model",
        default="original",
        help="error simulation module: original (simulate_errors.py) or"
        + " ts_tv (simulate_errors_ts_tv.py, transitions twice as likely)"
        + " (default: original)",
    )
    parser.add_argument(
        "--out",
        default=".",
        help="directory for <file>_summary.csv and <file>_detail.csv"
        + " (default: current directory)",
    )
    parser.add_argument(
        "--show",
        type=int,
        default=3,
        help="number of sequences to print before/after errors per codec;"
        + " 0 prints none (default: 3)",
    )
    parser.add_argument(
        "--width",
        type=int,
        default=60,
        help="bases per printed line (default: 60)",
    )
    parser.add_argument(
        "--no-save-steps",
        action="store_true",
        help="don't save the intermediate results, only the CSV tables",
    )
    parser.add_argument(
        "--list-methods",
        action="store_true",
        help="print the available codec names and exit",
    )
    return parser.parse_args()


def _read_fasta(path_file):
    """Read the sequences of a FASTA file written by utilities._save_fasta."""
    if not os.path.exists(path_file):
        return []
    with open(path_file, encoding="utf-8") as fd_file:
        return [line.strip() for line in fd_file if not line.startswith(">")]


def _align(string_a, string_b):
    """
    Align two sequences so that insertions and deletions show up as gaps.
    Returns the two gapped strings and a marker line with ^ under changes.
    """
    list_a, list_b, list_mark = [], [], []
    matcher = difflib.SequenceMatcher(None, string_a, string_b, autojunk=False)
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        part_a, part_b = string_a[i1:i2], string_b[j1:j2]
        int_len = max(len(part_a), len(part_b))
        list_a.append(part_a.ljust(int_len, "-"))
        list_b.append(part_b.ljust(int_len, "-"))
        list_mark.append((" " if tag == "equal" else "^") * int_len)
    return "".join(list_a), "".join(list_b), "".join(list_mark)


def _print_sequences(list_encoded, list_after, int_show, int_width):
    """Print the first int_show sequences before and after errors."""
    if int_show <= 0 or not list_encoded:
        return
    int_changed = sum(
        1 for a, b in zip(list_encoded, list_after) if a != b
    ) + abs(len(list_encoded) - len(list_after))
    print(
        f"\nFirst {min(int_show, len(list_encoded))} of {len(list_encoded)}"
        + f" sequences ({int_changed} changed by errors):"
    )
    for int_i in range(min(int_show, len(list_encoded))):
        string_enc = list_encoded[int_i]
        string_err = list_after[int_i] if int_i < len(list_after) else ""
        string_a, string_b, string_mark = _align(string_enc, string_err)
        string_note = "" if string_enc != string_err else "   (no change)"
        print(f"\nseq {int_i + 1} ({len(string_enc)} nt){string_note}")
        for int_pos in range(0, len(string_a), int_width):
            print("  encoded : " + string_a[int_pos : int_pos + int_width])
            if string_enc != string_err:
                print("  errors  : " + string_b[int_pos : int_pos + int_width])
                string_m = string_mark[int_pos : int_pos + int_width]
                if string_m.strip():
                    print("            " + string_m.rstrip())


def main():
    args = _parse_args()

    if args.file is None and not args.list_methods:
        print("error: an input file is required", file=sys.stderr)
        return 2

    path_input_file = os.path.abspath(
        os.path.join(_PATH_START_DIR, args.file or "")
    )
    path_out_dir = os.path.abspath(os.path.join(_PATH_START_DIR, args.out))

    os.chdir(_PATH_SOURCE_DIR)
    sys.path.insert(0, _PATH_SOURCE_DIR)

    # Some codecs (e.g. DNA_Aeon) build paths like "../../" + path, so they
    # need the input path relative to Source/, as the Upload page passes it.
    if args.file is not None:
        path_input_file = os.path.relpath(path_input_file, _PATH_SOURCE_DIR)

    import numpy as np
    import pandas as pd
    import utilities as uti

    if args.list_methods:
        print("\n".join(sorted(uti.LIST_ENCODING_METHODS)))
        return 0

    if args.methods == "all":
        list_methods = list(uti.LIST_ENCODING_METHODS)
    else:
        list_methods = [m.strip() for m in args.methods.split(",") if m.strip()]
        list_unknown = [
            m for m in list_methods if m not in uti.LIST_ENCODING_METHODS
        ]
        if list_unknown:
            print(
                "Unknown method(s): "
                + ", ".join(list_unknown)
                + "\nAvailable: "
                + ", ".join(sorted(uti.LIST_ENCODING_METHODS)),
                file=sys.stderr,
            )
            return 2

    if args.error_model not in uti.DICT_ERROR_MODELS:
        print(
            "Unknown --error-model "
            + args.error_model
            + ". Available: "
            + ", ".join(uti.DICT_ERROR_MODELS),
            file=sys.stderr,
        )
        return 2

    float_low = uti.LIST_FLOAT_ERROR_MULTIPLIERS[0]
    float_high = uti.LIST_FLOAT_ERROR_MULTIPLIERS[-1]
    if not float_low <= args.multiplier <= float_high:
        print(
            f"--multiplier must be between {float_low} and {float_high}",
            file=sys.stderr,
        )
        return 2

    np_binary_encoding, int_original_size = uti.np_data_to_binary_array(
        path_input_file
    )
    string_file_name = os.path.basename(path_input_file)
    bool_simulate_errors = args.multiplier != 0.0

    list_results = []
    list_failed = []
    for string_method in list_methods:
        print(f"\n=== {string_method} ===", flush=True)

        path_steps_dir = None
        if not args.no_save_steps:
            path_steps_dir = os.path.join(
                path_out_dir,
                string_file_name,
                time.strftime("%Y-%m-%d_%H-%M-%S")
                + f"_{string_method}_x{args.multiplier}",
            )
            os.makedirs(path_steps_dir, exist_ok=True)

        (
            list_encoded_info,
            list_decoded_info,
            np_decoded_array,
            dict_error_results,
        ) = uti.tuple_pipeline(
            string_method,
            np_binary_encoding,
            path_input_file,
            string_file_name,
            int_original_size,
            bool_simulate_errors,
            False,
            None,
            args.multiplier,
            path_steps_dir,
            args.error_model,
        )

        if list_decoded_info[4] is None and list_decoded_info[5] is None:
            list_failed.append(string_method)

        bool_similar_files = np.array_equal(
            np_binary_encoding, np_decoded_array
        )

        if path_steps_dir is not None:
            with open(
                os.path.join(path_steps_dir, "pipeline_log.txt"),
                "a",
                encoding="utf-8",
            ) as fd_log:
                fd_log.write(
                    "Result: decoded file "
                    + ("MATCHES" if bool_similar_files else "DOES NOT match")
                    + " the original\n"
                )
            _print_sequences(
                _read_fasta(os.path.join(path_steps_dir, "encoded.fasta")),
                _read_fasta(os.path.join(path_steps_dir, "after_errors.fasta")),
                args.show,
                args.width,
            )
            print(
                "\nResult: "
                + ("matches" if bool_similar_files else "DOES NOT match")
                + " the original. Steps saved in "
                + path_steps_dir
            )
        list_extra = [
            bool_similar_files,
            args.multiplier,
            dict_error_results["Number_of_substitutions"],
            dict_error_results["Number_of_deletions"],
            dict_error_results["Number_of_insertions"],
            dict_error_results["Total_number_of_errors"],
            dict_error_results["Base_error_ratio"],
        ]
        list_results.append(list_encoded_info + list_extra)
        list_results.append(list_decoded_info + list_extra)

    df_detail = pd.DataFrame(
        list_results,
        columns=pd.Series([
            "Filename",
            "Method",
            "Transformation",
            "Type",
            "Size",
            "Cost",
            "Time",
            "OriFile_Size",
            "Similarity",
            "Error_Multiplier",
            "Number_of_substitutions",
            "Number_of_deletions",
            "Number_of_insertions",
            "Total_number_of_errors",
            "Base_error_ratio",
        ]),
    )
    df_summary = uti.df_generate_summary(df_detail)

    os.makedirs(path_out_dir, exist_ok=True)
    # Name the outputs after the input file so several runs don't overwrite
    # each other, e.g. "photo.jpg" -> "photo.jpg_summary.csv"
    path_summary = os.path.join(path_out_dir, string_file_name + "_summary.csv")
    path_detail = os.path.join(path_out_dir, string_file_name + "_detail.csv")
    df_summary.to_csv(path_summary, index=False)
    df_detail.to_csv(path_detail, index=False)

    print("\n=== Summary ===")
    with pd.option_context("display.width", 200, "display.max_columns", None):
        print(df_summary.to_string(index=False))
    if list_failed:
        print("\nCould not encode/decode with: " + ", ".join(list_failed))
    print(f"\nSaved {path_summary}\nSaved {path_detail}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
