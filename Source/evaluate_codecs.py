"""
Command-line tool for evaluating how reliably the codecs recover a file as the
DNA error rate grows.

For every input file, chosen codec, error multiplier, and repetition it runs
the UNACORM pipeline (encode -> simulate errors -> decode) and checks whether
the decoded file is identical to the original. The results are written to
<out>/<label>/ (default label: the error model name) as they come in:
    detail.csv    one encoding and one decoding row per run (same columns as
                  the benchmark tables, plus Run, Label, and Status)
    summary.csv   success rate and mean base error per file, codec, and
                  multiplier
    figures/      success rate vs base error graphs, as interactive .html and
                  (with kaleido) .pdf:
                  success_vs_base_error_<codec>      one graph per codec
                  success_vs_base_error_all_codecs   one panel per codec
                  With several input files, each file is its own line.

Each run is stopped after --timeout seconds (default 120), because some
decoders never finish on corrupted data; such runs count as failed (TIMEOUT).
If a codec fails on a file even without errors (multiplier 0), its higher
error levels are skipped and counted as failed (SKIPPED); --no-skip turns this
off. The sweep can be interrupted with Ctrl+C. Running the same command again
skips the runs that are already in detail.csv and continues from there. Use
--plot-only to redraw the graphs from detail.csv without running any codec.

Errors are simulated with the module chosen by --error-model (MESA is not
supported here): original (simulate_errors.py) or ts_tv
(simulate_errors_ts_tv.py, transitions twice as likely as each transversion).
Results go to <out>/<error model>/ unless --label says otherwise. The base
error ratio on the x axis is the one the error simulator reports.
--error-model original,ts_tv runs both models one after the other and then
draws graphs with one line per error model (--compare original,ts_tv draws
them from saved results only) into <out>/compare_original_vs_ts_tv/figures/:
    compare_<codec>        one graph per codec
    compare_all_codecs     one panel per codec

Example (run from anywhere):
    python Source/evaluate_codecs.py path/to/file.jpg \
        --methods SimpleCode,DNA_Aeon,RaptorCode --runs 5 --out evaluation
"""

import argparse
import os
import sys
import time

# utilities.py uses paths relative to the Source/ directory (e.g. ../Data and
# Encodings/), so we have to run from there. Resolve user paths first.
_PATH_SOURCE_DIR = os.path.dirname(os.path.abspath(__file__))
_PATH_START_DIR = os.getcwd()

_LIST_DETAIL_COLUMNS = [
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
    "Run",
    "Label",
    "Status",
]
_LIST_ERROR_COLUMNS = [
    "Number_of_substitutions",
    "Number_of_deletions",
    "Number_of_insertions",
    "Total_number_of_errors",
    "Base_error_ratio",
]
# Status of one run
_STRING_OK = "OK"
_STRING_WRONG = "WRONG_OUTPUT"  # decoded, but differs from the original
_STRING_DECODE_FAILED = "DECODE_FAILED"
_STRING_ENCODE_FAILED = "ENCODE_FAILED"
_STRING_TIMEOUT = "TIMEOUT"  # killed after --timeout seconds
_STRING_SKIPPED = "SKIPPED"  # not run: the codec failed without any errors

# Same look as visualize.py (light theme)
_STRING_PLOTLY_THEME = "simple_white"
_INT_CHART_ROW_SIZE = 400
_INT_OVERVIEW_COLUMNS = 3  # codec panels per row in the overview graph
_FLOAT_LINE_OFFSET = 1.0  # vertical shift between overlapping lines, in %


def _parse_args():
    parser = argparse.ArgumentParser(
        description="Evaluate codec success rates over a range of DNA error"
        + " rates and draw the graphs."
    )
    parser.add_argument("files", nargs="*", help="paths to the input files")
    parser.add_argument(
        "--methods",
        default="all",
        help="comma-separated codec names, or 'all' (default: all). Also"
        + " limits the graphs to these codecs",
    )
    parser.add_argument(
        "--multipliers",
        default=None,
        help="comma-separated error multipliers between 0.0 and 2.5"
        + " (default: the benchmark values 0,0.1,0.5,1,1.5,2,2.5)",
    )
    parser.add_argument(
        "--runs",
        type=int,
        default=5,
        help="repetitions per file, codec, and multiplier (default: 5)",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=120,
        help="seconds after which one run is stopped and counted as failed"
        + " (TIMEOUT); some decoders loop forever on corrupted data."
        + " 0 = no limit (default: 120)",
    )
    parser.add_argument(
        "--no-skip",
        action="store_true",
        help="run every error level, even for codecs that already failed"
        + " without errors (by default those levels are skipped)",
    )
    parser.add_argument(
        "--out",
        default="evaluation",
        help="output directory; results go into <out>/<label>/"
        + " (default: ./evaluation)",
    )
    parser.add_argument(
        "--error-model",
        default="original",
        help="error simulation module: original (simulate_errors.py) or"
        + " ts_tv (simulate_errors_ts_tv.py, transitions twice as likely as"
        + " each transversion). Several, e.g. original,ts_tv, are run one"
        + " after the other and then compared (default: original)",
    )
    parser.add_argument(
        "--label",
        default=None,
        help="name of this evaluation; results go into <out>/<label>/"
        + " (default: the error model name)",
    )
    parser.add_argument(
        "--compare",
        default=None,
        help="comma-separated labels, e.g. original,ts_tv: don't run any"
        + " codec, draw graphs comparing the saved results of these labels"
        + " into <out>/compare_<label1>_vs_<label2>/",
    )
    parser.add_argument(
        "--formats",
        default="html,pdf",
        help="comma-separated graph formats: html, pdf, png, svg"
        + " (default: html,pdf; pdf/png/svg need kaleido)",
    )
    parser.add_argument(
        "--plot-only",
        action="store_true",
        help="don't run any codec, only redraw the graphs from detail.csv",
    )
    parser.add_argument(
        "--list-methods",
        action="store_true",
        help="print the available codec names and exit",
    )
    return parser.parse_args()


def _float_nominal_base_error(float_multiplier, string_error_model="original"):
    """
    Base error ratio the error model aims for at this multiplier. Used for
    runs where no errors could be simulated because encoding failed.
    """
    import importlib

    import utilities as uti

    sim = importlib.import_module(uti.DICT_ERROR_MODELS[string_error_model])

    return float_multiplier * (
        sim._FLOAT_DEFAULT_SUBSTITUTION_RATE
        + sim._FLOAT_DEFAULT_DELETION_RATE
        + sim._FLOAT_DEFAULT_INSERTION_RATE
    )


def _string_saved_error_model(path_result_dir):
    """
    Error model recorded for a result folder, or None if nothing is saved.
    Folders with results but without run_info.json were made before error
    models could be chosen, so they used the original one.
    """
    import json

    path_info = os.path.join(path_result_dir, "run_info.json")
    if os.path.exists(path_info):
        with open(path_info, encoding="utf-8") as fd_info:
            return json.load(fd_info).get("error_model", "original")
    if os.path.exists(os.path.join(path_result_dir, "detail.csv")):
        return "original"
    return None


def _save_error_model(path_result_dir, string_error_model):
    import json

    with open(
        os.path.join(path_result_dir, "run_info.json"), "w", encoding="utf-8"
    ) as fd_info:
        json.dump({"error_model": string_error_model}, fd_info, indent=2)


def _df_read_detail(path_detail):
    import pandas as pd

    if not os.path.exists(path_detail):
        return pd.DataFrame(columns=pd.Series(_LIST_DETAIL_COLUMNS))
    return pd.read_csv(path_detail)


def _set_done_runs(df_detail, string_label):
    """Return the set of (file, type, method, multiplier, run) already done."""
    df_tmp = df_detail[df_detail["Label"].astype(str) == string_label]
    return {
        (
            str(row.Filename),
            str(row.Type),
            str(row.Method),
            round(float(row.Error_Multiplier), 6),
            int(row.Run),
        )
        for row in df_tmp.itertuples(index=False)
    }


def _append_rows(path_detail, list_rows):
    import pandas as pd

    df_rows = pd.DataFrame(list_rows, columns=pd.Series(_LIST_DETAIL_COLUMNS))
    df_rows.to_csv(
        path_detail,
        mode="a",
        header=not os.path.exists(path_detail),
        index=False,
    )


def _run_worker(mp_queue, tuple_args):
    """
    Process target: run the pipeline once in its own process group, so that
    the parent can kill it together with the codec subprocesses it starts.
    """
    if hasattr(os, "setpgrp"):
        os.setpgrp()
    import utilities as uti

    mp_queue.put(_list_run_rows(uti, *tuple_args))


def _kill_worker(mp_process):
    import signal

    if mp_process.is_alive():
        try:
            if hasattr(os, "killpg"):
                os.killpg(mp_process.pid, signal.SIGKILL)
            else:
                mp_process.kill()
        except ProcessLookupError:
            pass
    mp_process.join()


def _tuple_run_with_timeout(tuple_args, int_timeout):
    """
    Run _list_run_rows in a worker process. If it takes longer than
    int_timeout seconds (0 = no limit), kill it and report a TIMEOUT run.
    """
    import multiprocessing
    import queue

    mp_queue = multiprocessing.Queue()
    mp_process = multiprocessing.Process(
        target=_run_worker, args=(mp_queue, tuple_args)
    )
    mp_process.start()
    try:
        return mp_queue.get(timeout=int_timeout or None)
    except queue.Empty:
        pass
    finally:
        # Also on Ctrl+C, which only reaches the parent's process group
        _kill_worker(mp_process)

    # Timed out: we don't know how far it got, so leave sizes and errors empty
    string_method, _, _, string_name, _, float_mult, _ = tuple_args
    string_base, string_ext = os.path.splitext(string_name)
    list_rows = [
        [string_base, string_method, string_transformation, string_ext]
        + [None] * 4
        + [False, float_mult]
        + [None] * len(_LIST_ERROR_COLUMNS)
        for string_transformation in ("Encoding", "Decoding")
    ]
    return list_rows, _STRING_TIMEOUT


def _list_run_rows(
    uti,
    string_method,
    np_bits,
    path_file,
    string_name,
    int_size,
    float_mult,
    string_error_model,
):
    """
    Run the pipeline once and return its two detail rows and its status.
    """
    import numpy as np

    (
        list_encoded_info,
        list_decoded_info,
        np_decoded_array,
        dict_error_results,
    ) = uti.tuple_pipeline(
        string_method,
        np_bits,
        path_file,
        string_name,
        int_size,
        float_mult != 0.0,
        False,
        None,
        float_mult,
        None,
        string_error_model,
    )

    # tuple_pipeline returns the same list object for both rows when encoding
    # fails, so copy them and set the transformation explicitly
    list_encoded_info = list(list_encoded_info)
    list_decoded_info = list(list_decoded_info)
    list_encoded_info[2] = "Encoding"
    list_decoded_info[2] = "Decoding"

    bool_similar = bool(np.array_equal(np_bits, np_decoded_array))
    if list_encoded_info[4] is None:
        string_status = _STRING_ENCODE_FAILED
    elif list_decoded_info[4] is None:
        string_status = _STRING_DECODE_FAILED
    elif bool_similar:
        string_status = _STRING_OK
    else:
        string_status = _STRING_WRONG

    if string_status == _STRING_ENCODE_FAILED:
        # No sequences, so no errors were simulated
        list_errors = [None] * len(_LIST_ERROR_COLUMNS)
    else:
        list_errors = [dict_error_results[c] for c in _LIST_ERROR_COLUMNS]

    list_extra = [bool_similar, float_mult] + list_errors
    return [
        list_encoded_info + list_extra,
        list_decoded_info + list_extra,
    ], string_status


def _dict_zero_statuses(df_detail, string_label):
    """Statuses of the saved runs at multiplier 0, per file and codec."""
    dict_statuses = {}
    df_tmp = df_detail[
        (df_detail["Label"].astype(str) == string_label)
        & (df_detail["Transformation"] == "Decoding")
        & (df_detail["Error_Multiplier"].astype(float).round(6) == 0)
    ]
    for row in df_tmp.itertuples(index=False):
        dict_statuses.setdefault(
            (str(row.Filename), str(row.Type), str(row.Method)), []
        ).append(str(row.Status))
    return dict_statuses


def _bool_failed_without_errors(list_zero_statuses, int_runs):
    """
    True if the codec cannot handle the file even without errors: one
    error-free run timed out (the others would too, each taking the full
    timeout), or all error-free runs are done and none succeeded.
    """
    if _STRING_TIMEOUT in list_zero_statuses:
        return True
    return len(list_zero_statuses) >= int_runs and (
        _STRING_OK not in list_zero_statuses
    )


def _run_sweep(
    uti,
    list_files,
    list_methods,
    list_multipliers,
    int_runs,
    string_label,
    path_detail,
    int_timeout,
    bool_skip,
    string_error_model,
):
    """
    Run every missing combination and append the results to detail.csv.

    If bool_skip is True, a codec is not run at higher error levels for a file
    once it failed there without any errors (multiplier 0): when one run at
    multiplier 0 timed out, or when no run at multiplier 0 succeeded. Those
    runs are written as SKIPPED, which counts as failed.
    """
    df_existing = _df_read_detail(path_detail)
    set_done = _set_done_runs(df_existing, string_label)
    list_multipliers = sorted(list_multipliers)  # error-free runs come first
    dict_zero_statuses = _dict_zero_statuses(df_existing, string_label)

    list_todo = []
    for path_file in list_files:
        string_name = os.path.basename(path_file)
        string_base, string_ext = os.path.splitext(string_name)
        for string_method in list_methods:
            for float_mult in list_multipliers:
                for int_run in range(int_runs):
                    tuple_key = (
                        string_base,
                        string_ext,
                        string_method,
                        round(float_mult, 6),
                        int_run,
                    )
                    if tuple_key not in set_done:
                        list_todo.append(
                            (path_file, string_method, float_mult, int_run)
                        )

    int_total = len(list_todo)
    int_skipped = (
        len(list_files) * len(list_methods) * len(list_multipliers) * int_runs
        - int_total
    )
    print(
        f"{int_total} runs to do"
        + (f" ({int_skipped} already in {path_detail})" if int_skipped else "")
        + f"\nResults go to {os.path.dirname(path_detail)}: detail.csv is"
        + " updated after every run; summary.csv and figures/ are written"
        + " when all runs are done (or after Ctrl+C)",
        flush=True,
    )

    dict_bits = {}
    for int_i, (path_file, string_method, float_mult, int_run) in enumerate(
        list_todo, start=1
    ):
        string_name = os.path.basename(path_file)
        string_base, string_ext = os.path.splitext(string_name)
        tuple_codec = (string_base, string_ext, string_method)
        list_zero = dict_zero_statuses.setdefault(tuple_codec, [])

        if bool_skip and _bool_failed_without_errors(list_zero, int_runs):
            list_rows = [
                [string_base, string_method, string_transformation, string_ext]
                + [None] * 4
                + [False, float_mult]
                + [None] * len(_LIST_ERROR_COLUMNS)
                + [int_run, string_label, _STRING_SKIPPED]
                for string_transformation in ("Encoding", "Decoding")
            ]
            _append_rows(path_detail, list_rows)
            print(
                f"[{int_i}/{int_total}] {string_name} {string_method}"
                + f" x{float_mult} run {int_run + 1}/{int_runs} -> SKIPPED"
                + " (failed without errors)",
                flush=True,
            )
            continue

        if path_file not in dict_bits:
            dict_bits[path_file] = uti.np_data_to_binary_array(path_file)
        np_bits, int_size = dict_bits[path_file]

        print(
            f"\n[{int_i}/{int_total}] {string_name} {string_method}"
            + f" x{float_mult} run {int_run + 1}/{int_runs}",
            flush=True,
        )
        float_start = time.time()
        list_rows, string_status = _tuple_run_with_timeout(
            (
                string_method,
                np_bits,
                path_file,
                string_name,
                int_size,
                float_mult,
                string_error_model,
            ),
            int_timeout,
        )
        for list_row in list_rows:
            list_row += [int_run, string_label, string_status]
        _append_rows(path_detail, list_rows)
        if round(float_mult, 6) == 0:
            list_zero.append(string_status)
        print(
            f"[{int_i}/{int_total}] -> {string_status}"
            + f" ({time.time() - float_start:.1f} s)",
            flush=True,
        )


def df_summarize(df_detail, dict_label_models=None):
    """
    Summarize detail rows to one row per label, file, codec, and multiplier
    with the success rate and the mean base error ratio. dict_label_models
    maps labels to their error model (default: original).
    """
    dict_label_models = dict_label_models or {}
    import pandas as pd

    df_runs = df_detail[df_detail["Transformation"] == "Decoding"].copy()
    df_runs["File"] = df_runs["Filename"].astype(str) + df_runs["Type"].astype(
        str
    )
    df_runs["Similarity"] = df_runs["Similarity"].astype(str) == "True"

    list_rows = []
    for (string_label, string_file, string_method, float_mult), df_g in (
        df_runs.groupby(["Label", "File", "Method", "Error_Multiplier"])
    ):
        int_runs = len(df_g)
        int_successes = int(df_g["Similarity"].sum())
        series_base_error = pd.to_numeric(
            df_g["Base_error_ratio"], errors="coerce"
        ).dropna()
        if len(series_base_error) > 0:
            float_base_error = float(series_base_error.mean())
        else:
            float_base_error = _float_nominal_base_error(
                float(float_mult),
                dict_label_models.get(string_label, "original"),
            )
        list_rows.append([
            string_label,
            string_file,
            string_method,
            float(float_mult),
            float_base_error,
            int_runs,
            int_successes,
            100.0 * int_successes / int_runs,
            int((df_g["Status"] == _STRING_ENCODE_FAILED).sum()),
            int((df_g["Status"] == _STRING_DECODE_FAILED).sum()),
            int((df_g["Status"] == _STRING_WRONG).sum()),
            int((df_g["Status"] == _STRING_TIMEOUT).sum()),
            int((df_g["Status"] == _STRING_SKIPPED).sum()),
        ])

    return pd.DataFrame(
        list_rows,
        columns=pd.Series([
            "Label",
            "File",
            "Method",
            "Error_Multiplier",
            "Base_error_ratio",
            "Runs",
            "Successes",
            "Success Rate (%)",
            "Encode_failures",
            "Decode_failures",
            "Wrong_outputs",
            "Timeouts",
            "Skipped",
        ]),
    ).sort_values(["Label", "File", "Method", "Error_Multiplier"])


def _df_plot_data(df_summary, string_group):
    """
    Copy of the summary for plotting: hover text with the exact result, and
    each line of string_group shifted up or down by a small fixed amount, so
    lines sharing a value (0 % or 100 %) don't hide each other.
    """
    df_plot = df_summary.copy()
    list_groups = sorted(df_plot[string_group].unique())
    dict_offsets = {
        g: (i - (len(list_groups) - 1) / 2) * _FLOAT_LINE_OFFSET
        for i, g in enumerate(list_groups)
    }
    df_plot["Success Rate (%)"] = df_plot["Success Rate (%)"] + df_plot[
        string_group
    ].map(dict_offsets)
    df_plot["Success"] = (
        df_summary["Successes"].astype(str)
        + "/"
        + df_summary["Runs"].astype(str)
        + " runs ("
        + df_summary["Success Rate (%)"].map("{:.1f} %".format)
        + ")"
        + df_summary["Skipped"].map(
            lambda n: ", skipped: failed without errors" if n else ""
        )
    )
    float_margin = 5 + _FLOAT_LINE_OFFSET * len(list_groups) / 2
    return df_plot, float_margin


def _chart_success_vs_base_error(df_plot, float_margin, dict_kwargs):
    """Line chart of success rate over base error, styled like visualize.py"""
    import plotly.express as px

    dict_kwargs = dict(dict_kwargs)
    dict_labels = {"Base_error_ratio": "Base error ratio"}
    dict_labels.update(dict_kwargs.pop("labels", {}))
    chart = px.line(
        df_plot,
        x="Base_error_ratio",
        y="Success Rate (%)",
        markers=True,
        hover_data={
            "Success Rate (%)": False,
            "Success": True,
            "File": True,
            "Error_Multiplier": True,
            "Base_error_ratio": ":.4f",
        },
        labels=dict_labels,
        color_discrete_sequence=px.colors.qualitative.Set2,
        template=_STRING_PLOTLY_THEME,
        **dict_kwargs,
    )
    chart.update_xaxes(showticklabels=True, showgrid=True, nticks=8)
    chart.update_yaxes(
        showgrid=True,
        range=[-float_margin, 100 + float_margin],
        tickvals=[0, 20, 40, 60, 80, 100],
        zeroline=False,
    )
    chart.update_traces(line={"dash": "dash"}, marker={"size": 8})
    return chart


def dict_build_figures(df_summary):
    """
    Build the success rate vs base error graphs from the summary:
    one graph per codec, and one overview with a panel per codec. With several
    input files, each file is its own line.

    Returns:
        dict: {file name stem: (figure, size dict for image export)}
    """
    list_files = sorted(df_summary["File"].unique())
    list_methods = sorted(df_summary["Method"].unique())
    bool_one_file = len(list_files) == 1
    string_files = ", ".join(list_files)
    dict_figures = {}

    # One graph per codec
    for string_method in list_methods:
        df_plot, float_margin = _df_plot_data(
            df_summary[df_summary["Method"] == string_method], "File"
        )
        chart = _chart_success_vs_base_error(
            df_plot,
            float_margin,
            {
                "color": "File",
                "category_orders": {"File": list_files},
                "title": string_method
                + (" \u2013 " + string_files if bool_one_file else ""),
                "height": _INT_CHART_ROW_SIZE,
            },
        )
        chart.update_layout(showlegend=not bool_one_file)
        dict_figures["success_vs_base_error_" + string_method] = (
            chart,
            {"width": 800, "height": _INT_CHART_ROW_SIZE, "scale": 2},
        )

    # Overview: one panel per codec, side by side
    int_rows = (len(list_methods) - 1) // _INT_OVERVIEW_COLUMNS + 1
    int_height = 320 * int_rows + 120
    df_plot, float_margin = _df_plot_data(df_summary, "File")
    chart = _chart_success_vs_base_error(
        df_plot,
        float_margin,
        {
            "color": "File",
            "facet_col": "Method",
            "facet_col_wrap": _INT_OVERVIEW_COLUMNS,
            "facet_row_spacing": min(0.12, 0.6 / int_rows),
            "category_orders": {"File": list_files, "Method": list_methods},
            "title": "Success rate vs base error per codec"
            + (" \u2013 " + string_files if bool_one_file else ""),
            "height": int_height,
        },
    )
    chart.for_each_annotation(lambda a: a.update(text=a.text.split("=", 1)[-1]))
    chart.update_layout(showlegend=not bool_one_file)
    dict_figures["success_vs_base_error_all_codecs"] = (
        chart,
        {"width": 1100, "height": int_height, "scale": 2},
    )

    return dict_figures


def dict_build_compare_figures(df_summary):
    """
    Build graphs comparing several labels (error models): one graph per codec
    with one line per label and one panel per file, and one overview with a
    panel per codec. With several files, the files differ by marker symbol in
    the overview.

    Returns:
        dict: {file name stem: (figure, size dict for image export)}
    """
    list_labels = list(dict.fromkeys(df_summary["Label"]))
    list_files = sorted(df_summary["File"].unique())
    list_methods = sorted(df_summary["Method"].unique())
    bool_one_file = len(list_files) == 1
    string_title = " vs ".join(list_labels)
    dict_orders = {
        "Label": list_labels,
        "File": list_files,
        "Method": list_methods,
    }
    dict_figures = {}

    # One graph per codec, one panel per file
    int_file_rows = (len(list_files) - 1) // _INT_OVERVIEW_COLUMNS + 1
    int_height = _INT_CHART_ROW_SIZE * int_file_rows
    for string_method in list_methods:
        df_plot, float_margin = _df_plot_data(
            df_summary[df_summary["Method"] == string_method], "Label"
        )
        dict_kwargs = {
            "color": "Label",
            "category_orders": dict_orders,
            "title": string_method + ": " + string_title,
            "height": int_height,
            "labels": {"Label": "Error model"},
        }
        if not bool_one_file:
            dict_kwargs.update({
                "facet_col": "File",
                "facet_col_wrap": _INT_OVERVIEW_COLUMNS,
                "facet_row_spacing": min(0.12, 0.6 / int_file_rows),
            })
        else:
            dict_kwargs["title"] += " \u2013 " + list_files[0]
        chart = _chart_success_vs_base_error(df_plot, float_margin, dict_kwargs)
        chart.for_each_annotation(
            lambda a: a.update(text=a.text.split("=", 1)[-1])
        )
        dict_figures["compare_" + string_method] = (
            chart,
            {
                "width": 800 if bool_one_file else 1100,
                "height": int_height,
                "scale": 2,
            },
        )

    # Overview: one panel per codec
    int_rows = (len(list_methods) - 1) // _INT_OVERVIEW_COLUMNS + 1
    int_height = 320 * int_rows + 120
    df_plot, float_margin = _df_plot_data(df_summary, "Label")
    dict_kwargs = {
        "color": "Label",
        "facet_col": "Method",
        "facet_col_wrap": _INT_OVERVIEW_COLUMNS,
        "facet_row_spacing": min(0.12, 0.6 / int_rows),
        "category_orders": dict_orders,
        "title": "Success rate vs base error per codec: " + string_title,
        "height": int_height,
        "labels": {"Label": "Error model"},
    }
    if bool_one_file:
        dict_kwargs["title"] += " \u2013 " + list_files[0]
    else:
        dict_kwargs["symbol"] = "File"
    chart = _chart_success_vs_base_error(df_plot, float_margin, dict_kwargs)
    chart.for_each_annotation(lambda a: a.update(text=a.text.split("=", 1)[-1]))
    dict_figures["compare_all_codecs"] = (
        chart,
        {"width": 1100, "height": int_height, "scale": 2},
    )

    return dict_figures


def _remove_old_figures(path_fig_dir):
    """Delete graphs from earlier runs, so figures/ only holds current ones."""
    if not os.path.isdir(path_fig_dir):
        return
    for string_name in os.listdir(path_fig_dir):
        string_stem, string_ext = os.path.splitext(string_name)
        if string_stem.startswith(
            ("success_vs_base_error", "success_rate_", "compare_")
        ) and (
            string_ext in (".html", ".pdf", ".png", ".svg")
        ):
            os.remove(os.path.join(path_fig_dir, string_name))


def _save_figures(dict_figures, path_fig_dir, list_formats):
    """Write each figure in each format. Skips images if kaleido fails."""
    _remove_old_figures(path_fig_dir)
    os.makedirs(path_fig_dir, exist_ok=True)
    bool_images_ok = True
    list_saved = []
    for string_name, (chart, dict_size) in dict_figures.items():
        for string_format in list_formats:
            path_figure = os.path.join(
                path_fig_dir, string_name + "." + string_format
            )
            if string_format == "html":
                chart.write_html(path_figure, include_plotlyjs="cdn")
                list_saved.append(path_figure)
                continue
            if not bool_images_ok:
                continue
            try:
                chart.write_image(path_figure, **dict_size)
                list_saved.append(path_figure)
            except Exception as exc:  # kaleido or Chrome missing
                bool_images_ok = False
                print(
                    f"\nWarning: could not write {string_format} images"
                    + f" ({type(exc).__name__}: {exc})."
                    + "\nInstall kaleido and Chrome with"
                    + " 'pip install kaleido && plotly_get_chrome -y'."
                    + " Only HTML graphs are written.",
                    file=sys.stderr,
                )
    return list_saved


def _print_table(df_summary, list_index):
    """Print the success rates as a table: rows list_index, columns levels."""
    import pandas as pd

    df_table = df_summary.pivot_table(
        index=list_index,
        columns="Error_Multiplier",
        values="Success Rate (%)",
    )
    df_table.columns = [
        f"x{m} ({b:.2%})"
        for m, b in zip(
            df_table.columns,
            df_summary.groupby("Error_Multiplier")["Base_error_ratio"].mean(),
        )
    ]
    with pd.option_context("display.width", 200, "display.max_columns", None):
        print(df_table.round(1).to_string())


def _int_compare(list_labels, path_out_dir, list_methods, list_formats):
    """Draw graphs comparing the saved results of several labels."""
    import pandas as pd

    if len(list_labels) < 2:
        print("Comparing needs at least two labels", file=sys.stderr)
        return 2

    list_details = []
    dict_label_models = {}
    for string_label in list_labels:
        path_label_dir = os.path.join(path_out_dir, string_label)
        path_detail = os.path.join(path_label_dir, "detail.csv")
        if not os.path.exists(path_detail):
            print(
                f"No results for '{string_label}': {path_detail} is missing",
                file=sys.stderr,
            )
            return 1
        dict_label_models[string_label] = _string_saved_error_model(
            path_label_dir
        )
        df_detail = _df_read_detail(path_detail)
        list_details.append(
            df_detail[
                (df_detail["Label"].astype(str) == string_label)
                & (df_detail["Method"].isin(list_methods))
            ]
        )
    df_detail = pd.concat(list_details, ignore_index=True)
    if df_detail.empty:
        print("No results for the chosen codecs", file=sys.stderr)
        return 1

    df_summary = df_summarize(df_detail, dict_label_models)
    path_compare_dir = os.path.join(
        path_out_dir, "compare_" + "_vs_".join(list_labels)
    )
    os.makedirs(path_compare_dir, exist_ok=True)
    path_summary = os.path.join(path_compare_dir, "summary.csv")
    df_summary.to_csv(path_summary, index=False)
    list_saved = _save_figures(
        dict_build_compare_figures(df_summary),
        os.path.join(path_compare_dir, "figures"),
        list_formats,
    )

    print("\n=== Success rate (%) per codec, error model, and base error ===")
    _print_table(df_summary, ["File", "Method", "Label"])
    print(
        "\nError models: "
        + ", ".join(f"{k} = {v}" for k, v in dict_label_models.items())
    )
    print(f"Saved {path_summary}")
    print(
        f"Saved {len(list_saved)} graph files in "
        + os.path.join(path_compare_dir, "figures")
    )
    return 0


def _tuple_evaluate_model(
    uti,
    args,
    string_error_model,
    string_label,
    path_out_dir,
    list_files,
    list_methods,
    list_multipliers,
    list_formats,
):
    """
    Run the sweep for one error model (unless --plot-only) into
    <out>/<label>/ and draw its graphs.

    Returns:
        tuple: (exit code, True if the sweep was stopped with Ctrl+C)
    """
    path_result_dir = os.path.join(path_out_dir, string_label)
    path_detail = os.path.join(path_result_dir, "detail.csv")
    path_summary = os.path.join(path_result_dir, "summary.csv")
    bool_interrupted = False

    string_saved_model = _string_saved_error_model(path_result_dir)
    if not args.plot_only:
        if string_saved_model not in (None, string_error_model):
            print(
                f"{path_result_dir} holds results of the error model"
                + f" '{string_saved_model}', not '{string_error_model}'."
                + " Use another --label (or leave it out) to keep them apart.",
                file=sys.stderr,
            )
            return 2, False

        os.makedirs(path_result_dir, exist_ok=True)
        _save_error_model(path_result_dir, string_error_model)
        print(f"Error model: {string_error_model}", flush=True)
        try:
            _run_sweep(
                uti,
                list_files,
                list_methods,
                list_multipliers,
                args.runs,
                string_label,
                path_detail,
                args.timeout,
                not args.no_skip,
                string_error_model,
            )
        except KeyboardInterrupt:
            bool_interrupted = True
            print(
                "\nStopped. Finished runs are saved; run the same command"
                + " again to continue. Drawing graphs from what is done.",
                file=sys.stderr,
            )

    df_detail = _df_read_detail(path_detail)
    df_detail = df_detail[df_detail["Label"].astype(str) == string_label]
    # Only show the chosen codecs, even if detail.csv holds more
    df_detail = df_detail[df_detail["Method"].isin(list_methods)]
    if df_detail.empty:
        print(f"No results in {path_detail}", file=sys.stderr)
        return 1, bool_interrupted

    df_summary = df_summarize(
        df_detail, {string_label: string_saved_model or string_error_model}
    )
    df_summary.to_csv(path_summary, index=False)

    list_saved = _save_figures(
        dict_build_figures(df_summary),
        os.path.join(path_result_dir, "figures"),
        list_formats,
    )

    print(
        f"\n=== Success rate (%) per codec and base error"
        + f" ({string_error_model}) ==="
    )
    _print_table(df_summary, ["File", "Method"])

    print(f"\nSaved {path_detail}\nSaved {path_summary}")
    print(
        f"Saved {len(list_saved)} graph files in "
        + os.path.join(path_result_dir, "figures")
    )
    return 0, bool_interrupted


def main():
    args = _parse_args()
    # Several error models (e.g. original,ts_tv) are run one after the other
    list_models = list(
        dict.fromkeys(
            m.strip() for m in args.error_model.split(",") if m.strip()
        )
    )

    if not args.files and not (
        args.list_methods or args.plot_only or args.compare
    ):
        print("error: at least one input file is required", file=sys.stderr)
        return 2
    if args.runs < 1:
        print("--runs must be at least 1", file=sys.stderr)
        return 2
    if not list_models:
        print("--error-model must name at least one model", file=sys.stderr)
        return 2
    if args.label and len(list_models) > 1:
        print(
            "--label works with one error model only. With several, each"
            + " model's results go to <out>/<model name>/",
            file=sys.stderr,
        )
        return 2

    list_files = [
        os.path.abspath(os.path.join(_PATH_START_DIR, f)) for f in args.files
    ]
    list_missing = [f for f in list_files if not os.path.isfile(f)]
    if list_missing:
        print("File(s) not found: " + ", ".join(list_missing), file=sys.stderr)
        return 2
    path_out_dir = os.path.abspath(os.path.join(_PATH_START_DIR, args.out))

    os.chdir(_PATH_SOURCE_DIR)
    sys.path.insert(0, _PATH_SOURCE_DIR)
    # Some codecs (e.g. DNA_Aeon) build paths like "../../" + path, so they
    # need the input path relative to Source/, as the Upload page passes it.
    list_files = [os.path.relpath(f, _PATH_SOURCE_DIR) for f in list_files]

    import utilities as uti

    if args.list_methods:
        print("\n".join(sorted(uti.LIST_ENCODING_METHODS)))
        return 0

    list_formats = [
        f.strip().lower() for f in args.formats.split(",") if f.strip()
    ]
    list_bad_formats = [
        f for f in list_formats if f not in ("html", "pdf", "png", "svg")
    ]
    if list_bad_formats:
        print(
            "Unknown format(s): " + ", ".join(list_bad_formats),
            file=sys.stderr,
        )
        return 2

    list_unknown_models = [
        m for m in list_models if m not in uti.DICT_ERROR_MODELS
    ]
    if list_unknown_models:
        print(
            "Unknown --error-model "
            + ", ".join(list_unknown_models)
            + ". Available: "
            + ", ".join(uti.DICT_ERROR_MODELS),
            file=sys.stderr,
        )
        return 2

    if args.methods == "all":
        list_methods = sorted(uti.LIST_ENCODING_METHODS)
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

    if args.compare:
        return _int_compare(
            [c.strip() for c in args.compare.split(",") if c.strip()],
            path_out_dir,
            list_methods,
            list_formats,
        )

    list_multipliers = None
    if not args.plot_only:
        if args.multipliers is None:
            list_multipliers = list(uti.LIST_FLOAT_ERROR_MULTIPLIERS)
        else:
            try:
                list_multipliers = [
                    float(m) for m in args.multipliers.split(",") if m.strip()
                ]
            except ValueError:
                print(
                    "--multipliers must be numbers separated by commas",
                    file=sys.stderr,
                )
                return 2
        float_low = uti.LIST_FLOAT_ERROR_MULTIPLIERS[0]
        float_high = uti.LIST_FLOAT_ERROR_MULTIPLIERS[-1]
        if not list_multipliers or not all(
            float_low <= m <= float_high for m in list_multipliers
        ):
            print(
                f"--multipliers must be between {float_low} and {float_high}",
                file=sys.stderr,
            )
            return 2

    int_exit = 0
    bool_interrupted = False
    for int_i, string_error_model in enumerate(list_models, start=1):
        if len(list_models) > 1:
            print(
                f"\n##### Error model {int_i}/{len(list_models)}:"
                + f" {string_error_model} #####",
                flush=True,
            )
        int_code, bool_interrupted = _tuple_evaluate_model(
            uti,
            args,
            string_error_model,
            args.label or string_error_model,
            path_out_dir,
            list_files,
            list_methods,
            list_multipliers,
            list_formats,
        )
        int_exit = max(int_exit, int_code)
        if bool_interrupted:
            break

    if len(list_models) > 1:
        list_with_results = [
            m
            for m in list_models
            if os.path.exists(os.path.join(path_out_dir, m, "detail.csv"))
        ]
        if len(list_with_results) >= 2:
            print("\n##### Comparing " + " vs ".join(list_with_results) + " #####")
            int_exit = max(
                int_exit,
                _int_compare(
                    list_with_results, path_out_dir, list_methods, list_formats
                ),
            )
        else:
            print(
                "Not enough results to compare the error models yet",
                file=sys.stderr,
            )
    return int_exit


if __name__ == "__main__":
    sys.exit(main())
