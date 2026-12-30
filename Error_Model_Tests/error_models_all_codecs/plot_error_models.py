"""
One graph per error model (original, 2:1, Markov), each with all codecs except
RepetitionCode. Storage time is linear. Only reads the saved results of the
complete test; writes only into the folder of this script.

docker exec unacorm-local /opt/conda/envs/unacorm_env/bin/python /app/Error_Model_Tests/error_models_all_codecs/plot_error_models.py
"""
import collections
import csv
import os
import sys

import plotly.graph_objects as go
from plotly.subplots import make_subplots

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.dont_write_bytecode = True
import run_overnight as ro  # noqa: E402  (colours, titles and the axis range)

RESULTS = os.path.join(ro.PATH_TEST_DATA, "results")  # the published results
CODECS = ["SimpleCode", "XORBasedCode", "RaptorCode", "DNA_Aeon"]
SHIFT = 1.2  # lines with equal values are drawn this far apart (in %)
RETURNED_A_FILE = ("OK", "WRONG_OUTPUT")
KINDS = {"recovered": "File recovered (%)", "success": "Success rate (%)"}


def load():
    """Average of all runs per codec, error model and level"""
    groups = collections.defaultdict(list)
    with open(os.path.join(RESULTS, "recovered.csv"), encoding="utf-8") as file:
        for row in csv.DictReader(file):
            # runs without errors are level 0 of every error model
            for model in ro.MODELS if row["Model"] == "none" else [row["Model"]]:
                groups[row["Codec"], model, float(row["Level"])].append(row)
    points = []
    for (codec, model, level), rows in sorted(groups.items()):
        n = len(rows)
        points.append({
            "Codec": codec, "Model": model, "Level": level, "Runs": n,
            "Base_error_ratio": sum(float(r["Base_error_ratio"] or 0) for r in rows) / n,
            "recovered": sum(float(r["Recovered_percent"] or 0) for r in rows) / n,
            "success": 100 * sum(r["Status"] == "OK" for r in rows) / n,
            "No_file": not any(r["Status"] in RETURNED_A_FILE for r in rows),
        })  # fmt: skip
    return points


def check(points):
    """The success rates must match the table of the complete test"""
    with open(os.path.join(RESULTS, "summary.csv"), encoding="utf-8") as file:
        table = {(r["Codec"], r["Model"], float(r["Level"])): r for r in csv.DictReader(file)}
    assert len(table) == len(points), (len(table), len(points))
    for p in points:
        row = table[p["Codec"], p["Model"], p["Level"]]
        assert int(row["Runs"]) == p["Runs"], p
        assert abs(float(row["Success_rate"]) - p["success"]) < 0.01, (p, row)


def draw(points, kind, shown_max):
    largest = shown_max or max(p["Base_error_ratio"] for p in points)
    years = ro.years_at(points, shown_max) if shown_max else max(ro.YEARS)
    figure = make_subplots(
        rows=1, cols=3, shared_yaxes=True, horizontal_spacing=0.03,
        subplot_titles=[f"<b>{ro.ROW_TITLES[m]}</b>" for m in ro.MODELS],
    )  # fmt: skip
    for col, model in enumerate(ro.MODELS, 1):
        time_axis = model == "markov"
        for i, codec in enumerate(CODECS):
            line = [p for p in points if p["Codec"] == codec and p["Model"] == model]
            figure.add_trace(go.Scatter(
                x=[p["Level"] if time_axis else p["Base_error_ratio"] for p in line],
                y=[p[kind] + (i - (len(CODECS) - 1) / 2) * SHIFT for p in line],
                name=codec, legendgroup=codec, showlegend=col == 1, mode="lines+markers",
                line={"color": ro.WEBSITE_COLORS[codec], "width": 2, "dash": "dash"},
                marker={"size": 8, "color": ro.WEBSITE_COLORS[codec],
                        "symbol": ["x" if p["No_file"] else "circle" for p in line]},
                customdata=[[p[kind], p["Runs"], p["Level"], p["Base_error_ratio"]] for p in line],
                hovertemplate="<b>" + codec + "</b><br>%{customdata[0]:.2f} %, average of %{customdata[1]} runs<br>"
                + ("%{customdata[2]:,} years" if time_axis else "Level %{customdata[2]}")
                + "<br>Base error ratio %{customdata[3]:.5f}<extra></extra>",
            ), row=1, col=col)  # fmt: skip
        end = years if time_axis else largest
        figure.update_xaxes(
            range=[-0.05 * end, 1.08 * end], showgrid=True, gridcolor="#e6e6e6",
            title_text="Storage time (years)" if time_axis else "Base error ratio (errors per base)",
            tickformat="," if time_axis else None,
            dtick=(1000 if shown_max else 5000) if time_axis else (0.005 if shown_max else 0.02),
            row=1, col=col,
        )  # fmt: skip
    figure.update_yaxes(range=[-8, 108], tickvals=[0, 25, 50, 75, 100], showgrid=True, gridcolor="#e6e6e6")
    figure.update_yaxes(title_text=KINDS[kind], row=1, col=1)
    note = "Average of 3 runs per point. Lines are slightly shifted so that they don't hide each other. x: no run returned a file"
    note += " (counts as 0 %)."
    if kind == "recovered":
        note += (f"<br>Recovered: pieces of at least {ro.PIECE} bytes that are still there in the right order,"
                 " even if they have moved.")  # fmt: skip
    note += (f"<br>{float(f'{years:.2g}'):,.0f} years are about {largest:.2f} errors per base,"
             " so all three graphs cover the same range.")  # fmt: skip
    figure.add_annotation(
        text=note, x=0, y=-0.2, xref="paper", yref="paper", showarrow=False, align="left",
        xanchor="left", yanchor="top", font={"size": 12, "color": "#666666"},
    )  # fmt: skip
    title = "Recovered share of the file" if kind == "recovered" else "Success rate"
    figure.update_layout(
        template="simple_white", width=1400, height=560, font={"color": "#191919", "size": 13},
        title={"text": f"{title} by error model" + (" – low error rates" if shown_max else ""),
               "font": {"size": 20}, "x": 0.01, "y": 0.96},
        legend={"orientation": "h", "x": 0, "y": 1.1, "yanchor": "bottom", "font": {"size": 14}},
        margin={"l": 70, "r": 20, "t": 115, "b": 125},
    )  # fmt: skip
    return figure


def main():
    points = load()
    check(points)
    points = [p for p in points if p["Codec"] in CODECS]
    assert {p["Runs"] for p in points} == {3}, "the note says 3 runs per point"
    for kind in KINDS:
        for shown_max in (0.02, None):
            path = os.path.join(HERE, kind + ("_low_errors" if shown_max else "_full_range"))
            figure = draw(points, kind, shown_max)
            figure.write_html(path + ".html", include_plotlyjs=True)
            figure.write_image(path + ".pdf")
            figure.write_image(path + ".png", scale=2)
            print(path)


if __name__ == "__main__":
    main()
