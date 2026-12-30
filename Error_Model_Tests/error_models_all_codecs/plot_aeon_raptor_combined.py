"""
DNA-Aeon and Raptor Code in one graph (success rate at low error rates, all
three error models). Combines error_codec_DNA_Aeon_low_errors and
error_codec_RaptorCode_low_errors of the complete test: same data, same colours
and markers per error model. The codec is shown by the line: DNA-Aeon solid with
filled markers, Raptor Code dashed with hollow markers.
Only reads the saved results; writes aeon_raptor_low_errors.* into this folder.

docker exec unacorm-local /opt/conda/envs/unacorm_env/bin/python /app/Error_Model_Tests/error_models_all_codecs/plot_aeon_raptor_combined.py
"""
import os
import sys

sys.dont_write_bytecode = True
import plotly.graph_objects as go
from plot_error_models import HERE, check, load, ro

CODECS = {"DNA_Aeon": ("DNA-Aeon", "solid", ""), "RaptorCode": ("Raptor Code", "9px,5px", "-open")}
SHOWN_MAX = 0.02
SHIFT = 1.4  # lines with equal values are drawn this far apart (in %)
TEXT, LINE, POINT = 20, 3, 11


def legend_entry(figure, name, rank, **style):
    figure.add_trace(go.Scatter(x=[None], y=[None], name=name, legendrank=rank, **style))


def draw(points):
    figure = go.Figure()
    number = 0
    for codec, (codec_name, dash, hollow) in CODECS.items():
        for model in ro.MODELS:
            color, marker, model_name = ro.MODEL_STYLE[model]
            line = [p for p in points if p["Codec"] == codec and p["Model"] == model]
            line.sort(key=lambda p: p["Base_error_ratio"])
            shift = (number - 2.5) * SHIFT
            number += 1
            figure.add_trace(go.Scatter(
                x=[p["Base_error_ratio"] for p in line], y=[p["success"] + shift for p in line],
                name=f"{codec_name}, {model_name}", showlegend=False, mode="lines+markers",
                line={"color": color, "width": LINE, "dash": dash},
                marker={"size": POINT, "symbol": marker + hollow, "color": color, "line": {"width": 2.5 if hollow else 0, "color": color}},
                customdata=[[p["success"], p["Runs"], p["Level"], p["Base_error_ratio"]] for p in line],
                hovertemplate=f"<b>{codec_name}, {model_name}</b><br>"
                "%{customdata[0]:.0f} % of %{customdata[1]} runs succeeded<br>"
                + ("%{customdata[2]:,} years" if model == "markov" else "Level %{customdata[2]}")
                + "<br>Base error ratio %{customdata[3]:.5f}<extra></extra>",
            ))  # fmt: skip
    for i, (name, dash, hollow) in enumerate(CODECS.values()):
        legend_entry(figure, name, i, mode="lines+markers", line={"color": "#444444", "width": LINE, "dash": dash},
                     marker={"size": POINT, "symbol": "circle" + hollow, "color": "#444444",
                             "line": {"width": 2.5 if hollow else 0, "color": "#444444"}})  # fmt: skip
    for i, model in enumerate(ro.MODELS):
        color, marker, name = ro.MODEL_STYLE[model]
        legend_entry(figure, name, 10 + i, mode="markers", marker={"size": POINT + 2, "symbol": marker, "color": color})
    grid = {"showgrid": True, "gridcolor": "#e0e0e0", "linewidth": 1.5, "tickwidth": 1.5}
    figure.update_xaxes(title_text="Base error ratio (errors per base)", dtick=0.005,
                        range=[-0.02 * SHOWN_MAX, 1.04 * SHOWN_MAX], **grid)  # fmt: skip
    figure.update_yaxes(title_text="Success rate (%)", range=[-7, 107], tickvals=[0, 25, 50, 75, 100], **grid)
    figure.update_layout(
        template="simple_white", width=1050, height=520, font={"color": "#191919", "size": TEXT},
        legend={"orientation": "h", "x": 0.5, "xanchor": "center", "y": 1.03, "yanchor": "bottom", "font": {"size": TEXT - 1}, "itemwidth": 55},
        margin={"l": 85, "r": 20, "t": 60, "b": 75},
    )  # fmt: skip
    return figure


def main():
    points = load()
    check(points)  # success rates must match summary.csv
    points = [p for p in points if p["Codec"] in CODECS]
    assert {p["Runs"] for p in points} == {3}
    figure = draw(points)
    path = os.path.join(HERE, "aeon_raptor_low_errors")
    figure.write_html(path + ".html", include_plotlyjs=True)
    figure.write_image(path + ".pdf")
    figure.write_image(path + ".png", scale=3)
    print(path)


if __name__ == "__main__":
    main()
