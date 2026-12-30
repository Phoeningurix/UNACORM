"""
One graph per codec with the recovery rate for all three error models (like
error_codec_<codec>, but with the recovery rate instead of the success rate).
Thin dashed lines, slightly shifted so that they don't hide each other. Only
reads the saved results of the complete test; writes only into the folder of
this script.

docker exec unacorm-local /opt/conda/envs/unacorm_env/bin/python /app/Error_Model_Tests/recovery_rate_per_codec/plot_recovery_per_codec.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "error_models_all_codecs"))
sys.dont_write_bytecode = True
import plotly.graph_objects as go
from plot_error_models import CODECS, KINDS, check, load, ro

TEXT = 20  # font size
LINE, POINT = 2, 9  # line thickness and point size
SHIFT = ro.LINE_SHIFT  # distance between lines with the same value (in %)
LOW_ERRORS = 0.02  # end of the axis in the graphs for low error rates


def draw(points, codec, shown_max):
    end = shown_max or max(p["Base_error_ratio"] for p in points)
    figure = go.Figure()
    for i, model in enumerate(ro.MODELS):
        shift = (i - (len(ro.MODELS) - 1) / 2) * SHIFT
        color, symbol, name = ro.MODEL_STYLE[model][:3]
        line = sorted(
            (p for p in points if p["Codec"] == codec and p["Model"] == model),
            key=lambda p: p["Base_error_ratio"],
        )
        unit = "%{customdata[1]:,} years" if model == "markov" else "Level %{customdata[1]}"
        figure.add_trace(go.Scatter(
            x=[p["Base_error_ratio"] for p in line], y=[p["recovered"] + shift for p in line],
            name=name, mode="lines+markers",
            # simplify: plotly would leave out points that lie close to the line
            line={"color": color, "width": LINE, "dash": "dash", "simplify": False},
            marker={"color": color, "opacity": 1, "line": {"width": 0},
                    "symbol": ["x" if p["No_file"] else symbol for p in line],
                    "size": [POINT + 1 if p["No_file"] else POINT for p in line]},
            customdata=[[p["Runs"], p["Level"], p["recovered"]] for p in line],
            hovertemplate="<b>" + name + "</b><br>%{customdata[2]:.2f} %, average of %{customdata[0]} runs<br>" + unit
            + "<br>%{x:.5f} errors per base<extra></extra>",
        ))  # fmt: skip
    if any(p["No_file"] and p["Codec"] == codec and p["Base_error_ratio"] <= 1.08 * end for p in points):
        figure.add_trace(go.Scatter(
            x=[None], y=[None], name="no file returned", mode="markers",
            marker={"symbol": "x", "size": POINT + 1, "color": "#666666"},
        ))  # fmt: skip
    grid = {"showgrid": True, "gridcolor": "#dcdcdc", "gridwidth": 1.5, "linewidth": 2, "tickwidth": 2,
            "title_font": {"size": TEXT}, "tickfont": {"size": TEXT - 1}}  # fmt: skip
    figure.update_xaxes(
        title_text="Errors per base", range=[-0.03 * end, 1.05 * end], dtick=0.005 if shown_max else 0.02, **grid
    )
    figure.update_yaxes(title_text=KINDS["recovered"], range=[-5, 105], tickvals=[0, 25, 50, 75, 100], **grid)
    figure.update_layout(
        template="simple_white", width=900, height=560, font={"color": "#000000", "size": TEXT},
        title={"text": f"<b>{codec}</b>", "font": {"size": TEXT + 2}, "x": 0.5, "y": 0.97},
        legend={"orientation": "h", "x": 0.5, "xanchor": "center", "y": 1.02, "yanchor": "bottom",
                "font": {"size": TEXT - 1}, "itemsizing": "trace"},
        margin={"l": 85, "r": 20, "t": 100, "b": 75},
    )  # fmt: skip
    return figure


def main():
    points = load()
    check(points)
    points = [p for p in points if p["Codec"] in CODECS]
    for codec in CODECS:
        for shown_max in (None, LOW_ERRORS):
            path = os.path.join(HERE, f"recovered_codec_{codec}" + ("_low_errors" if shown_max else ""))
            figure = draw(points, codec, shown_max)
            figure.write_html(path + ".html", include_plotlyjs=True)
            figure.write_image(path + ".pdf")
            figure.write_image(path + ".png", scale=2)
            print(path)


if __name__ == "__main__":
    main()
