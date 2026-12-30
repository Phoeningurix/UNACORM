"""
error_codec_DNA_Aeon_low_errors and error_codec_RaptorCode_low_errors of the
complete test, but readable when printed at half a column: larger text, thicker
lines, larger points, no title and no note (they belong into the caption).
Only reads the saved results; writes new files ending in _large into this folder.

docker exec unacorm-local /opt/conda/envs/unacorm_env/bin/python /app/Error_Model_Tests/error_models_all_codecs/plot_aeon_raptor_large.py
"""
import os
import sys

sys.dont_write_bytecode = True
import plotly.graph_objects as go
from plot_error_models import HERE, check, load, ro

# codec -> position of the legend, in the empty part of its graph
CODECS = {
    "DNA_Aeon": {"x": 0.04, "xanchor": "left", "y": 0.5, "yanchor": "middle"},
    "RaptorCode": {"x": 1.0, "xanchor": "right", "y": 0.86, "yanchor": "top"},
}
SHOWN_MAX = 0.02
SHIFT = 2  # lines with equal values are drawn this far apart (in %)
TEXT, LINE, POINT = 25, 4.5, 14
WIDTH, HEIGHT = 580, 430  # a smaller image with the same text size makes the text larger in print


def draw(points, codec):
    figure = go.Figure()
    for i, model in enumerate(ro.MODELS):
        color, marker, name = ro.MODEL_STYLE[model]
        line = [p for p in points if p["Codec"] == codec and p["Model"] == model]
        line.sort(key=lambda p: p["Base_error_ratio"])
        figure.add_trace(go.Scatter(
            x=[p["Base_error_ratio"] for p in line], y=[p["success"] + (i - 1) * SHIFT for p in line],
            name=name, mode="lines+markers",
            line={"color": color, "width": LINE, "dash": "11px,5px"},
            marker={"size": POINT, "symbol": marker, "color": color},
            customdata=[[p["success"], p["Runs"], p["Level"], p["Base_error_ratio"]] for p in line],
            hovertemplate=f"<b>{name}</b><br>"
            "%{customdata[0]:.0f} % of %{customdata[1]} runs succeeded<br>"
            + ("%{customdata[2]:,} years" if model == "markov" else "Level %{customdata[2]}")
            + "<br>Base error ratio %{customdata[3]:.5f}<extra></extra>",
        ))  # fmt: skip
    style = {"showgrid": True, "gridcolor": "#dcdcdc", "gridwidth": 1.5, "linewidth": 2, "tickwidth": 2}
    figure.update_xaxes(title_text="Errors per base", title_standoff=8, dtick=0.005,
                        range=[-0.03 * SHOWN_MAX, 1.06 * SHOWN_MAX], **style)  # fmt: skip
    figure.update_yaxes(title_text="Success rate (%)", title_standoff=6, range=[-7, 107],
                        tickvals=[0, 25, 50, 75, 100], **style)  # fmt: skip
    figure.update_layout(
        template="simple_white", width=WIDTH, height=HEIGHT, font={"color": "#000000", "size": TEXT},
        xaxis_title_font_size=TEXT, yaxis_title_font_size=TEXT,
        xaxis_tickfont_size=TEXT - 2, yaxis_tickfont_size=TEXT - 2,
        legend={**CODECS[codec], "font": {"size": TEXT - 2}, "bgcolor": "rgba(255,255,255,0.85)"},
        margin={"l": 95, "r": 12, "t": 10, "b": 80},
    )  # fmt: skip
    return figure


def main():
    points = load()
    check(points)  # success rates must match summary.csv
    for codec in CODECS:
        figure = draw(points, codec)
        path = os.path.join(HERE, f"error_codec_{codec}_low_errors_large")
        figure.write_html(path + ".html", include_plotlyjs=True)
        figure.write_image(path + ".pdf")
        figure.write_image(path + ".png", scale=4)
        print(path)


if __name__ == "__main__":
    main()
