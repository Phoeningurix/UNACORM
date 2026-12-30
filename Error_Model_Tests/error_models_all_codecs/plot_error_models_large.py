"""
The same graphs as plot_error_models.py, but easier to read when printed small:
larger text, thicker lines, larger points, no title and no note (they belong
into the caption of the figure). Writes new files ending in _large.

docker exec unacorm-local /opt/conda/envs/unacorm_env/bin/python /app/Error_Model_Tests/error_models_all_codecs/plot_error_models_large.py
"""
import os
import sys

sys.dont_write_bytecode = True
import plotly.graph_objects as go
from plot_error_models import CODECS, HERE, KINDS, check, draw, load

TEXT, LINE, POINT = 20, 4, 12  # font size, line thickness and point size
WIDTH, HEIGHT = 1050, 480  # a smaller image with the same text size makes the text larger in print


def enlarge(figure, shown_max):
    figure.update_traces(line={"width": LINE, "dash": "9px,4px"}, marker={"size": POINT}, cliponaxis=True)
    # the last annotation is the note, the others are the titles of the three graphs
    figure.layout.annotations = figure.layout.annotations[:-1]
    figure.update_annotations(font={"size": TEXT + 1})
    figure.add_trace(go.Scatter(
        x=[None], y=[None], name="no file returned", mode="markers",
        marker={"symbol": "x", "size": POINT, "color": "#666666"},
    ))  # fmt: skip
    grid = {"gridcolor": "#dcdcdc", "gridwidth": 1.5, "linewidth": 2, "tickwidth": 2, "tickfont": {"size": TEXT - 1}}
    figure.update_xaxes(title_font={"size": TEXT}, title_standoff=8, **grid)
    figure.update_yaxes(title_font={"size": TEXT}, title_standoff=4, **grid)
    for col in (1, 2):
        figure.update_xaxes(title_text="Errors per base", dtick=0.01 if shown_max else 0.04, row=1, col=col)
    figure.update_xaxes(dtick=2000 if shown_max else 10000, row=1, col=3)
    figure.update_layout(
        title=None, width=WIDTH, height=HEIGHT, font={"color": "#000000", "size": TEXT},
        legend={"x": 0.5, "xanchor": "center", "y": 1.13, "font": {"size": TEXT}},
        margin={"l": 85, "r": 15, "t": 95, "b": 75},
    )  # fmt: skip
    return figure


def main():
    points = load()
    check(points)
    points = [p for p in points if p["Codec"] in CODECS]
    for kind in KINDS:
        for shown_max in (0.02, None):
            path = os.path.join(HERE, kind + ("_low_errors" if shown_max else "_full_range") + "_large")
            figure = enlarge(draw(points, kind, shown_max), shown_max)
            figure.write_html(path + ".html", include_plotlyjs=True)
            figure.write_image(path + ".pdf")
            figure.write_image(path + ".png", scale=3)
            print(path)


if __name__ == "__main__":
    main()
