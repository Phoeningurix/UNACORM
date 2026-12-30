"""
The same graphs as plot_error_models_large.py, but every line is drawn at its
exact value. Where lines have the same value, they lie on top of each other:
thin lines on thick ones, so that all of them stay visible.
Writes new files ending in _overlap.

docker exec unacorm-local /opt/conda/envs/unacorm_env/bin/python /app/Error_Model_Tests/error_models_all_codecs/plot_error_models_overlap.py
"""
import os
import sys

sys.dont_write_bytecode = True
import plot_error_models as base
from plot_error_models_large import enlarge

# from bottom to top: line thickness, point size
STYLE = {
    "DNA_Aeon": (9, 19),
    "RaptorCode": (6.5, 14.5),
    "XORBasedCode": (4.5, 10.5),
    "SimpleCode": (2.8, 7),
}
NO_FILE_SCALE = 1.2  # the x is a little larger, so that it isn't hidden by the points on top


def nest(figure):
    for trace in figure.data:
        if trace.name in STYLE:
            width, size = STYLE[trace.name]
            trace.line.width, trace.line.dash = width, "solid"
            trace.marker.size = [size * NO_FILE_SCALE if s == "x" else size for s in trace.marker.symbol]
            # with a list of sizes, plotly would make points see-through with a white edge
            trace.marker.opacity, trace.marker.line.width = 1, 0
    order = list(STYLE) + ["no file returned"]
    figure.data = tuple(sorted(figure.data, key=lambda trace: order.index(trace.name)))
    figure.update_layout(legend={"itemsizing": "trace"})
    return figure


def main():
    base.SHIFT = 0
    points = base.load()
    base.check(points)
    points = [p for p in points if p["Codec"] in base.CODECS]
    for kind in base.KINDS:
        for shown_max in (0.02, None):
            path = os.path.join(base.HERE, kind + ("_low_errors" if shown_max else "_full_range") + "_overlap")
            figure = nest(enlarge(base.draw(points, kind, shown_max), shown_max))
            for trace in figure.data:  # drawn values must be the exact ones
                if trace.name in STYLE:
                    assert all(abs(y - c[0]) < 1e-9 for y, c in zip(trace.y, trace.customdata))
            figure.write_html(path + ".html", include_plotlyjs=True)
            figure.write_image(path + ".pdf")
            figure.write_image(path + ".png", scale=3)
            print(path)


if __name__ == "__main__":
    main()
