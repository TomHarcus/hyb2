""" Port of plot_VARNA

Renders a folded .ct with VARNA (coloured by per-base support scores) as
<prefix>.<name>_plot.svg, and always writes a VARNA session file (<name>.VARNA) that
can be reopened in VARNA on any computer. Interactive mode (-0 1) opens the VARNA GUI
in the radiate layout, where dragging a base rotates its stem. The WSL/Windows branch
of the legacy is dropped (Linux-only).

Changes from the legacy script (legacy=True reproduces it exactly):
  * bases are labelled with their real coordinates (gene / genome positions, with
    the 100-nt spacer of two-region folds marked "-") in the SVG, the session file
    and the GUI. The legacy relabelled only the SVG, afterwards (svg_mod_coord).
  * the drawing is rotated so that its longest axis (usually the main stem) is
    horizontal, with the 5' end on the left.
  * coordinate labels are drawn larger (NUMBER_FONT_SCALE x VARNA's default).
  * the 100-nt A/U spacer of two-region folds (an artificial hairpin) is drawn as a
    short loop of SPACER_DISPLAY unpaired bases (labelled "-"), so the two regions
    appear joined by a small loop instead of a long fake stem.
"""

import argparse
import math
import re
import shutil
import subprocess
import sys
import contextlib

from hyb2.folding.svg_mod_coord import svg_mod_coord
from hyb2.tools import config
from hyb2.tools.logsetup import is_quiet
from hyb2.tools.ui import spinner

import logging
import tempfile
import os

log = logging.getLogger(__name__)

NUMBER_FONT_SCALE = 2.0
SPACER_DISPLAY = 3      # bases drawn for the 100-nt spacer of two-region folds


def plot_VARNA(in_file, score, VARNA=None, *, x_coord, y_coord, length, interactive,
               legacy=False, horizontal=True, number_font_scale=NUMBER_FONT_SCALE,
               spacer_display=SPACER_DISPLAY):

    quiet = is_quiet()
    out = dict(stdout=subprocess.DEVNULL if quiet else None, stderr=subprocess.DEVNULL if quiet else None)

    if VARNA is None:
        VARNA = config.VARNA_JAR

    with open(in_file, "r") as f:
        ct_lines = f.readlines()

    header = ct_lines[0].split()[4]
    scores = [line.strip() for line in open(score) if line.rstrip() != ""]
    colorscores = ",".join(scores)
    smax = max(scores, key=float)
    sm = float(smax)

    colorstyle = f"0.00:#FFFFFF,{sm*0.2:g}:#4747FF,{sm*0.55:g}:#1CFF47,{sm*0.65:g}:#FFFF47,{sm*0.9:g}:#FF4747,{sm}:#B64747"

    java_opts = [f"-Djava.io.tmpdir={tempfile.gettempdir()}", "-XX:+PerfDisableSharedMem"]
    # Calls that only write a file run headless: Java then draws without contacting the
    # display, which would fail or hang on servers without one and in sandboxed shells.
    # Only the interactive window (java_gui) needs the display.
    java = ["java", "-Djava.awt.headless=true"] + java_opts + ["-jar", VARNA]
    java_gui = ["java"] + java_opts + ["-jar", VARNA]
    style = [
        "-bpStyle", "simple",
        "-colorMap", colorscores,
        "-colorMapMin", "0",
        "-colorMapMax", smax,
        "-colorMapStyle", colorstyle,
        "-title", header,
        "-spaceBetweenBases", "0.6",
    ]

    VARNA_OUTPUT = in_file[:-3] + ".VARNA" if in_file.endswith(".ct") else in_file + ".VARNA"
    svg = in_file[:-3] + ".svg" if in_file.endswith(".ct") else in_file + ".svg"
    prefix = score.split("__")[0]

    if legacy or x_coord is None:
        varna_cmd = java + ["-i", in_file] + style + ["-algorithm", "naview"]
        subprocess.run(varna_cmd + ["-o", VARNA_OUTPUT], check=True, **out)
        if interactive:
            # radiate: the only layout where dragging a base swings its whole stem
            subprocess.run(java_gui + ["-i", in_file] + style + ["-algorithm", "radiate"], **out)
            log.info("Modify base numbers: svg_mod_coord -i <svg> -x start_coord -y 2nd_strand_coord(only if it exists) -l length_of_fragment")
            return None
        with spinner("rendering structure (VARNA) ") if quiet else contextlib.nullcontext():
            if not quiet:
                print("rendering structure (VARNA)")
            subprocess.run(varna_cmd + ["-o", svg], check=True, **out)
        result = svg_mod_coord(svg, x_coord, y_coord, length, prefix)
        os.remove(svg)
        return result

    # Real coordinates: position i of the folded sequence -> gene coordinate (None = spacer)
    n = int(ct_lines[0].split()[0])
    coords = [_coordinate(i, x_coord, y_coord, length) for i in range(1, n + 1)]

    # bases that set the horizontal axis: for a two-region fold, those paired between the
    # two regions (the main stem); otherwise every base
    axis = [c is not None for c in coords]
    if y_coord is not None:
        partner = [int(l.split()[4]) for l in ct_lines[1:n + 1]]
        inter = [p > 0 and (i <= length) != (p <= length) and coords[p - 1] is not None
                 and coords[i - 1] is not None for i, p in enumerate(partner, 1)]
        if sum(inter) >= 4:
            axis = inter

    # shrink the spacer to a short unpaired loop for display (scores and coords follow)
    if y_coord is not None and spacer_display is not None:
        keep = [i for i in range(1, n + 1) if coords[i - 1] is not None
                or length < i <= length + spacer_display]
        new_index = {old: new for new, old in enumerate(keep, 1)}
        rows = []
        for new, old in enumerate(keep, 1):
            f = ct_lines[old].split()
            p = int(f[4])
            p = new_index.get(p, 0) if coords[old - 1] is not None and p and coords[p - 1] is not None else 0
            base = f[1] if coords[old - 1] is not None else "N"
            rows.append(f"{new:5d} {base} {new - 1:7d} {(new + 1) % (len(keep) + 1):4d} {p:4d} {new:4d}\n")
        display_dir = tempfile.mkdtemp()
        in_file = os.path.join(display_dir, os.path.basename(in_file))
        with open(in_file, "w") as f:
            f.write(f"{len(keep):5d} {' '.join(ct_lines[0].split()[1:])}\n")
            f.writelines(rows)
        coords = [coords[i - 1] for i in keep]
        axis = [axis[i - 1] for i in keep]
        scores = [scores[i - 1] if i - 1 < len(scores) else "0" for i in keep]
        style[style.index("-colorMap") + 1] = ",".join(scores)

    def session(algorithm, path):
        """Lay out with VARNA, rotated so the long axis is horizontal, then set base numbers
        to real coordinates (labels then fall on multiples of 10) and enlarge the numbers."""
        cmd = java + ["-i", in_file] + style + ["-algorithm", algorithm]
        rotation = []
        if horizontal:
            rotation = ["-rotation", f"{_horizontal_rotation(cmd, out, axis):.2f}"]
        subprocess.run(cmd + rotation + ["-o", path], check=True, **out)
        _relabel_session(path, coords, number_font_scale)
        # VARNA lays a session out again whenever it opens it (with its default algorithm
        # unless told otherwise) and drops the stored rotation; reopening with the same
        # algorithm and rotation reproduces this layout, keeping base numbers and fonts
        return path, ["-algorithm", algorithm] + rotation

    _, layout = session("naview", VARNA_OUTPUT)

    if interactive:
        gui_session, gui_layout = session("radiate", VARNA_OUTPUT[:-len(".VARNA")] + ".radiate.VARNA")
        log.info(f"VARNA session files: {VARNA_OUTPUT} (naview), {gui_session} (radiate)")
        subprocess.run(java_gui + ["-i", gui_session] + style + gui_layout, **out)
        return None

    with spinner("rendering structure (VARNA) ") if quiet else contextlib.nullcontext():
        if not quiet:
            print("rendering structure (VARNA)")
        subprocess.run(java + ["-i", VARNA_OUTPUT] + style + layout + ["-o", svg], check=True, **out)

    # the SVG export ignores the session's number font, so the numbers are enlarged here
    result = svg_mod_coord(svg, x_coord, y_coord, length, prefix, relabel=False,
                           number_font_scale=number_font_scale)
    os.remove(svg)
    return result


def _coordinate(i, x_coord, y_coord, length):
    """Gene coordinate of position i (1-based) of the folded sequence; None in the
    100-nt spacer that joins the two regions of a two-region fold."""
    if y_coord is None or i <= length:
        return i + x_coord - 1
    if i <= length + 100:
        return None
    return i + y_coord - length - 101


def _horizontal_rotation(cmd, out, use):
    """Angle (degrees) for VARNA's -rotation that turns the long axis of the bases flagged
    in `use` horizontal, 5' end on the left. The spacer of two-region folds is never used
    (as a long A/U hairpin it would otherwise set the axis)."""
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "layout.varna")
        subprocess.run(cmd + ["-o", path], check=True, **out)
        text = open(path, encoding="latin-1").read()
    xy = [(float(a), float(b)) for a, b in re.findall(r'<p r="pos" x="([-\d.Ee]+)" y="([-\d.Ee]+)"', text)]
    first = xy[0] if xy else None
    xy = [p for p, u in zip(xy, use) if u]
    if len(xy) < 3:
        return 0.0
    mx = sum(p[0] for p in xy) / len(xy)
    my = sum(p[1] for p in xy) / len(xy)
    sxx = sum((p[0] - mx) ** 2 for p in xy)
    syy = sum((p[1] - my) ** 2 for p in xy)
    sxy = sum((p[0] - mx) * (p[1] - my) for p in xy)
    theta = 0.5 * math.atan2(2 * sxy, sxx - syy)      # direction of the principal axis
    x0 = math.cos(-theta) * (first[0] - mx) - math.sin(-theta) * (first[1] - my)
    angle = -math.degrees(theta) + (180 if x0 > 0 else 0)
    return (angle + 180) % 360 - 180


def _relabel_session(path, coords, number_font_scale):
    """Set each base's number and label to its real coordinate in a VARNA session file
    (spacer bases: number -1, label "-") and enlarge the base-number font."""
    text = open(path, encoding="latin-1").read()

    def nt(m):
        c = coords[int(m.group(2))]
        num, label = (-1, "-") if c is None else (c, str(c))
        tag = re.sub(r'\bnum="[^"]*"', f'num="{num}"', m.group(0))
        return re.sub(r'\blabel="[^"]*"', f'label="{label}"', tag)

    text = re.sub(r'(<nt index=")(\d+)("[^>]*>)', nt, text)
    if number_font_scale != 1:
        text = re.sub(r'(<font role="numbersfont"[^>]*size=")([\d.]+)(")',
                      lambda m: f"{m.group(1)}{float(m.group(2)) * number_font_scale:.1f}{m.group(3)}", text)
    open(path, "w", encoding="latin-1").write(text)


from hyb2.tools.config import str2bool

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="plot-VARNA",
        description="Render a folded .ct with VARNA and relabel coordinates "
        "(port of plot_VARNA).",
    )
    p.add_argument("-i", dest="in_file", required=True, metavar="IN.ct", help="folded structure (.ct)")
    p.add_argument("-s", dest="score", required=True, metavar="VARNA_scores.txt", help="per-base colour scores")
    p.add_argument("-j", dest="varna", default=None, metavar="VARNAcmd.jar", help="VARNA jar (default: config.VARNA_JAR)")
    p.add_argument("-x", dest="x_coord", type=int, default=None, help="start coordinate of 1st strand")
    p.add_argument("-y", dest="y_coord", type=int, default=None, help="start coordinate of 2nd strand")
    p.add_argument("-l", dest="length", type=int, default=None, help="length of 1st strand")
    p.add_argument("-0", "--interactive", dest="interactive", type=str2bool, default=False, metavar="BOOL", help="launch the interactive VARNA GUI (default false)")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    plot_VARNA(
        args.in_file,
        args.score,
        args.varna,
        x_coord=args.x_coord,
        y_coord=args.y_coord,
        length=args.length,
        interactive=args.interactive,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
