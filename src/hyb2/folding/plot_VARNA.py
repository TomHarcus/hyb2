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


def plot_VARNA(in_file, score, VARNA=None, *, x_coord, y_coord, length, interactive,
               legacy=False, horizontal=True, number_font_scale=NUMBER_FONT_SCALE):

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

    relabelled = not legacy and x_coord is not None
    ct_for_varna = _labelled_ct(in_file, ct_lines, x_coord, y_coord, length) if relabelled else in_file

    base_cmd = [
        "java", f"-Djava.io.tmpdir={tempfile.gettempdir()}", "-XX:+PerfDisableSharedMem",
        "-jar", VARNA,
        "-i", ct_for_varna,
        "-bpStyle", "simple",
        "-colorMap", colorscores,
        "-colorMapMin", "0",
        "-colorMapMax", smax,
        "-colorMapStyle", colorstyle,
        "-title", header,
        "-spaceBetweenBases", "0.6",
    ]

    def layout_cmd(algorithm):
        cmd = base_cmd + ["-algorithm", algorithm]
        if horizontal and not legacy:
            cmd += ["-rotation", f"{_horizontal_rotation(cmd, out):.2f}"]
        return cmd

    varna_cmd = layout_cmd("naview")

    VARNA_OUTPUT = in_file[:-3] + ".VARNA" if in_file.endswith(".ct") else in_file + ".VARNA"
    subprocess.run(varna_cmd + ["-o", VARNA_OUTPUT], check=True, **out)
    if not legacy:
        _scale_number_font(VARNA_OUTPUT, number_font_scale)

    if interactive:
        if legacy:
            # open the GUI in the radiate layout: only there does dragging a base swing its
            # whole stem (in naview dragging moves single bases)
            subprocess.run(base_cmd + ["-algorithm", "radiate"], **out)
            log.info("Modify base numbers: svg_mod_coord -i <svg> -x start_coord -y 2nd_strand_coord(only if it exists) -l length_of_fragment")
        else:
            # a radiate session with the same labels / rotation / fonts, opened in the GUI
            gui_session = VARNA_OUTPUT[:-len(".VARNA")] + ".radiate.VARNA"
            subprocess.run(layout_cmd("radiate") + ["-o", gui_session], check=True, **out)
            _scale_number_font(gui_session, number_font_scale)
            subprocess.run(base_cmd[:base_cmd.index("-i")] + ["-i", gui_session], **out)
            log.info(f"VARNA session files: {VARNA_OUTPUT} (naview), {gui_session} (radiate)")
        if relabelled:
            os.remove(ct_for_varna)
        return None

    svg = in_file[:-3] + ".svg" if in_file.endswith(".ct") else in_file + ".svg"
    with spinner("rendering structure (VARNA) ") if quiet else contextlib.nullcontext():
        if not quiet:
            print("rendering structure (VARNA)")
        subprocess.run(varna_cmd + ["-o", svg], check=True, **out)

    prefix = score.split("__")[0]

    if legacy or not relabelled:
        result = svg_mod_coord(svg, x_coord, y_coord, length, prefix)
    else:
        result = svg_mod_coord(svg, x_coord, y_coord, length, prefix, relabel=False,
                               number_font_scale=number_font_scale)
    os.remove(svg)
    if relabelled:
        os.remove(ct_for_varna)

    return result


def _labelled_ct(in_file, ct_lines, x_coord, y_coord, length):
    """Copy of the .ct with column 6 (VARNA's base label) set to real coordinates."""
    n = int(ct_lines[0].split()[0])
    lines = [ct_lines[0]]
    for line in ct_lines[1:n + 1]:
        c = line.split()
        i = int(c[0])
        if y_coord is None:
            label = str(i + x_coord - 1)
        elif i <= length:
            label = str(i + x_coord - 1)
        elif i <= length + 100:
            label = "-"                         # spacer joining the two regions
        else:
            label = str(i + y_coord - length - 101)
        lines.append(" ".join(c[:5] + [label]) + "\n")
    path = in_file + ".labels.ct"
    with open(path, "w") as f:
        f.writelines(lines)
    return path


def _horizontal_rotation(cmd, out):
    """Angle (degrees) for VARNA's -rotation that puts the layout's long axis horizontally,
    with the first base on the left. Lays the structure out once to read base positions."""
    with tempfile.TemporaryDirectory() as d:
        session = os.path.join(d, "layout.varna")
        subprocess.run(cmd + ["-o", session], check=True, **out)
        text = open(session, encoding="latin-1").read()
    xy = [(float(a), float(b)) for a, b in re.findall(r'<p r="pos" x="([-\d.Ee]+)" y="([-\d.Ee]+)"', text)]
    if len(xy) < 3:
        return 0.0
    mx = sum(p[0] for p in xy) / len(xy)
    my = sum(p[1] for p in xy) / len(xy)
    sxx = sum((p[0] - mx) ** 2 for p in xy)
    syy = sum((p[1] - my) ** 2 for p in xy)
    sxy = sum((p[0] - mx) * (p[1] - my) for p in xy)
    theta = 0.5 * math.atan2(2 * sxy, sxx - syy)      # direction of the principal axis
    # first base should end up left of centre after rotating by -theta
    x0 = math.cos(-theta) * (xy[0][0] - mx) - math.sin(-theta) * (xy[0][1] - my)
    angle = -math.degrees(theta)
    if x0 > 0:
        angle += 180
    return (angle + 180) % 360 - 180


def _scale_number_font(session_file, scale):
    """Enlarge the base-number font stored in a VARNA session file."""
    if scale == 1:
        return
    text = open(session_file, encoding="latin-1").read()
    text = re.sub(r'(<font role="numbersfont"[^>]*size=")([\d.]+)(")',
                  lambda m: f"{m.group(1)}{float(m.group(2)) * scale:.1f}{m.group(3)}", text)
    open(session_file, "w", encoding="latin-1").write(text)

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
